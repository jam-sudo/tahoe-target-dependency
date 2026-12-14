import csv
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode, urljoin
from urllib.request import urlopen

from inputs import temporary_path, verify, write_tsv

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data/"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/"
FIELDS = ("source", "version", "retrieved_utc", "url", "path", "bytes", "hash_type", "checksum")


def response_bytes(url):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=60) as response:
                return response.read()
        except HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise
            retry = exc.headers.get("Retry-After", "")
            time.sleep(int(retry) if retry.isdigit() else 2**attempt)
        except (TimeoutError, URLError):
            if attempt == 2:
                raise
            time.sleep(2**attempt)


class ChemicalSources:
    def __init__(self):
        self.path = Path("config/chemistry_sources.tsv")
        self.rows = {}
        if self.path.exists():
            with self.path.open(encoding="utf-8", newline="") as file:
                for row in csv.DictReader(file, delimiter="\t"):
                    self.rows[row["url"]] = row
        self.checked_release = False

    def check_release(self):
        status = json.loads(response_bytes(CHEMBL + "status.json"))
        if status["chembl_db_version"] != "ChEMBL_37":
            raise ValueError("Expected the preregistered ChEMBL release 37")
        self.checked_release = True

    def get(self, url):
        if url.startswith(CHEMBL):
            source, version = "chembl", "37"
        elif url.startswith(PUBCHEM):
            source, version = "pubchem", "PUG REST"
        else:
            raise ValueError(f"Unsupported source URL: {url}")
        name = hashlib.sha256(url.encode()).hexdigest() + ".json"
        path = Path("data/raw") / source / name
        row = self.rows.get(url)
        if row and (row["path"], row["version"], row["source"]) != (name, version, source):
            raise ValueError(f"Cached source record mismatch: {url}")
        if row and path.exists():
            verify(path, row)
            return json.loads(path.read_bytes())
        if source == "chembl" and not self.checked_release:
            self.check_release()
        data = response_bytes(url)
        parsed = json.loads(data)
        with temporary_path(path.parent) as temp:
            temp.write_bytes(data)
            if row:
                verify(temp, row)
            temp.replace(path)
        if not row:
            stamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
            self.rows[url] = dict(
                zip(
                    FIELDS,
                    (
                        source,
                        version,
                        stamp,
                        url,
                        name,
                        len(data),
                        "sha256",
                        hashlib.sha256(data).hexdigest(),
                    ),
                    strict=True,
                )
            )
        return parsed

    def save(self):
        if self.checked_release:
            self.check_release()
        write_tsv(self.path, FIELDS, ([self.rows[u][k] for k in FIELDS] for u in sorted(self.rows)))

    def records(self, resource, field, values, fields):
        records = []
        ordered = sorted(set(values))
        for start in range(0, len(ordered), 20):
            params = {
                field + "__in": ",".join(ordered[start : start + 20]),
                "only": ",".join(fields),
                "limit": 100,
                "order_by": fields[0],
            }
            endpoint = CHEMBL + resource + ".json"
            url = endpoint + "?" + urlencode(params)
            seen = set()
            received = 0
            while url:
                if url in seen or not url.startswith(endpoint + "?"):
                    raise ValueError(f"Invalid ChEMBL page: {url}")
                seen.add(url)
                page = self.get(url)
                items = page[
                    {"molecule": "molecules", "mechanism": "mechanisms", "target": "targets"}[resource]
                ]
                if page["page_meta"]["offset"] != received:
                    raise ValueError(f"Unexpected ChEMBL page order: {url}")
                received += len(items)
                records.extend(items)
                next_url = page["page_meta"]["next"]
                url = urljoin(url, next_url) if next_url else None
            if received != page["page_meta"]["total_count"]:
                raise ValueError(f"Missing ChEMBL records for: {resource} {field}")
        return records
