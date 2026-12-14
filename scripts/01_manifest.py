import csv
import json
import re
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

REVISION = "349e2a55f5538a3e73b32a06c6bdd8e9e87011e8"
REPO = "tahoebio/Tahoe-100M"
DOI = "10.25452/figshare.plus.27993248.v1"
METADATA = {"sample_metadata", "drug_metadata", "gene_metadata", "cell_line_metadata"}
DE = "metadata/pseudobulk_differential_expression"
DEPMAP = {"Model.csv": 51065297, "CRISPRGeneEffect.csv": 51064667}
FIELDS = ("source", "version", "path", "url", "bytes", "hash_type", "checksum")


def fetch_json(url):
    with urlopen(url, timeout=60) as response:
        return json.load(response)


def manifest(tahoe, depmap):
    if tahoe["sha"] != REVISION or depmap["doi"] != DOI:
        raise ValueError("Input release does not match the pinned revision")

    metadata = {f"metadata/{name}.parquet" for name in METADATA}
    shards = {f"{DE}/train-{i:05d}-of-01026.parquet" for i in range(1026)}
    expected = metadata | shards
    rows = []
    found = set()
    shard_bytes = 0
    for file in tahoe["siblings"]:
        path = file["rfilename"]
        if path not in expected:
            if path.startswith(DE + "/") and path.endswith(".parquet"):
                raise ValueError(f"Unexpected DE file: {path}")
            continue
        size = file["size"]
        lfs = file["lfs"]
        if path in found or size <= 0 or size != lfs["size"]:
            raise ValueError(f"Duplicate file or invalid size: {path}")
        if not re.fullmatch("[0-9a-f]{64}", lfs["sha256"]):
            raise ValueError(f"Invalid SHA-256 digest: {path}")
        found.add(path)
        if path in shards:
            shard_bytes += size
        url = f"https://huggingface.co/datasets/{REPO}/resolve/{REVISION}/{path}"
        rows.append(("tahoe", REVISION, path, url, size, "sha256", lfs["sha256"]))
    if found != expected or shard_bytes != 88_859_715_303:
        raise ValueError("Unexpected Tahoe file list or total DE size")

    found = set()
    for file in depmap["files"]:
        name = file["name"]
        if name not in DEPMAP:
            continue
        if name in found or file["id"] != DEPMAP[name] or file["size"] <= 0:
            raise ValueError(f"Unexpected or duplicate DepMap file: {name}")
        if not re.fullmatch("[0-9a-f]{32}", file["computed_md5"]):
            raise ValueError(f"Invalid MD5 digest: {name}")
        found.add(name)
        rows.append(("depmap", DOI, name, file["download_url"], file["size"], "md5", file["computed_md5"]))
    if found != set(DEPMAP):
        raise ValueError("Missing DepMap files")
    return sorted(rows)


def main():
    tahoe = fetch_json(f"https://huggingface.co/api/datasets/{REPO}/revision/{REVISION}?blobs=true")
    depmap = fetch_json("https://api.figshare.com/v2/articles/27993248/versions/1")
    rows = manifest(tahoe, depmap)
    path = Path("config/sources.tsv")
    path.parent.mkdir(exist_ok=True)
    with NamedTemporaryFile("w", dir=path.parent, delete=False, newline="", encoding="utf-8") as temp:
        name = Path(temp.name)
        try:
            writer = csv.writer(temp, delimiter="\t", lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerows(rows)
            temp.flush()
            name.replace(path)
        finally:
            name.unlink(missing_ok=True)
    print(f"{path}: {len(rows):,} files")


if __name__ == "__main__":
    main()
