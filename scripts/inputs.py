import csv
import hashlib
import os
import shutil
import tempfile
from contextlib import contextmanager
from pathlib import Path
from urllib.request import urlopen


def read_tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def index_rows(rows, *fields):
    indexed = {}
    for row in rows:
        values = tuple(row[f] for f in fields)
        key = values[0] if len(fields) == 1 else values
        if any(v in ("", None) for v in values) or key in indexed:
            raise ValueError(f"키 누락 또는 중복: {fields} {key}")
        indexed[key] = row
    return indexed


def sources():
    return read_tsv("config/sources.tsv")


@contextmanager
def temporary_path(directory):
    directory.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(dir=directory)
    os.close(fd)
    path = Path(name)
    try:
        yield path
    finally:
        path.unlink(missing_ok=True)


def verify(path, row):
    if path.stat().st_size != int(row["bytes"]):
        raise ValueError(f"크기 불일치: {path}")
    with path.open("rb") as file:
        if hashlib.file_digest(file, row["hash_type"]).hexdigest() != row["checksum"]:
            raise ValueError(f"체크섬 불일치: {path}")


def download(row, path):
    with urlopen(row["url"], timeout=90) as response, path.open("wb") as out:
        shutil.copyfileobj(response, out, 1024 * 1024)
    verify(path, row)


def source_file(row):
    path = Path("data/raw") / row["source"] / row["path"]
    if path.exists():
        verify(path, row)
        return path
    with temporary_path(path.parent) as temp:
        download(row, temp)
        temp.replace(path)
    return path


def write_tsv(path, columns, rows):
    path = Path(path)
    with temporary_path(path.parent) as temp:
        with temp.open("w", encoding="utf-8", newline="") as file:
            writer = csv.writer(file, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            writer.writerows(rows)
        temp.replace(path)
