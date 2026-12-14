import csv
import hashlib
import os
import shutil
import tempfile
from collections.abc import Generator, Iterable
from contextlib import contextmanager
from pathlib import Path
from urllib.request import urlopen

type Row = dict[str, str]


def read_tsv(path: str | Path) -> list[Row]:
    with Path(path).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def index_rows[T](rows: Iterable[dict[str, T]], *fields: str):
    """Reject incomplete or repeated keys before joining tables."""
    indexed = {}
    for row in rows:
        values = tuple(row[f] for f in fields)
        key = values[0] if len(fields) == 1 else values
        if any(v in ("", None) for v in values) or key in indexed:
            raise ValueError(f"Missing or duplicate key: {fields} {key}")
        indexed[key] = row
    return indexed


def sources() -> list[Row]:
    return read_tsv("config/sources.tsv")


@contextmanager
def temporary_path(directory: Path) -> Generator[Path, None, None]:
    directory.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(dir=directory)
    os.close(fd)
    path = Path(name)
    try:
        yield path
    finally:
        path.unlink(missing_ok=True)


def verify(path: Path, row: Row) -> None:
    if path.stat().st_size != int(row["bytes"]):
        raise ValueError(f"File size mismatch: {path}")
    with path.open("rb") as file:
        if hashlib.file_digest(file, row["hash_type"]).hexdigest() != row["checksum"]:
            raise ValueError(f"Checksum mismatch: {path}")


def download(row: Row, path: Path) -> None:
    with urlopen(row["url"], timeout=90) as response, path.open("wb") as out:
        shutil.copyfileobj(response, out, 1024 * 1024)
    verify(path, row)


def source_file(row: Row) -> Path:
    path = Path("data/raw") / row["source"] / row["path"]
    if path.exists():
        verify(path, row)
        return path
    with temporary_path(path.parent) as temp:
        download(row, temp)
        temp.replace(path)
    return path


def write_tsv(path: str | Path, columns: Iterable[str], rows: Iterable[Iterable[object]]) -> None:
    path = Path(path)
    with temporary_path(path.parent) as temp:
        with temp.open("w", encoding="utf-8", newline="") as file:
            writer = csv.writer(file, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            writer.writerows(rows)
        temp.replace(path)
