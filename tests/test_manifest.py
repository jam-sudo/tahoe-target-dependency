import runpy
from pathlib import Path

import pytest

module = runpy.run_path(str(Path(__file__).resolve().parents[1] / "scripts/01_manifest.py"))


@pytest.fixture
def catalogs():
    def file(path, size):
        return {"rfilename": path, "size": size, "lfs": {"size": size, "sha256": "a" * 64}}

    shards = [file(f"{module['DE']}/train-{i:05d}-of-01026.parquet", 1) for i in range(1026)]
    shards[-1] = file(shards[-1]["rfilename"], 88_859_715_303 - 1025)
    metadata = [file(f"metadata/{name}.parquet", 3) for name in module["METADATA"]]
    tahoe = {"sha": module["REVISION"], "siblings": shards + metadata + [file("data/train-0.parquet", 9)]}
    files = [
        {
            "name": name,
            "id": file_id,
            "size": 5,
            "download_url": f"https://example.org/{file_id}",
            "computed_md5": "b" * 32,
        }
        for name, file_id in module["DEPMAP"].items()
    ]
    return tahoe, {"doi": module["DOI"], "files": files}


def test_manifest_uses_only_pinned_inputs(catalogs):
    rows = module["manifest"](*catalogs)
    assert len(rows) == len({(r[0], r[2]) for r in rows}) == 1032
    assert rows == sorted(rows)
    assert all("/data/train" not in r[3] for r in rows)


@pytest.mark.parametrize(
    "fault", ["missing", "duplicate", "extra", "checksum", "size", "release", "depmap_id"]
)
def test_incomplete_or_changed_catalogs_fail(catalogs, fault):
    tahoe, depmap = catalogs
    files = tahoe["siblings"]
    if fault == "missing":
        files.pop(1)
    elif fault == "duplicate":
        files.append(files[0])
    elif fault == "extra":
        files.append({"rfilename": f"{module['DE']}/extra.parquet"})
    elif fault == "checksum":
        files[0]["lfs"]["sha256"] = ""
    elif fault == "size":
        files[0]["size"] = files[0]["lfs"]["size"] = 2
    elif fault == "release":
        tahoe["sha"] = "main"
    else:
        depmap["files"][0]["id"] = 0
    with pytest.raises(ValueError):
        module["manifest"](tahoe, depmap)
