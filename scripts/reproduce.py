import csv
import math
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from cohort_gate import REGISTRATION


COHORT_COMMIT = "511440a4471a2f593923ffed67a9323733820ebd"
STAGES = ("cohort_gate.py", "03_profiles.py", "04_controls.py", "05_hypothesis.py", "06_report.py")
COHORT_TABLES = {
    "sample_exclusions.tsv",
    "model_overlap.tsv",
    "key_qc.tsv",
    "key_inventory.tsv",
    "primary_coverage.tsv",
    "target_variation.tsv",
    "mechanism_evidence.tsv",
}
FLOAT_FIELDS = {
    "T",
    "p",
    "rho",
    "difference",
    "null_q025",
    "null_q975",
    "median_pearson",
    "median_rho",
    "rho_0.05",
    "rho_0.5",
    "rho_5",
    "clipped_fraction",
}


def frozen_inputs(root, work):
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=root)

    files = git("ls-tree", "-r", "--name-only", COHORT_COMMIT, "config").decode().splitlines()
    if set(files) != {p.relative_to(root).as_posix() for p in (root / "config").glob("*.tsv")}:
        raise ValueError("고정 코호트와 현재 설정 파일 목록 불일치")
    (work / "config").mkdir()
    for name in files:
        content = git("show", f"{COHORT_COMMIT}:{name}")
        if (root / name).read_bytes() != content:
            raise ValueError(f"고정 코호트 설정과 불일치: {name}")
        (work / name).write_bytes(content)
    if git("show", f"{REGISTRATION}:PREREGISTRATION.md") != (root / "PREREGISTRATION.md").read_bytes():
        raise ValueError("등록 시점의 가설·분석 기준과 불일치")


def compare_table(expected, actual):
    def load(path):
        with path.open(encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            header = reader.fieldnames
            if not header or len(set(header)) != len(header):
                raise ValueError(f"표 헤더 오류: {path}")
            records = {}
            keys = [k for k in header if k not in FLOAT_FIELDS]
            for row in reader:
                key = tuple(row[k] for k in keys)
                if None in row or None in row.values() or key in records:
                    raise ValueError(f"행 길이 또는 고유 키 오류: {path.name} {key}")
                records[key] = row
        return header, records

    a, left = load(expected)
    b, right = load(actual)
    if a != b or left.keys() != right.keys():
        raise ValueError(f"재현 표 구조 또는 키 불일치: {expected.name}")
    for key, row in left.items():
        for field in FLOAT_FIELDS.intersection(a):
            x, y = row[field], right[key][field]
            if x == y:
                continue
            if not x or not y or not math.isclose(float(x), float(y), rel_tol=0.0, abs_tol=1e-8):
                raise ValueError(f"재현 수치 또는 결측 불일치: {expected.name} {key} {field}")


def replay(root, work):
    (work / "data").mkdir()
    if (root / "data/raw").is_dir():
        (work / "data/raw").symlink_to(root / "data/raw", target_is_directory=True)
    for name in STAGES:
        subprocess.run([sys.executable, root / "scripts" / name], cwd=work, check=True)
    tables = root / "results/tables"
    regenerated = sorted((work / "results/tables").glob("*.tsv"))
    if {p.name for p in regenerated} != {p.name for p in tables.glob("*.tsv")} - COHORT_TABLES:
        raise ValueError("재현 결과표 목록 불일치")
    for path in regenerated:
        compare_table(tables / path.name, path)
    if (root / "README.md").read_bytes() != (work / "README.md").read_bytes():
        raise ValueError("재현 보고서 불일치")
    for name in ("hypothesis.png", "example.png"):
        a, b = (p / "results/figures" / name for p in (root, work))
        if a.exists() != b.exists() or (a.exists() and a.read_bytes() != b.read_bytes()):
            raise ValueError(f"재현 그림 불일치: {name}")
    return len(regenerated)


if __name__ == "__main__":
    root = Path.cwd()
    with TemporaryDirectory(prefix="tahoe-reproduce-") as scratch:
        work = Path(scratch)
        frozen_inputs(root, work)
        count = replay(root, work)
    print(f"독립 실행 일치: 결과표 {count}개, README, 판정별 그림")
