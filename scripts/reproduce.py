import argparse
import csv
import math
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from cohort_gate import REGISTRATION

COHORT_COMMIT = "511440a4471a2f593923ffed67a9323733820ebd"
EVIDENCE = "2826d5bb9b4b35f2d7510f6f1f81f89e9f00dcee"
EXPLORATORY = Path("results/exploratory")
DESIGNS = {
    EXPLORATORY / "METHOD.md": "01a7e29d93afd6965a26664164fd805ffcbb64d9",
    EXPLORATORY / "FOLLOWUP.md": "ac61f374938b9ac4012d7b6006cad6135bddaa85",
}
STAGES = ("cohort_gate.py", "03_profiles.py", "04_controls.py", "05_hypothesis.py")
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
    "one_sided_p",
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
    "L",
    "R",
    "L_a",
    "L_b",
    "dependency",
    "adjusted_response",
    "median_base",
    "q025",
    "q975",
    "rate",
    "mc_low",
    "mc_high",
    "same_median",
    "other_median",
    "trt_rho",
    "ctrl_rho",
    "median_trt_rho",
    "median_ctrl_rho",
    "pearson",
    "other_pearson",
    "excess",
    "rho_L",
    "rho_residual",
    "median_other_pearson",
    "median_excess",
    "median_rho_L",
    "median_rho_residual",
}


def frozen_inputs(root: Path, work: Path, *, full: bool = False) -> None:
    """Verify each protocol and input against the commit that froze it."""

    def git(*args):
        return subprocess.check_output(["git", *args], cwd=root)

    files = git("ls-tree", "-r", "--name-only", COHORT_COMMIT, "config").decode().splitlines()
    if set(files) != {p.relative_to(root).as_posix() for p in (root / "config").glob("*.tsv")}:
        raise ValueError("Configuration files differ from the frozen cohort")
    (work / "config").mkdir()
    for name in files:
        content = git("show", f"{COHORT_COMMIT}:{name}")
        if (root / name).read_bytes() != content:
            raise ValueError(f"Frozen cohort configuration mismatch: {name}")
        (work / name).write_bytes(content)
    if git("show", f"{REGISTRATION}:PREREGISTRATION.md") != (root / "PREREGISTRATION.md").read_bytes():
        raise ValueError("Preregistration differs from the original document")
    for name, revision in DESIGNS.items():
        if git("show", f"{revision}:{name}") != (root / name).read_bytes():
            raise ValueError(f"Exploratory protocol mismatch: {name}")
    directory = EXPLORATORY / "inputs"
    files = git("ls-tree", "-r", "--name-only", EVIDENCE, directory).decode().splitlines()
    if not files or set(files) != {p.relative_to(root).as_posix() for p in (root / directory).glob("*.tsv")}:
        raise ValueError("Exploratory input file list mismatch")
    if not full:
        (work / directory).mkdir(parents=True)
    for name in files:
        content = git("show", f"{EVIDENCE}:{name}")
        if (root / name).read_bytes() != content:
            raise ValueError(f"Exploratory input mismatch: {name}")
        if not full:
            (work / name).write_bytes(content)


def compare_table(expected: Path, actual: Path) -> None:
    """Match rows by key and compare missingness before numeric tolerance."""

    def load(path):
        with path.open(encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            header = reader.fieldnames
            if not header or len(set(header)) != len(header):
                raise ValueError(f"Invalid table header: {path}")
            records = {}
            keys = [k for k in header if k not in FLOAT_FIELDS]
            for row in reader:
                key = tuple(row[k] for k in keys)
                if None in row or None in row.values() or key in records:
                    raise ValueError(f"Invalid row length or duplicate key: {path.name} {key}")
                records[key] = row
        return header, records

    a, left = load(expected)
    b, right = load(actual)
    if a != b or left.keys() != right.keys():
        raise ValueError(f"Table schema or key mismatch: {expected.name}")
    for key, row in left.items():
        for field in FLOAT_FIELDS.intersection(a):
            x, y = row[field], right[key][field]
            if any(value and not math.isfinite(float(value)) for value in (x, y)):
                raise ValueError(f"Non-finite value: {expected.name} {key} {field}")
            if x == y:
                continue
            if not x or not y or not math.isclose(float(x), float(y), rel_tol=0.0, abs_tol=1e-8):
                raise ValueError(f"Numeric value or missingness mismatch: {expected.name} {key} {field}")


def compare_figure(expected: Path, actual: Path) -> None:
    if expected.read_bytes() == actual.read_bytes():
        return
    from PIL import Image

    with Image.open(expected) as a, Image.open(actual) as b:
        if a.size != b.size or a.mode != b.mode or a.info != b.info or a.tobytes() != b.tobytes():
            raise ValueError(f"Figure mismatch: {expected.name}")


def compare_exploration(expected: Path, actual: Path) -> None:
    tables = {p.relative_to(expected) for p in expected.rglob("*.tsv")}
    if not tables or tables != {p.relative_to(actual) for p in actual.rglob("*.tsv")}:
        raise ValueError("Exploratory table list mismatch")
    for name in sorted(tables):
        compare_table(expected / name, actual / name)
    if (expected / "inputs/genes.tsv").read_bytes() != (actual / "inputs/genes.tsv").read_bytes():
        raise ValueError("Fixed gene order or selection statistics differ")
    figures = {p.name for p in expected.glob("*.png")}
    if not figures or figures != {p.name for p in actual.glob("*.png")}:
        raise ValueError("Exploratory figure list mismatch")
    for name in sorted(figures):
        compare_figure(expected / name, actual / name)
    if (expected / "README.md").read_bytes() != (actual / "README.md").read_bytes():
        raise ValueError("Exploratory report mismatch")
    inputs = len(list((actual / "inputs").glob("*.tsv")))
    print(
        f"Verified {inputs} exploratory inputs, {len(tables) - inputs} result tables, {len(figures)} figures and the exploratory report."
    )


def replay(root: Path, work: Path, *, full: bool = False) -> int:
    def run(name):
        subprocess.run([sys.executable, root / "scripts" / name], cwd=work, check=True)

    (work / "data").mkdir()
    if full and (root / "data/raw").is_dir():
        (work / "data/raw").symlink_to(root / "data/raw", target_is_directory=True)
    keys = root / "data/derived/key_inventory"
    if full and keys.is_dir():
        (work / "data/derived").mkdir()
        (work / "data/derived/key_inventory").symlink_to(keys, target_is_directory=True)
    for name in STAGES:
        run(name)
    if full:
        run("explore.py")
    else:
        run("associations.py")
        run("resampling.py")
    run("06_report.py")
    tables = root / "results/tables"
    regenerated = sorted((work / "results/tables").glob("*.tsv"))
    if {p.name for p in regenerated} != {p.name for p in tables.glob("*.tsv")} - COHORT_TABLES:
        raise ValueError("Preregistered table list mismatch")
    for path in regenerated:
        compare_table(tables / path.name, path)
    if (root / "README.md").read_bytes() != (work / "README.md").read_bytes():
        raise ValueError("Project README mismatch")
    for name in ("hypothesis.png", "example.png"):
        a, b = (p / "results/figures" / name for p in (root, work))
        if a.exists() != b.exists():
            raise ValueError(f"Figure mismatch: {name}")
        if a.exists():
            compare_figure(a, b)
    compare_exploration(root / EXPLORATORY, work / EXPLORATORY)
    return len(regenerated)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--full", action="store_true", help="Rebuild exploratory inputs from the original data"
    )
    args = parser.parse_args()
    root = Path.cwd()
    with TemporaryDirectory(prefix="tahoe-reproduce-") as scratch:
        work = Path(scratch)
        frozen_inputs(root, work, full=args.full)
        count = replay(root, work, full=args.full)
    print(f"Verified {count} preregistered result tables, the project README and figure status.")
