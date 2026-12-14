.PHONY: manifest lint test

manifest:
	uv run --locked python scripts/01_manifest.py

lint:
	uv run --locked ruff check scripts tests
	uv run --locked ruff format --check scripts tests
	uv run --locked --group curation ty check --extra-search-path scripts scripts tests

test:
	uv run --locked --group curation pytest -q

.PHONY: plates
plates:
	uv run --locked python scripts/02_targets.py plates

.PHONY: panel
panel: plates
	uv run --locked python scripts/02_targets.py panel

.PHONY: identity
identity:
	uv run --locked --group curation python scripts/compound_identity.py

.PHONY: variation
variation:
	uv run --locked python scripts/02_targets.py variation

.PHONY: targets
targets: panel identity
	uv run --locked python scripts/02_targets.py variation
	uv run --locked python scripts/mechanisms.py

.PHONY: gate
gate:
	uv run --locked python scripts/cohort_gate.py

.PHONY: profiles
profiles: gate
	uv run --locked python scripts/03_profiles.py

.PHONY: controls
controls: profiles
	uv run --locked python scripts/04_controls.py

.PHONY: h1
h1: controls
	uv run --locked python scripts/05_hypothesis.py

.PHONY: report
report: h1
	uv run --locked python scripts/06_report.py

.PHONY: reproduce reproduce-full explore
reproduce:
	OPENBLAS_NUM_THREADS=1 uv run --locked python -u scripts/reproduce.py

reproduce-full:
	OPENBLAS_NUM_THREADS=1 uv run --locked python -u scripts/reproduce.py --full

explore: h1
	OPENBLAS_NUM_THREADS=1 uv run --locked python -u scripts/explore.py
	uv run --locked python scripts/06_report.py
