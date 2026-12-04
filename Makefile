.PHONY: manifest test

manifest:
	uv run --locked python scripts/01_manifest.py

test:
	uv run --locked pytest -q
