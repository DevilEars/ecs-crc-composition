.PHONY: fetch prepare models figures paper all check clean sync-template

# Thin wrappers. Analyses change through config.yaml.

fetch:
	uv run python scripts/01_fetch.py

prepare:
	uv run python scripts/02_prepare.py

models:
	uv run python scripts/03_models.py

figures:
	uv run python scripts/04_figures.py

paper:
	uv run python scripts/05_render_paper.py

all: fetch prepare models figures paper

check:
	uv run ruff check .
	uv run ruff format --check .
	uv run pytest
	# CVE-2026-137940 (pillow): ImageMath crashes on an INT32_MIN / -1 division.
	# pillow arrives transitively through lifelines; nothing here calls ImageMath, so
	# the code path is unreachable. No fixed release exists yet (the fix is merged for
	# 13.1.0); pinning an older pillow would trade one unreachable bug for ~70 reachable
	# ones. Drop this flag once 13.1.0 is on PyPI; tests/test_dependencies.py fails then.
	uv run pip-audit --skip-editable --ignore-vuln CVE-2026-137940

clean:
	rm -rf data/raw/* data/processed/* results/* paper/manuscript.md
	find . -type d -name __pycache__ -exec rm -rf {} +

# Keep in step with repo-template. Resolve conflicts in favour of the Python layer.
sync-template:
	git fetch upstream
	git merge upstream/main
