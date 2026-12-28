# Full pipeline: `make all`. Each step reruns only when its inputs change.
# CI does not run this (it needs network and ~100 MB of downloads); it runs `make check`.

RUN := uv run python
MANIFEST := data/raw/MANIFEST.json
PROCESSED := data/processed/tcga.parquet
NUMBERS := results/numbers.json
SC_NUMBERS := results/numbers_single_cell.json
FIGURES := results/figures/fig_composition.png
PAPER := paper/manuscript.md
SRC := $(wildcard src/cnr1crc/*.py) config.yaml

.PHONY: all fetch prepare models single-cell figures paper pdf check clean

all: paper figures

fetch: $(MANIFEST)
$(MANIFEST): scripts/01_fetch.py config.yaml
	$(RUN) scripts/01_fetch.py

prepare: $(PROCESSED)
$(PROCESSED): scripts/02_prepare.py $(MANIFEST) $(SRC)
	$(RUN) scripts/02_prepare.py

models: $(NUMBERS)
$(NUMBERS): scripts/03_models.py $(PROCESSED) $(SRC)
	$(RUN) scripts/03_models.py

# Single-cell analysis: fetches its own GEO files (~1.4 GB) and needs ~10 GB of free disk
single-cell: $(SC_NUMBERS)
$(SC_NUMBERS): scripts/03b_single_cell.py $(SRC)
	$(RUN) scripts/03b_single_cell.py

figures: $(FIGURES)
$(FIGURES): scripts/04_figures.py $(NUMBERS) $(SRC)
	$(RUN) scripts/04_figures.py

paper: $(PAPER)
$(PAPER): scripts/05_render_paper.py paper/manuscript.template.md README.template.md $(NUMBERS) $(SC_NUMBERS)
	$(RUN) scripts/05_render_paper.py

# PDF for submission, built from the rendered manuscript; byte-reproducible, committed
pdf: paper figures
	uv run --group paper python scripts/06_build_pdf.py

check:
	uv run ruff check .
	uv run ruff format --check .
	uv run pytest
	# CVE-2026-137940 (pillow): ImageMath crashes on an INT32_MIN / -1 division.
	# This repo never calls ImageMath, so the code path is unreachable here.
	# No fixed release exists yet (the fix is merged for 13.1.0); pinning an older
	# pillow would trade one unreachable bug for ~70 reachable ones. Drop this flag
	# once 13.1.0 is on PyPI; tests/test_dependencies.py fails when that happens.
	uv run pip-audit --skip-editable --ignore-vuln CVE-2026-137940

clean:
	rm -rf data/processed
