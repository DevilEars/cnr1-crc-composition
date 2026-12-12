# cnr1-crc-composition

Reproducible re-analysis of cannabinoid receptor genes (*CNR1*, *CNR2*) in colorectal cancer,
testing how much of the reported tumour loss of *CNR1* is explained by tissue composition.
Public data only (GEO, TCGA via cBioPortal). The paper plan is in [`paper/plan.md`](paper/plan.md).

## Requirements

[uv](https://docs.astral.sh/uv/) and `make`. uv installs Python 3.12 (`.python-version`) and
the locked dependencies (`uv.lock`).

## Run

```bash
uv sync          # create the environment from the lockfile
make all         # fetch → prepare → models → figures → paper (about a minute; ~110 MB download)
make check       # lint, tests, dependency audit (what CI runs)
```

| Step | Script | Output |
|---|---|---|
| fetch | `scripts/01_fetch.py` | `data/raw/` and `MANIFEST.json` (not committed) |
| prepare | `scripts/02_prepare.py` | `data/processed/*.parquet` (not committed) |
| models | `scripts/03_models.py` | `results/tables/*.csv`, `results/numbers.json` |
| figures | `scripts/04_figures.py` | `results/figures/*.png` |
| paper | `scripts/05_render_paper.py` | `paper/manuscript.md`, filled from `numbers.json` |

Analyses are configured in [`config.yaml`](config.yaml): cohorts, gene sets, marker panels and
the random seed. Add a replication cohort there, not in code.

## Layout

```
config.yaml          cohorts, gene sets, marker panels, seed
src/cnr1crc/         fetch, manifest, prepare, scores, models, plots, numbers
scripts/             numbered pipeline steps (thin wrappers)
tests/               models checked on simulated data with known answers
results/             tables, figures and numbers.json (committed)
paper/               plan, manuscript template, rendered manuscript
data/README.md       sources, terms and provenance
```

## Licence

Code: MIT (see `LICENSE`). Manuscript text and figures in `paper/` and `results/figures/`:
CC BY 4.0. Data: see [`data/README.md`](data/README.md).
