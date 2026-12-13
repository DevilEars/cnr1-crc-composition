# cnr1-crc-composition

[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Manuscript: CC BY 4.0](https://img.shields.io/badge/manuscript%20%26%20figures-CC%20BY%204.0-green.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)](.python-version)
[![uv](https://img.shields.io/badge/env-uv-black.svg)](https://docs.astral.sh/uv/)

Reproducible re-analysis of *CNR1* (and *CNR2*) in colorectal cancer.  
**Most of the apparent loss of *CNR1* in tumours versus adjacent normal is explained by tissue composition (mainly loss of enteric neural tissue), not by reduced expression in tumour cells.**

Public data only (GEO + TCGA via cBioPortal). Full draft: [`paper/manuscript.md`](paper/manuscript.md).

## Key result (155 paired samples, three cohorts)

| | Raw change | Composition-adjusted |
|---|---|---|
| Pooled (fixed-effect) | −0.99 log2 (I² = 0.94) | **0.03 log2** (95% CI −0.14 to 0.19, I² = 0.28) |
| GSE44076 (n = 98) | −1.44 | 0.04 |
| GSE44861 (n = 47) | −0.38 | 0.05 |

Pre-specified robustness criteria (a) and (b) were not met; (c) was met. Failures concentrated in variants that removed the nervous-system marker panel.

## Quickstart

```bash
uv sync          # Python 3.12 + locked deps
make all         # fetch → prepare → models → figures → paper (~1 min, ~110 MB)
make check       # lint + tests + audit
```

Every number in the manuscript is written by the pipeline into `results/numbers.json` and inserted automatically. No hand-typed results.

## What’s in the box

| Path | Contents |
|---|---|
| `config.yaml` | Cohorts, marker panels, seed, pre-specified robustness criteria |
| `src/cnr1crc/` | Fetch, prepare, scores, models, robustness, plots |
| `scripts/` | Numbered pipeline steps |
| `tests/` | Models checked on simulated data with known answers |
| `results/` | Tables, figures, `numbers.json` (committed) |
| `paper/` | Plan, template, rendered manuscript |
| `data/README.md` | Sources, terms, provenance |

## Data

- GEO: GSE44076, GSE44861, GSE104836
- TCGA colorectal PanCancer Atlas (cBioPortal)
- Full provenance and checksums: `MANIFEST.json` (generated on fetch) + [`data/README.md`](data/README.md)

## Licence

| Component | Licence | Notes |
|---|---|---|
| Code (`src/`, `scripts/`, `tests/`, `config.yaml`, etc.) | [MIT](LICENSE) | Copyright 2026 De Villiers Neethling |
| Manuscript text and figures (`paper/`, `results/figures/`) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Cite the manuscript / repository |
| Input data | See [`data/README.md`](data/README.md) | Original GEO / TCGA terms apply |

## Citation

```bibtex
@misc{neethling2026cnr1,
  title={Tissue composition, not tumour-intrinsic silencing, explains most of the apparent loss of CNR1 in colorectal cancer},
  author={Neethling, De Villiers},
  year={2026},
  howpublished={GitHub},
  url={https://github.com/DevilEars/cnr1-crc-composition}
}
```
