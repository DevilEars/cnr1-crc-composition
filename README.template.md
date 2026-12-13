# cnr1-crc-composition

[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Manuscript: CC BY 4.0](https://img.shields.io/badge/manuscript%20%26%20figures-CC%20BY%204.0-green.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)](.python-version)
[![uv](https://img.shields.io/badge/env-uv-black.svg)](https://docs.astral.sh/uv/)

Reproducible re-analysis of *CNR1* (and *CNR2*) in colorectal cancer.  
**When neural content is measured, the apparent loss of *CNR1* in tumours versus adjacent normal tissue is largely explained by tissue composition, mainly the loss of enteric neural tissue from tumour samples.** Bulk data cannot exclude a smaller loss of *CNR1* in tumour cells; cell-resolved data would settle it.

Public data only (GEO + TCGA via cBioPortal). Full draft: [`paper/manuscript.md`](paper/manuscript.md).

## Key result ({{pooled.n_pairs}} tumour–normal pairs, three cohorts)

Change in *CNR1*, tumour minus adjacent normal (log2, 95% CI):

| | Raw change | Composition-adjusted | Normal-calibrated residual (post hoc) |
|---|---|---|---|
| GSE44076 ({{GSE44076.n_pairs}} pairs) | {{GSE44076.paired_raw.coef:.2f}} ({{GSE44076.paired_raw.ci_low:.2f}} to {{GSE44076.paired_raw.ci_high:.2f}}) | {{GSE44076.paired_adjusted.coef:.2f}} ({{GSE44076.paired_adjusted.ci_low:.2f}} to {{GSE44076.paired_adjusted.ci_high:.2f}}) | {{calib.GSE44076.coef:.2f}} ({{calib.GSE44076.ci_low:.2f}} to {{calib.GSE44076.ci_high:.2f}}) |
| GSE44861 ({{GSE44861.n_pairs}} pairs) | {{GSE44861.paired_raw.coef:.2f}} ({{GSE44861.paired_raw.ci_low:.2f}} to {{GSE44861.paired_raw.ci_high:.2f}}) | {{GSE44861.paired_adjusted.coef:.2f}} ({{GSE44861.paired_adjusted.ci_low:.2f}} to {{GSE44861.paired_adjusted.ci_high:.2f}}) | {{calib.GSE44861.coef:.2f}} ({{calib.GSE44861.ci_low:.2f}} to {{calib.GSE44861.ci_high:.2f}}) |
| GSE104836 ({{GSE104836.n_pairs}} pairs) | {{GSE104836.paired_raw.coef:.2f}} ({{GSE104836.paired_raw.ci_low:.2f}} to {{GSE104836.paired_raw.ci_high:.2f}}) | {{GSE104836.paired_adjusted.coef:.2f}} ({{GSE104836.paired_adjusted.ci_low:.2f}} to {{GSE104836.paired_adjusted.ci_high:.2f}}) | uninformative (R² in normals {{calib.GSE104836.normal_r2:.2f}}) |
| Pooled (fixed effect) | not pooled (I² = {{pooled.paired_raw.i2:.2f}}) | **{{pooled.paired_adjusted.coef:.2f}}** ({{pooled.paired_adjusted.ci_low:.2f}} to {{pooled.paired_adjusted.ci_high:.2f}}; I² = {{pooled.paired_adjusted.i2:.2f}}) | {{calib.pooled.coef:.2f}} ({{calib.pooled.ci_low:.2f}} to {{calib.pooled.ci_high:.2f}}) |

**What limits it:**
- Of three pre-specified robustness criteria, (a) was {{robust.criterion_a.met}}, (b) was {{robust.criterion_b.met}} and (c) was {{robust.criterion_c.met}}. Every failure came from variants that removed or replaced the nervous-system marker panel; without it, {{robust.GSE44076.without_nervous_system.share_of_raw:.0%}} of the raw drop remains in GSE44076.
- *CNR1* is itself expressed in enteric neurons, and {{calib.GSE44076.nervous_system.share_tumours_outside_normal_range:.0%}} of GSE44076 tumours have a neural score outside the range of the normal samples, so both estimates extrapolate.
- The normal-calibrated estimate was added after an independent review, not pre-specified.

All figures in this table come from `results/numbers.json`.

## Quickstart

```bash
git config core.hooksPath .githooks   # once per clone: commit hooks
uv sync                               # Python 3.12 + locked deps
make all                              # fetch → prepare → models → figures → paper (~2 min, ~110 MB)
make check                            # lint + format + tests + audit
make pdf                              # paper/manuscript.pdf for submission (pandoc + typst, no LaTeX)
```

Or open the repository in a GitHub Codespace: the devcontainer sets up Python, uv and the hooks.

Every number in the manuscript and in this README is written by the pipeline into `results/numbers.json` and inserted from templates (`paper/manuscript.template.md`, `README.template.md`). No hand-typed results.

## What’s in the box

| Path | Contents |
|---|---|
| `config.yaml` | Cohorts, marker panels, seed, pre-specified robustness criteria, post hoc analyses (labelled) |
| `src/cnr1crc/` | Fetch, prepare, scores, models, robustness, plots |
| `scripts/` | Numbered pipeline steps |
| `tests/` | Models checked on simulated data with known answers |
| `results/` | Tables, figures, `numbers.json` (committed) |
| `paper/` | Original plan, manuscript template, rendered manuscript |
| `data/README.md` | Sources, terms, provenance |
| `.devcontainer/` | Codespace / dev container setup |
| `AGENTS.md` | Rules for AI coding agents working in this repository |

## Data

- GEO: GSE44076, GSE44861, GSE104836
- TCGA colorectal PanCancer Atlas (cBioPortal)
- Full provenance and checksums: `MANIFEST.json` (generated on fetch) + [`data/README.md`](data/README.md)

## How this was made

A human author working with AI systems, credited by role (the manuscript's contributions
section says the same):

- **De Villiers Neethling:** research question, pre-specified criteria, review and approval of
  every change, responsibility for the content.
- **Claude (Anthropic; Claude Opus 5.5, via the Claude Science plugin and Claude Code):**
  methodology, code, analysis, figures, literature review and first draft.
- **Grok (xAI):** two rounds of independent review of the analysis and manuscript.

All commits are made under the author's identity; AI contributions are credited here and in
the manuscript, not in commit metadata.

## Licence

| Component | Licence | Notes |
|---|---|---|
| Code (`src/`, `scripts/`, `tests/`, `config.yaml`, etc.) | [MIT](LICENSE) | Copyright 2026 De Villiers Neethling |
| Manuscript text and figures (`paper/`, `results/figures/`) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Cite the manuscript / repository |
| Input data | See [`data/README.md`](data/README.md) | Original GEO / TCGA terms apply |

## Citation

Author: De Villiers Neethling, [ORCID 0009-0008-3955-6395](https://orcid.org/0009-0008-3955-6395).
GitHub's "Cite this repository" button uses [`CITATION.cff`](CITATION.cff).

```bibtex
@misc{neethling2026cnr1,
  title={Tissue composition largely explains the apparent loss of CNR1 in colorectal cancer},
  author={Neethling, De Villiers},
  year={2026},
  howpublished={GitHub},
  url={https://github.com/DevilEars/cnr1-crc-composition},
  note={Version v1.0.0-preprint}
}
```
