# cnr1-crc-composition

[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Manuscript: CC BY 4.0](https://img.shields.io/badge/manuscript%20%26%20figures-CC%20BY%204.0-green.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)](.python-version)
[![uv](https://img.shields.io/badge/env-uv-black.svg)](https://docs.astral.sh/uv/)

Reproducible re-analysis of *CNR1* (and *CNR2*) in colorectal cancer.  
**In bulk tissue, most of the apparent loss of *CNR1* in tumours versus adjacent normal tissue is explained by tissue composition, above all by differences in enteric neural content. In the largest single-cell dataset, tumour epithelium also loses the low-level *CNR1* that normal colonocytes express.**

Public data only (GEO + TCGA via cBioPortal). The current version is on aiXiv as [aixiv.261228.000001](https://aixiv.science/abs/aixiv.261228.000001) and tagged `v2.0.0-preprint`; the earlier version is [aixiv.261213.000016](https://www.aixiv.science/abs/aixiv.261213.000016), tagged `v1.0.0-preprint`. aiXiv holds the two as separate records, not as two versions of one paper.

## Bulk result ({{pooled.n_pairs}} tumour–normal pairs, three cohorts)

Change in *CNR1*, tumour minus adjacent normal (log2, 95% CI):

| | Raw change | Composition-adjusted | Normal-calibrated residual (post hoc) |
|---|---|---|---|
| GSE44076 ({{GSE44076.n_pairs}} pairs) | {{GSE44076.paired_raw.coef:.2f}} ({{GSE44076.paired_raw.ci_low:.2f}} to {{GSE44076.paired_raw.ci_high:.2f}}) | {{GSE44076.paired_adjusted.coef:.2f}} ({{GSE44076.paired_adjusted.ci_low:.2f}} to {{GSE44076.paired_adjusted.ci_high:.2f}}) | {{calib.GSE44076.coef:.2f}} ({{calib.GSE44076.ci_low:.2f}} to {{calib.GSE44076.ci_high:.2f}}) |
| GSE44861 ({{GSE44861.n_pairs}} pairs) | {{GSE44861.paired_raw.coef:.2f}} ({{GSE44861.paired_raw.ci_low:.2f}} to {{GSE44861.paired_raw.ci_high:.2f}}) | {{GSE44861.paired_adjusted.coef:.2f}} ({{GSE44861.paired_adjusted.ci_low:.2f}} to {{GSE44861.paired_adjusted.ci_high:.2f}}) | {{calib.GSE44861.coef:.2f}} ({{calib.GSE44861.ci_low:.2f}} to {{calib.GSE44861.ci_high:.2f}}) |
| GSE104836 ({{GSE104836.n_pairs}} pairs) | {{GSE104836.paired_raw.coef:.2f}} ({{GSE104836.paired_raw.ci_low:.2f}} to {{GSE104836.paired_raw.ci_high:.2f}}) | {{GSE104836.paired_adjusted.coef:.2f}} ({{GSE104836.paired_adjusted.ci_low:.2f}} to {{GSE104836.paired_adjusted.ci_high:.2f}}) | uninformative (R² in normals {{calib.GSE104836.normal_r2:.2f}}) |
| Pooled (fixed effect) | not pooled (I² = {{pooled.paired_raw.i2:.2f}}) | **{{pooled.paired_adjusted.coef:.2f}}** ({{pooled.paired_adjusted.ci_low:.2f}} to {{pooled.paired_adjusted.ci_high:.2f}}; I² = {{pooled.paired_adjusted.i2:.2f}}) | {{calib.pooled.coef:.2f}} ({{calib.pooled.ci_low:.2f}} to {{calib.pooled.ci_high:.2f}}) |

**What limits it:**
- Of three pre-specified robustness criteria, (a) was {{robust.criterion_a.met}}, (b) was {{robust.criterion_b.met}} and (c) was {{robust.criterion_c.met}}. Every failure came from variants that removed or replaced the nervous-system marker panel; without it, {{robust.GSE44076.without_nervous_system.share_of_raw:.0%}} of the raw drop remains in GSE44076.
- The linear adjusted model fails a test of linearity in every cohort. A spline model without that assumption (post hoc, decision rule fixed before fitting) was {{spline.rule_met}}, but gives {{spline.GSE44076.coef:.2f}} ({{spline.GSE44076.ci_low:.2f}} to {{spline.GSE44076.ci_high:.2f}}) and {{spline.GSE44861.coef:.2f}} ({{spline.GSE44861.ci_low:.2f}} to {{spline.GSE44861.ci_high:.2f}}): a small residual drop cannot be excluded.
- *CNR1* is itself expressed in enteric neurons, and {{calib.GSE44076.nervous_system.share_tumours_outside_normal_range:.0%}} of GSE44076 tumours have a neural score outside the range of the normal samples, so both estimates extrapolate.
- The normal-calibrated estimate, random-effects pooling (adjusted HKSJ 95% CI {{pooled_re.paired_adjusted.hksj_ci_low:.2f}} to {{pooled_re.paired_adjusted.hksj_ci_high:.2f}}) and the model checks were added after review, not pre-specified.

## Single-cell result (criteria fixed before any tumour–normal comparison)

| Criterion | Primary (GSE132465, GSE144735) | Replication (GSE178341) |
|---|---|---|
| S1: *CNR1* near absent in normal epithelium | {{sc_primary_S1_met}} | {{sc_replication_S1_met}} |
| S2: tumour vs normal epithelium | {{sc_primary_S2_met}} (too few positive cells) | {{sc_replication_S2_met}}: lower in tumour in {{sc_GSE178341_s2_n_lower}} of {{sc_GSE178341_s2_n_patients}} patients, p = {{sc_GSE178341_s2_p:.1e}} (test chosen after S2 became testable) |
| S3: stromal carriers ≥ {{sc_crit_s3_min_ratio}}× epithelial detection | {{sc_primary_S3_met}} | {{sc_replication_S3_met}} |
| S4 (main): fewer *CNR1*-carrying stromal cells in tumour | {{sc_primary_S4_met}} ({{sc_primary_s4_n_lower}} of {{sc_primary_s4_n_patients}}, p = {{sc_primary_s4_p:.3f}}) | {{sc_replication_S4_met}} ({{sc_replication_s4_n_lower}} of {{sc_replication_s4_n_patients}}, p = {{sc_replication_s4_p:.2f}}) |
| S5: *CNR2* mainly in B cells | {{sc_primary_S5_met}} | {{sc_replication_S5_met}} |

A post hoc decomposition of the single-cell pseudo-bulk change finds almost no composition effect within the dissociated mucosa; in GSE178341 the change ({{sc_GSE178341_decomp_full_log2:.2f}} log2) comes from tumour epithelium ({{sc_GSE178341_decomp_epithelial_log2:.2f}}). That the bulk composition effect sits in neural and muscle layers, which these samples barely capture, is an inference, not an observation.

All figures in these tables come from `results/numbers.json` and `results/numbers_single_cell.json`.

## Quickstart

```bash
git config core.hooksPath .githooks   # once per clone: commit hooks
uv sync                               # Python 3.12 + locked deps
make all                              # fetch → prepare → models → single cell → figures → paper (~15 min, ~1.5 GB)
make single-cell                      # the single-cell step alone (~1.4 GB download, ~10 GB free disk)
make check                            # lint + format + tests + audit
make pdf                              # paper/manuscript.pdf for submission (pandoc + typst, no LaTeX)
```

Or open the repository in a GitHub Codespace: the devcontainer sets up Python, uv and the hooks.

Every number in the manuscript and in this README is written by the pipeline into `results/numbers.json` or `results/numbers_single_cell.json` and inserted from templates (`paper/manuscript.template.md`, `README.template.md`). No hand-typed results.

## What’s in the box

| Path | Contents |
|---|---|
| `config.yaml` | Cohorts, marker panels, seed, pre-specified robustness and single-cell criteria, post hoc analyses (labelled) |
| `src/cnr1crc/` | Fetch, prepare, scores, models, robustness, single cell, plots |
| `scripts/` | Numbered pipeline steps |
| `tests/` | Models checked on simulated data with known answers |
| `results/` | Tables, figures, `numbers.json` and `numbers_single_cell.json` (committed) |
| `paper/` | Original plan, manuscript template, rendered manuscript |
| `data/README.md` | Sources, terms, provenance |
| `.devcontainer/` | Codespace / dev container setup |
| `AGENTS.md` | Rules for AI coding agents working in this repository |

## Data

- GEO bulk: GSE44076, GSE44861, GSE104836
- GEO single cell: GSE132465, GSE144735 (Lee et al. 2020), GSE178341 (Pelka et al. 2021)
- TCGA colorectal PanCancer Atlas (cBioPortal)
- Full provenance and checksums: `MANIFEST.json` (generated on fetch) + [`data/README.md`](data/README.md)

## How this was made

A human author working with AI systems, credited by role (the manuscript's contributions
section says the same):

- **De Villiers Neethling:** research question, pre-specified criteria, review and approval of
  every change, responsibility for the content.
- **Claude (Anthropic; Claude Opus 5.5, via the Claude Science plugin and Claude Code):**
  methodology, code, analysis, figures, literature review and first draft.
- **Grok (xAI):** independent review of the analysis and manuscript, for version 1 and version 2.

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
  title={Tissue composition explains most of the bulk loss of CNR1 in colorectal cancer; tumour epithelium also loses it in the largest single-cell dataset},
  author={Neethling, De Villiers},
  year={2026},
  howpublished={aiXiv preprint aixiv.261228.000001},
  url={https://aixiv.science/abs/aixiv.261228.000001},
  note={Version v2.0.0-preprint; code at https://github.com/DevilEars/cnr1-crc-composition}
}
```
