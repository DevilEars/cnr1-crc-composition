# Paper plan: CNR1 and CNR2 in colorectal cancer

> **Status (13 December 2026):** this is the original research plan, kept as a record of what
> was planned before the analyses were run. Analyses A (replication) and C (robustness) are
> done; B was done only as a Human Protein Atlas lookup; D, E and F are not done. The current
> results and claims are in [`manuscript.md`](manuscript.md), which supersedes this plan.


## Working title

Tissue composition, not tumour-intrinsic silencing, explains most of the apparent loss of *CNR1* in colorectal cancer

## One-sentence pitch

The widely cited loss of the cannabinoid receptor gene *CNR1* in colorectal tumours is mostly an artefact of comparing tumour with adjacent normal tissue that contains nerve and muscle. A smaller residual reduction remains, the genomically stable subtype keeps more *CNR1*, and tumour *CNR2* largely reflects B-cell infiltration.

## Claims and their status

| # | Claim | Evidence so far | Status |
|---|---|---|---|
| C1 | The *CNR1* drop against adjacent normal tissue is explained by tissue composition | GSE44076, 98 pairs: raw mean change −1.44 log2; composition-adjusted intercept +0.04 (95% CI −0.32 to 0.39). Composition explains R² = 0.70 of *CNR1* in normal tissue | Shown in one cohort; needs replication |
| C2 | A smaller tumour-intrinsic reduction remains | Tumour vs healthy mucosa (unpaired), adjusted −0.57 log2 (95% CI −0.86 to −0.27) | Shown in one cohort; weaker design (unpaired) |
| C3 | The genomically stable subtype has higher *CNR1*, independent of composition | TCGA: +0.79 log2 vs CIN (95% CI 0.45 to 1.14), adjusted for site, stage and composition | Needs an independent cohort |
| C4 | The stage association with *CNR1* is a composition effect | TCGA: stage coefficient 0.20 → 0.04 (p = 0.49) after adjustment | Supporting point |
| C5 | Tumour *CNR2* tracks B cells, not T cells | TCGA: ρ = 0.64 with B-cell score; B-cell coefficient 1.20 per SD, T-cell not significant; R² = 0.59 | Needs replication; single-cell check |
| C6 | Neither gene predicts overall survival in TCGA | Cox HR per SD, all CIs include 1 (CNR2 1.05, 95% CI 0.76 to 1.45) | Report as underpowered; contrasts with Martínez-Martínez 2015 |

## Analyses to do

### A. Replication of C1 and C2 (priority 1)

- Find one or two further GEO or ArrayExpress series with paired tumour and adjacent normal colon, ideally RNA-seq, and ideally one with mucosal biopsies.
- Rerun the same paired model: change in *CNR1* regressed on changes in the nervous-system, smooth-muscle and epithelial scores.
- Pre-specify success: the composition-adjusted intercept's 95% CI includes 0, and the raw drop is clearly negative.

### B. Single-cell localisation (priority 1)

- Use a public single-cell atlas of normal colon (full thickness if available, so it includes the muscle layers) and of colorectal tumours.
- Report *CNR1* and *CNR2* expression by cell type: epithelial subtypes, enteric neurons and glia, smooth muscle, fibroblasts, B cells, plasma cells, T cells and myeloid cells.
- Expected: *CNR1* highest in enteric neurons, glia and smooth muscle, low in epithelium; *CNR2* in B cells.

### C. Robustness (priority 2)

- Probe choice: use the mean of all *CNR1* probes, then each probe in turn.
- Marker sets: leave-one-marker-out, plus an alternative published marker panel.
- Deconvolution: compare our marker scores with an established method; check that conclusions hold.
- Measurement error: marker scores are noisy proxies, so regression adjustment is incomplete. Address this with a sensitivity analysis, for example SIMEX (simulation-extrapolation) or a latent-variable model.
- Array floor: *CNR1*, *CNR2*, *GPR55* and *TRPV1* sit near background on HG-U219. Flag their signal range and use RNA-seq cohorts for the main claims where possible.

### D. Subtype replication, C3 (priority 2)

- An independent cohort with subtype labels, for example GSE39582 (about 560 tumours with MSI and CIMP annotation), or CMS labels.
- Test whether the GS/CIMP-negative excess of *CNR1* holds after composition adjustment.
- Relate this to Gustafsson 2011, where CIMP modified the CB1–grade association.

### E. Methylation (priority 3, optional)

- Test *CNR1* promoter methylation against expression, adjusted for composition.
- Data route: TCGA 450K data was not reachable through the plugin's declared requests. Either download the methylation matrix manually from GDC or find a GEO methylation series with matched expression.
- If unavailable, state it as a limitation.

### F. Immune follow-up, C5 (priority 3)

- Replicate *CNR2* vs B-cell score in a second cohort.
- Test whether a yes/no *CNR2* call on bulk tissue (as in Martínez-Martínez 2015) separates B-cell-rich from B-cell-poor tumours.

## Figures

1. **Study design and composition.** Schematic of the tissue layers sampled in adjacent normal tissue versus tumour; single-cell *CNR1* by cell type.
2. **Main result.** *CNR1* against nervous-system score in normal tissue; raw versus adjusted estimates in the paired and mucosa comparisons; replication cohort alongside.
3. **TCGA.** *CNR1* by subtype before and after adjustment; stage effect before and after adjustment.
4. **CNR2.** *CNR2* against B-cell score; single-cell *CNR2*; survival models.
5. **Supplement.** Robustness grid (probes, marker sets, deconvolution method, measurement-error correction); the other cannabinoid-system genes.

Existing drafts: `cannabinoid_genes_colon.png`, `cnr1_by_subtype.png`, `cnr1_cnr2_composition.png`.

## Data sources

| Source | Use | Reference |
|---|---|---|
| GEO GSE44076 | Paired tumour/normal plus healthy mucosa (HG-U219 arrays) | PMID 25215506 |
| cBioPortal `coadread_tcga_pan_can_atlas_2018` | Expression, subtype, stage, survival | TCGA, Cell 2018 (PMID 29625048) |
| Replication cohorts | To be selected (analysis A) | |
| Single-cell atlas | To be selected (analysis B) | |
| GSE39582 (candidate) | Subtype replication (analysis D) | |

## Repository and reproducibility

- One repository, created from DevilEars/repo-template so it inherits the agent rules in AGENTS.md.
- Structure:
  - `scripts/` holds numbered steps: `01_fetch_tcga.py`, `02_fetch_geo.py`, `03_composition_models.py` and so on.
  - `data/` holds a README with accession numbers and download notes; raw data is not committed.
  - `results/` holds tables and figures written by the scripts.
  - `paper/` holds the manuscript in Markdown.
- Every number in the manuscript is generated by a script, with fixed package versions in a lock file.
- Agree the plan before writing to the repository; commit only after an explicit OK.

## Manuscript outline

1. **Introduction.** CB1 as a proposed tumour suppressor in colorectal cancer; promoter methylation (Wang 2008); mixed protein and prognosis data; CB1 sits in nerve and muscle as well as epithelium (Wright 2005).
2. **Methods.** Data sources, marker scores, paired and adjusted models, subtype and survival analyses, multiple-testing correction, robustness checks, single-cell analysis.
3. **Results.** In the order of the claims table.
4. **Discussion.** Reinterpreting the methylation and immunohistochemistry literature; the GS subtype; *CNR2* as an immune readout and the conflict with Martínez-Martínez 2015; limitations (bulk data, one array platform, observational design, no wet-lab validation).
5. **AI-use statement.** Analyses run with Claude (Claude Science plugin); full code and logs in the repository.

## Venue

**Primary target: aiXiv** (aixiv.science), an open-access archive that accepts AI- and human-authored papers.

- **How it works:** a paper is posted once three of five AI reviewers vote to accept; feedback comes back in minutes, and authors revise and resubmit in a loop. It also screens for hidden prompts aimed at its reviewers.
- **Status:** early-stage. One of its creators has said it was not yet formally accepting papers while the team refined its reviewers. Check the site's current submission route before we finish the manuscript.
- **Known weakness:** its AI reviewers have been reported to catch numerical inconsistencies and mismatched references, but to rate novelty and impact too generously. We should hold ourselves to a stricter bar than its acceptance vote.
- **Open questions to settle before submitting:** whether it takes biology papers (most of its content so far is AI/CS), required format (LaTeX, PDF or Markdown), licence, and how authorship and AI involvement are declared.
- **Practical consequence for the paper:** keep the manuscript tight and fully consistent (every number traceable to a script), because consistency is what its reviewers check best.

**Secondary options (not pursued for now):** a human-authored bioRxiv preprint with an AI-use statement, for visibility to cancer researchers; JAIGP for a journal-style AI-authored track.

## Risks

- **Replication fails (A).** The paper becomes a narrower report on one cohort plus the TCGA stage and subtype findings.
- **Single-cell data shows epithelial *CNR1* (B).** The composition argument weakens, and C2 becomes the main story.
- **Reviewers ask for wet-lab validation.** Frame the work as computational re-analysis; suggest *CNR1* RNA in situ hybridisation on tumour and normal sections as the decisive experiment.

## Order of work

| Step | Analyses | Sessions |
|---|---|---|
| 1 | A (replication) and B (single-cell) | 1–2 |
| 2 | C (robustness) and D (subtype replication) | 1–2 |
| 3 | Repository set-up: move all steps into scripts; final figures | 1 |
| 4 | Manuscript draft; E and F if time allows | 1 |

## References already checked

Wang 2008, Cancer Res, 10.1158/0008-5472.CAN-08-0896 · Hasenoehrl 2018, Int J Cancer, 10.1002/ijc.31030 · Gustafsson 2011, PLoS One, 10.1371/journal.pone.0023003 · Jung 2013, Oncol Lett, 10.3892/ol.2012.1081 · Tutino 2019, Cancers, 10.3390/cancers11050708 · Wright 2005, Gastroenterology, 10.1016/j.gastro.2005.05.026 · Martínez-Martínez 2015, Oncoscience, 10.18632/oncoscience.119 · Grill 2019, Sci Rep, 10.1038/s41598-019-38865-4 · Iden 2023, Int J Mol Sci, 10.3390/ijms24044060 · Rayman 2007, Leuk Lymphoma, 10.1080/10428190701377030 (not read in full) · Zeng 2019, Oncol Lett, 10.3892/ol.2019.10545 (not read in full)
