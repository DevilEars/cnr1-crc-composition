# Tissue composition, not tumour-intrinsic silencing, explains most of the apparent loss of *CNR1* in colorectal cancer

*Draft skeleton. Values in double braces are filled from `results/numbers.json` by
`scripts/05_render_paper.py`; never type a number by hand.*

## Results (draft)

### *CNR1* loss against adjacent normal tissue is a composition effect

In {{GSE44076.n_pairs}} paired tumour and adjacent-normal samples (GSE44076), *CNR1* was lower in
{{GSE44076.cnr1_pct_lower:.0f}}% of tumours (median fold change {{GSE44076.cnr1_fold_change:.2f}}).
In non-tumour tissue, *CNR1* tracked the enteric nervous-system score (Spearman ρ =
{{GSE44076.rho_nervous:.2f}}) and the smooth-muscle score (ρ = {{GSE44076.rho_smooth:.2f}}); the
composition scores explained R² = {{GSE44076.nontumour_r2:.2f}} of its variance. The raw paired
change was {{GSE44076.paired_raw.coef:.2f}} log2 (95% CI {{GSE44076.paired_raw.ci_low:.2f}} to
{{GSE44076.paired_raw.ci_high:.2f}}); after adjusting for the change in composition it was
{{GSE44076.paired_adjusted.coef:.2f}} (95% CI {{GSE44076.paired_adjusted.ci_low:.2f}} to
{{GSE44076.paired_adjusted.ci_high:.2f}}).

### Replication in two further paired cohorts

We repeated the paired analysis in GSE44861 ({{GSE44861.n_pairs}} pairs, Affymetrix arrays) and
GSE104836 ({{GSE104836.n_pairs}} pairs, RNA-seq). The raw paired change in *CNR1* was
{{GSE44861.paired_raw.coef:.2f}} log2 (95% CI {{GSE44861.paired_raw.ci_low:.2f}} to
{{GSE44861.paired_raw.ci_high:.2f}}) and {{GSE104836.paired_raw.coef:.2f}} (95% CI
{{GSE104836.paired_raw.ci_low:.2f}} to {{GSE104836.paired_raw.ci_high:.2f}}); after adjusting for
the change in composition it was {{GSE44861.paired_adjusted.coef:.2f}} (95% CI
{{GSE44861.paired_adjusted.ci_low:.2f}} to {{GSE44861.paired_adjusted.ci_high:.2f}}) and
{{GSE104836.paired_adjusted.coef:.2f}} (95% CI {{GSE104836.paired_adjusted.ci_low:.2f}} to
{{GSE104836.paired_adjusted.ci_high:.2f}}). In GSE44861 non-tumour tissue, the composition scores
explained R² = {{GSE44861.nontumour_r2:.2f}} of *CNR1* variance. The raw changes differed
markedly between cohorts (I² = {{pooled.paired_raw.i2:.2f}}; Cochran's Q p =
{{pooled.paired_raw.q_p:.1g}}), so we pooled only the adjusted changes. Across all three
cohorts ({{pooled.n_pairs}} pairs; fixed-effect, inverse-variance weights from each model's
standard error), the adjusted change was {{pooled.paired_adjusted.coef:.2f}} log2 (95% CI {{pooled.paired_adjusted.ci_low:.2f}} to
{{pooled.paired_adjusted.ci_high:.2f}}; Q = {{pooled.paired_adjusted.q:.2f}},
{{pooled.paired_adjusted.q_df}} df, p = {{pooled.paired_adjusted.q_p:.2f}}; I² =
{{pooled.paired_adjusted.i2:.2f}}). This residual heterogeneity comes mainly from GSE104836
({{GSE104836.n_pairs}} pairs), which contributes {{GSE104836.paired_adjusted.q_contrib:.2f}} of
Q; its adjusted estimate is the least precise of the three (SE
{{GSE104836.paired_adjusted.se:.2f}} log2).

### A smaller residual reduction against healthy mucosa

Against healthy mucosal biopsies, tumours remained lower after adjustment:
{{GSE44076.vs_mucosa_adjusted.coef:.2f}} log2 (95% CI {{GSE44076.vs_mucosa_adjusted.ci_low:.2f}}
to {{GSE44076.vs_mucosa_adjusted.ci_high:.2f}}).

### Subtype and stage in TCGA

Among {{tcga.n_subtyped}} subtyped TCGA tumours, genomically stable tumours had higher *CNR1*
than CIN tumours after adjustment for site, stage and composition
({{tcga.cnr1_composition.gs.coef:.2f}} log2, 95% CI {{tcga.cnr1_composition.gs.ci_low:.2f}} to
{{tcga.cnr1_composition.gs.ci_high:.2f}}). The stage coefficient fell from
{{tcga.cnr1_base.stage.coef:.2f}} to {{tcga.cnr1_composition.stage.coef:.2f}} (p =
{{tcga.cnr1_composition.stage.p:.2f}}) once composition was included.

### *CNR2* tracks B cells

Tumour *CNR2* correlated with the B-cell score (ρ = {{tcga.cnr2_rho_bcell:.2f}}) more than with T
cells (ρ = {{tcga.cnr2_rho_tcell:.2f}}); immune scores explained R² = {{tcga.cnr2_joint_r2:.2f}}.
*CNR2* did not predict overall survival (HR per SD {{tcga.cnr2_cox.hr_per_sd:.2f}}, 95% CI
{{tcga.cnr2_cox.ci_low:.2f}} to {{tcga.cnr2_cox.ci_high:.2f}}).
