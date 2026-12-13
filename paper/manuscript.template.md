# Tissue composition largely explains the apparent loss of *CNR1* in colorectal cancer

De Villiers Neethling ([ORCID 0009-0008-3955-6395](https://orcid.org/0009-0008-3955-6395)), independent researcher, South Africa

<!-- Values in double braces are filled from results/numbers.json by
scripts/05_render_paper.py. Edit this template, never paper/manuscript.md, and never type a
result by hand. -->

## Abstract

**Background.** The cannabinoid receptor gene *CNR1* is reported to be lost in colorectal
cancer, and its silencing has been proposed as a tumour-suppressive mechanism. These reports
compare tumours with adjacent normal tissue, which contains enteric nerves and smooth muscle
that tumours largely lack.

**Methods.** We re-analysed public expression data from three paired tumour and adjacent-normal
cohorts ({{pooled.n_pairs}} pairs) and {{tcga.n_subtyped}} subtyped TCGA tumours. We scored
nervous-system, smooth-muscle and epithelial content from marker genes and regressed the
paired tumour-minus-normal change in *CNR1* on the paired change in these scores, so that the
intercept estimates the change not explained by composition. Robustness criteria were fixed
before the robustness analyses were run. After an independent review we added, post hoc, a
second estimate that calibrates *CNR1* on composition in normal tissue only and predicts each
tumour from its own composition.

**Results.** *CNR1* was lower in tumours in all three cohorts (pooled raw change
{{pooled.paired_raw.coef:.2f}} log2), but the raw changes were highly heterogeneous (I² =
{{pooled.paired_raw.i2:.2f}}). After composition adjustment the pooled change was
{{pooled.paired_adjusted.coef:.2f}} log2 (95% CI {{pooled.paired_adjusted.ci_low:.2f}} to
{{pooled.paired_adjusted.ci_high:.2f}}; I² = {{pooled.paired_adjusted.i2:.2f}}). Random gene
sets did not remove the drop, and known tumour-normal changes in
{{robust.criterion_c.n_kept}} of {{robust.criterion_c.n_controls}} epithelial control genes
survived adjustment. Of three pre-specified robustness criteria, (a) was
{{robust.criterion_a.met}}, (b) was {{robust.criterion_b.met}} and (c) was
{{robust.criterion_c.met}}; every failing variant removed or replaced the baseline
nervous-system panel, and removing it left an adjusted reduction of
{{robust.pooled.without_nervous_system.coef:.2f}} log2 in the pooled estimate. Calibrated on
normal tissue, tumours showed no clear shortfall from their predicted *CNR1* (pooled residual
{{calib.pooled.coef:.2f}} log2, 95% CI {{calib.pooled.ci_low:.2f}} to {{calib.pooled.ci_high:.2f}}),
although most tumours had less neural content than any normal sample, so both estimates
extrapolate. Against
healthy mucosal biopsies, a smaller adjusted reduction remained
({{GSE44076.vs_mucosa_adjusted.coef:.2f}} log2). In TCGA, genomically stable tumours had higher
*CNR1* than chromosomally unstable tumours after adjustment, the association of *CNR1* with stage
disappeared, and tumour *CNR2* tracked B-cell content.

**Conclusions.** When neural content is measured, the apparent loss of *CNR1* in colorectal
tumours is largely explained by the loss of enteric neural and muscle tissue from the sample.
Pre-specified robustness criteria were only partly met, and bulk data cannot exclude a smaller
loss of *CNR1* in tumour cells; single-cell or in situ studies of tumour and adjacent tissue
would settle it. Studies of *CNR1* in bulk tumour tissue should adjust for tissue composition.

## Introduction

The type 1 cannabinoid receptor (CB1, encoded by *CNR1*) has been proposed as a tumour
suppressor in colorectal cancer. Wang and colleagues reported that *CNR1* expression is reduced
in human colorectal tumours through promoter methylation and that loss of CB1 accelerates
intestinal tumour growth in mice [1]. Lower CB1 has since been reported in metastatic colorectal
cancer [2], and in mouse models CB1 and the related receptor GPR55 had opposing effects on
colorectal tumour growth [3]. Studies of CB1 protein in tumours gave a less consistent picture,
with associations with prognosis that varied between subgroups of patients [4, 5].

In the healthy human colon, CB1 has been detected in the epithelium, in smooth muscle and in the
enteric nervous system [6]. In the Human Protein Atlas single-cell data, *CNR1* is enriched in
neurons and pericytes and is not enriched in colonic epithelial cells [7]. A tumour sample consists mainly of malignant epithelium and its stroma,
while an adjacent-normal sample can include submucosal and muscular layers with their enteric
plexuses. A lower *CNR1* signal in tumours could therefore reflect a difference in which tissues
were sampled rather than a change within any cell. We are not aware of a study that has tested
this directly.

We asked how much of the tumour-normal difference in *CNR1* remains after adjusting for tissue
composition, whether the answer replicates across cohorts and platforms, and whether it holds up
against alternative marker panels, scoring methods, random gene sets and positive controls. We
also examined *CNR1* across molecular subtypes and stages in TCGA, and *CNR2*, which encodes the
CB2 receptor and has been linked to prognosis in colorectal cancer [8].

## Methods

### Data

Paired tumour and adjacent-normal samples came from three Gene Expression Omnibus series:
GSE44076 ({{GSE44076.n_pairs}} pairs on Affymetrix HG-U219 arrays, with healthy mucosal biopsies
from donors without cancer) [9, 10], GSE44861 ({{GSE44861.n_pairs}} pairs on Affymetrix HT_HG-U133A
arrays) [11] and GSE104836 ({{GSE104836.n_pairs}} pairs, RNA-seq, values as log2(TPM + 1)) [12]. Array
data were used as processed by the submitters; where a gene had several probe sets, we kept the
one with the highest mean signal. TCGA colorectal
tumours (PanCancer Atlas) with RNA-seq expression, clinical stage, overall survival and
molecular subtype (CIN, MSI, GS, POLE) [13, 14] were obtained from cBioPortal [15, 16]. Every
download is recorded with its address, date and checksum in the repository's data manifest.

### Composition scores

For each sample we computed nervous-system (*PHOX2B*, *ELAVL4*, *PRPH*, *S100B*, *PLP1*),
smooth-muscle (*DES*, *ACTG2*, *MYH11*, *CNN1*) and epithelial (*EPCAM*, *CDH1*) scores as the
mean log2 expression of the panel genes. In TCGA, scores were mean z-scores, with additional
panels for fibroblasts and immune cell types. Panels are defined in the repository's
configuration file; any panel gene missing from a platform stops the analysis unless an
alternative gene symbol is declared.

### Paired composition model

For each pair we computed the tumour-minus-normal difference in *CNR1* and in each composition
score, and fitted an ordinary least squares model of the *CNR1* difference on the score
differences. The intercept estimates the change in *CNR1* expected if composition had not
changed (the adjusted change); the mean *CNR1* difference is the raw change. In non-tumour
samples we report the variance in *CNR1* explained by the scores (R²) and Spearman correlations.
For GSE44076 we compared tumours with healthy mucosa in an unpaired model with the same scores
as covariates.

### Pooling

Raw and adjusted changes were pooled across cohorts by fixed-effect inverse-variance weighting,
using each model's standard error. Heterogeneity was summarised with Cochran's Q and I² [17].
Because the raw changes were highly heterogeneous, we report only the pooled adjusted change as
an estimate.

### Robustness analyses

Before running the robustness analyses we fixed three criteria, recorded in the configuration
file: (a) in GSE44076 and GSE44861, every variant's adjusted estimate lies within
±{{robust.criteria.margin_log2}} log2 of zero and its 95% CI includes 0; (b) the pooled
adjusted estimate's 95% CI includes 0 for every variant; (c) in GSE44076, at least
{{robust.criteria.min_controls_kept}} of {{robust.criterion_c.n_controls}} positive-control genes
keep a significant change in the expected direction after adjustment. GSE104836 was too small to
be part of the criteria and is reported only.

Variants were: marker panels taken from single-cell reference data (CZ CELLxGENE CellGuide [18];
the neuronal panel was the author's choice of standard neuronal genes), the baseline panels with
an added pericyte panel, the nervous-system panel split into neuronal and glial panels, each
panel left out in turn, each panel gene left out in turn, scores computed as the first principal
component instead of the mean, and robust regression (Huber's T) instead of least squares. In
variants, panel genes absent from a platform were dropped and recorded; a panel had to keep at
least three genes, or all of its genes if defined with fewer.

As positive controls we used six genes with well-established tumour-normal changes in colorectal
cancer (*CDH3*, *MMP7* and *CLDN1* up; *CA1*, *GUCA2B* and *CLCA4* down), modelled in the same way
as *CNR1*. If composition adjustment removed any tumour-normal difference, these changes would
disappear too. As a null calibration we replaced the baseline panels with
{{null.GSE44076.n_sets}} random gene sets per cohort of the same sizes, each gene matched to a
panel gene's mean-expression decile.

### Normal-calibrated prediction (post hoc)

After an independent review of the draft, and so not part of the pre-specified analyses, we added
a second estimate. Because every tumour in a pair has less neural content than its normal
sample, the paired intercept is an extrapolation to pairs with no change in composition. As an
alternative, we fitted *CNR1* on the composition scores in the paired normal samples only, where
no tumour-intrinsic change can exist, predicted each paired tumour from its own scores, and took
the mean tumour residual as the change not explained by composition. Its 95% CI is a percentile
bootstrap over pairs ({{calib.n_boot}} resamples) that refits the calibration each time. Cohorts were pooled as above, using the
bootstrap standard errors. For each score we report the share of tumours whose value lies
outside the range seen in the normal samples, which shows how far the prediction
extrapolates.

### TCGA analyses

*CNR1* was modelled on molecular subtype (CIN as reference), tumour site and stage, with and
without the composition scores. *CNR2* was related to immune cell scores by Spearman correlation
and a joint linear model. Overall survival was modelled with Cox proportional hazards
regression, with hazard ratios per standard deviation of expression, adjusted for age and stage
[19].

### Software and reproducibility

All analyses ran in Python 3.12 with pandas, statsmodels [20] and lifelines [19], with package
versions locked. One command (`make all`) downloads the data, fits every model, draws the
figures and renders this manuscript; every number in the text is written by the analysis code to
a results file and inserted automatically. New model code is tested on simulated data with known
answers.

## Results

### *CNR1* loss against adjacent normal tissue is a composition effect

In {{GSE44076.n_pairs}} paired tumour and adjacent-normal samples (GSE44076), *CNR1* was lower in
{{GSE44076.cnr1_pct_lower:.0f}}% of tumours (median fold change {{GSE44076.cnr1_fold_change:.2f}}).
In non-tumour tissue, *CNR1* tracked the enteric nervous-system score (Spearman ρ =
{{GSE44076.rho_nervous:.2f}}) and the smooth-muscle score (ρ = {{GSE44076.rho_smooth:.2f}}); the
composition scores explained R² = {{GSE44076.nontumour_r2:.2f}} of its variance. The raw paired
change was {{GSE44076.paired_raw.coef:.2f}} log2 (95% CI {{GSE44076.paired_raw.ci_low:.2f}} to
{{GSE44076.paired_raw.ci_high:.2f}}); after adjusting for the change in composition it was
{{GSE44076.paired_adjusted.coef:.2f}} (95% CI {{GSE44076.paired_adjusted.ci_low:.2f}} to
{{GSE44076.paired_adjusted.ci_high:.2f}}) (Figure 1).

![Figure 1](../results/figures/fig_composition.png)

**Figure 1.** *CNR1* and tissue composition in GSE44076.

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
{{GSE104836.paired_adjusted.se:.2f}} log2) (Figure 2).

![Figure 2](../results/figures/fig_replication.png)

**Figure 2.** Raw and composition-adjusted change in *CNR1* (tumour minus adjacent normal, log2,
95% CI) in each cohort, and the pooled adjusted change.

### Robustness of the adjusted estimate

Before running the robustness analyses we fixed three criteria for the claim that tissue
composition explains the *CNR1* drop: (a) in {{robust.criteria.cohorts}}, every variant's
adjusted estimate lies within ±{{robust.criteria.margin_log2}} log2 of zero and its 95% CI
includes 0; (b) the pooled fixed-effect estimate's 95% CI includes 0 for every variant; and (c)
in {{robust.criteria.control_cohort}}, at least {{robust.criteria.min_controls_kept}} of
{{robust.criterion_c.n_controls}} positive-control genes with established tumour-normal changes
keep a significant change in the expected direction after adjustment. We ran
{{robust.GSE44076.n_variants}} variants per cohort: single-cell reference marker panels, an added
pericyte panel, separate neuron and glia panels, each panel and each panel gene left out in turn,
first-principal-component scores and robust regression (Figure 3).

Criterion (a) was {{robust.criterion_a.met}} ({{robust.criterion_a.n_fail}} of
{{robust.criterion_a.n_variants}} estimates failed), criterion (b) was
{{robust.criterion_b.met}} ({{robust.criterion_b.n_fail}} of {{robust.criterion_b.n_variants}}
pooled CIs excluded 0) and criterion (c) was {{robust.criterion_c.met}}
({{robust.criterion_c.n_kept}} of {{robust.criterion_c.n_controls}} controls kept their change).
{{robust.criterion_a.n_fail_focus_absent}} of the {{robust.criterion_a.n_fail}} failures in (a)
and {{robust.criterion_b.n_fail_focus_absent}} of the {{robust.criterion_b.n_fail}} in (b) came
from variants without the baseline nervous-system panel. Removing that panel left an adjusted
change of {{robust.GSE44076.without_nervous_system.coef:.2f}} log2 in GSE44076 (95% CI
{{robust.GSE44076.without_nervous_system.ci_low:.2f}} to
{{robust.GSE44076.without_nervous_system.ci_high:.2f}}) and
{{robust.pooled.without_nervous_system.coef:.2f}} pooled (95% CI
{{robust.pooled.without_nervous_system.ci_low:.2f}} to
{{robust.pooled.without_nervous_system.ci_high:.2f}}), or
{{robust.GSE44076.without_nervous_system.share_of_raw:.0%}} of the raw drop in GSE44076 and
{{robust.GSE44861.without_nervous_system.share_of_raw:.0%}} in GSE44861. Smooth-muscle and
epithelial scores alone therefore leave a third to a half of the drop unexplained. The
single-cell reference set, which
replaces every baseline panel, the nervous-system panel included, gave
{{robust.GSE44076.scref.coef:.2f}} in GSE44076 (95% CI {{robust.GSE44076.scref.ci_low:.2f}} to
{{robust.GSE44076.scref.ci_high:.2f}}), outside the bound although its CI included 0. Splitting
the nervous-system panel into neuron and glia panels gave
{{robust.GSE44076.glia_separate.coef:.2f}} (95% CI {{robust.GSE44076.glia_separate.ci_low:.2f}}
to {{robust.GSE44076.glia_separate.ci_high:.2f}}). In a post hoc summary, not part of the
pre-specified criteria, all {{robust.criterion_a.n_variants_focus_present}} estimates in
{{robust.criteria.cohorts}} that kept the nervous-system panel stayed within the bound
({{robust.criterion_a.n_fail_focus_present}} failures), ranging from
{{robust.focus_present.adj_min:.2f}} to {{robust.focus_present.adj_max:.2f}} log2. In GSE104836
({{GSE104836.n_pairs}} pairs; reported, not part of the criteria) the estimates ranged from
{{robust.GSE104836.adj_min:.2f}} to {{robust.GSE104836.adj_max:.2f}}
({{robust.GSE104836.n_ci_includes_0}} of {{robust.GSE104836.n_run}} CIs included 0).

The positive controls kept their changes after adjustment in both large cohorts. In GSE44076,
for example, *CA1* changed by {{posctrl.GSE44076.CA1.raw.coef:.2f}} log2 before and
{{posctrl.GSE44076.CA1.adjusted.coef:.2f}} after adjustment, and *CDH3* by
{{posctrl.GSE44076.CDH3.raw.coef:.2f}} and {{posctrl.GSE44076.CDH3.adjusted.coef:.2f}}. In
GSE104836, some controls lost significance after adjustment, consistent with that cohort's low
precision (repository table `positive_controls.csv`).

Against {{null.GSE44076.n_sets}} random gene sets per cohort, matched to the panel genes on
mean expression, the real panels' non-tumour R² exceeded
{{null.GSE44076.real_r2_percentile:.1f}}% of random sets in GSE44076,
{{null.GSE44861.real_r2_percentile:.1f}}% in GSE44861 and
{{null.GSE104836.real_r2_percentile:.1f}}% in GSE104836 (median random-set R²
{{null.GSE44076.null_r2_median:.2f}}, {{null.GSE44861.null_r2_median:.2f}} and
{{null.GSE104836.null_r2_median:.2f}}). Random panels left the drop in place: the median adjusted
change with random sets was {{null.GSE44076.null_adjusted_median:.2f}} log2 in GSE44076,
{{null.GSE44861.null_adjusted_median:.2f}} in GSE44861 and
{{null.GSE104836.null_adjusted_median:.2f}} in GSE104836. In GSE104836, with
{{GSE104836.n_pairs}} normal samples, random sets fitted *CNR1* almost as well as the real
panels, so that cohort cannot distinguish them.

![Figure 3](../results/figures/fig_robustness.png)

**Figure 3.** Top: composition-adjusted *CNR1* change (log2, 95% CI) for every robustness
variant in each cohort and pooled; the baseline is highlighted and the shaded band is the
±{{robust.criteria.margin_log2}} log2 bound of criterion (a). GSE44076, GSE44861 and the pooled
column share one scale; GSE104836 has its own. Bottom: positive-control genes, raw and adjusted
change.

### Calibrating on normal tissue (post hoc)

The paired intercept extrapolates: tumour neural content was lower than in the matched normal
sample in {{calib.GSE44076.nervous_system.share_pairs_lower:.0%}} of pairs in GSE44076 and
{{calib.GSE44861.nervous_system.share_pairs_lower:.0%}} in GSE44861. Calibrated on the normal
samples alone, composition explained R² = {{calib.GSE44076.normal_r2:.2f}} of *CNR1* in GSE44076
and {{calib.GSE44861.normal_r2:.2f}} in GSE44861. Tumours showed no clear shortfall from the *CNR1*
predicted from their own composition: the mean tumour residual was {{calib.GSE44076.coef:.2f}} log2 in
GSE44076 (95% CI {{calib.GSE44076.ci_low:.2f}} to {{calib.GSE44076.ci_high:.2f}}),
{{calib.GSE44861.coef:.2f}} in GSE44861 ({{calib.GSE44861.ci_low:.2f}} to
{{calib.GSE44861.ci_high:.2f}}) and {{calib.pooled.coef:.2f}} pooled
({{calib.pooled.ci_low:.2f}} to {{calib.pooled.ci_high:.2f}}). This estimate also extrapolates:
{{calib.GSE44076.nervous_system.share_tumours_outside_normal_range:.0%}} of tumours in GSE44076
and {{calib.GSE44861.nervous_system.share_tumours_outside_normal_range:.0%}} in GSE44861 had a
nervous-system score outside the range of the normal samples. In GSE104836 composition explained
little of *CNR1* in the normal samples (R² = {{calib.GSE104836.normal_r2:.2f}}), so the
calibration is uninformative there ({{calib.GSE104836.coef:.2f}}, 95% CI
{{calib.GSE104836.ci_low:.2f}} to {{calib.GSE104836.ci_high:.2f}}).

### A smaller residual reduction against healthy mucosa

Against healthy mucosal biopsies, tumours remained lower after adjustment:
{{GSE44076.vs_mucosa_adjusted.coef:.2f}} log2 (95% CI {{GSE44076.vs_mucosa_adjusted.ci_low:.2f}}
to {{GSE44076.vs_mucosa_adjusted.ci_high:.2f}}), compared with a raw difference of
{{GSE44076.vs_mucosa_raw.coef:.2f}} log2. This comparison is unpaired and uses biopsies that
sample mainly mucosa, so it is a weaker design than the paired analysis.

### Subtype and stage in TCGA

Among {{tcga.n_subtyped}} subtyped TCGA tumours, genomically stable tumours had higher *CNR1*
than CIN tumours after adjustment for site, stage and composition
({{tcga.cnr1_composition.gs.coef:.2f}} log2, 95% CI {{tcga.cnr1_composition.gs.ci_low:.2f}} to
{{tcga.cnr1_composition.gs.ci_high:.2f}}); MSI tumours did not differ from CIN tumours
({{tcga.cnr1_composition.msi.coef:.2f}}, 95% CI {{tcga.cnr1_composition.msi.ci_low:.2f}} to
{{tcga.cnr1_composition.msi.ci_high:.2f}}). The stage coefficient fell from
{{tcga.cnr1_base.stage.coef:.2f}} to {{tcga.cnr1_composition.stage.coef:.2f}} (p =
{{tcga.cnr1_composition.stage.p:.2f}}) once composition was included (Figure 4).

![Figure 4](../results/figures/fig_cnr1_subtype.png)

**Figure 4.** *CNR1* expression by molecular subtype in TCGA colorectal tumours.

### *CNR2* tracks B cells

Tumour *CNR2* correlated with the B-cell score (ρ = {{tcga.cnr2_rho_bcell:.2f}}) more than with
the T-cell score (ρ = {{tcga.cnr2_rho_tcell:.2f}}); in a joint model the B-cell coefficient was
{{tcga.cnr2_bcell_coef:.2f}} and the T-cell term was not significant (p =
{{tcga.cnr2_tcell_p:.2f}}), and immune scores explained R² = {{tcga.cnr2_joint_r2:.2f}}. *CNR2*
did not predict overall survival ({{tcga.cnr2_cox.n}} patients, {{tcga.cnr2_cox.deaths}} deaths;
HR per SD {{tcga.cnr2_cox.hr_per_sd:.2f}}, 95% CI {{tcga.cnr2_cox.ci_low:.2f}} to
{{tcga.cnr2_cox.ci_high:.2f}}). None of the cannabinoid-system genes we examined was associated
with overall survival after correction for multiple testing (repository table
`tcga_stage_survival.csv`).

## Discussion

Across three paired cohorts, the lower *CNR1* signal in colorectal tumours was largely explained
by differences in tissue composition between tumour and adjacent-normal samples, provided that
neural content was measured. The adjustment
was specific: the composition scores fitted *CNR1* in normal tissue far better than random gene
sets, random sets left the drop in place, and established epithelial tumour-normal changes
survived the same adjustment. The robustness analyses show where the explanation comes from.
Every variant that kept the nervous-system panel gave an adjusted change near zero, while
removing that panel left a clear reduction. This fits the localisation of CB1 in the enteric
nervous system [6] and of *CNR1* in neural cells in single-cell data [7]: the tissue that
carries most of the *CNR1* signal is the tissue that tumour samples lack.

Pre-specified criteria (a) and (b) were {{robust.criterion_a.met}} and
{{robust.criterion_b.met}} respectively, and we report them as such. The failures
show that the composition explanation depends on measuring neural content; smooth-muscle and
epithelial scores alone do not account for the drop. We read this as evidence about which
tissue carries the signal rather than as evidence of tumour-intrinsic loss, but the criteria
were set before the analysis and the reader should weigh them as written.

Two features of the design limit what bulk data can show. First, *CNR1* is itself expressed in
enteric neurons, so a nervous-system score partly measures the cells that carry the *CNR1*
signal. Adjusting for it is the composition hypothesis made explicit, but it cannot separate a
loss of neural tissue from a loss of *CNR1* that happens to track neural content. The null gene
sets and positive controls show that the adjustment is specific and does not erase genuine
epithelial changes; they do not answer this point. Second, almost every tumour had less neural
content than its normal sample, and most had less than any normal sample, so both the paired
intercept and the normal-calibrated prediction extrapolate beyond the data. The two estimates
agree, but both rely on the same neural score, so their agreement is expected under the
composition hypothesis and is not independent evidence for it. Measuring *CNR1* within identified cell types,
by single-cell sequencing of tumour and full-thickness adjacent tissue or by in situ
hybridisation, would settle whether tumour epithelial cells lose *CNR1*.

These results bear on earlier interpretations. Promoter methylation [1] and lower CB1 in
tumours [2] have been taken as evidence that tumour cells silence *CNR1*. Our
analysis does not exclude such silencing in a subset of tumours, but it shows that a
tumour-normal difference in bulk expression is not, on its own, evidence for it. A residual
reduction against healthy mucosa remained, which could reflect a modest tumour-intrinsic change,
differences between biopsy and resection samples, or composition that our scores do not capture.
The higher *CNR1* in genomically stable tumours, independent of composition, is a lead worth
following, given that the relation between CB1 and outcome has been reported to differ between
molecular subgroups of colorectal cancer [4]. *CNR2* in bulk tumour tissue largely reflected B-cell
content, which suggests that associations of *CNR2* with outcome [8] should be adjusted for
immune infiltration.

### Limitations

The analysis uses bulk expression data, and the composition scores are proxies measured with
error. Random measurement error in the scores biases the adjustment towards under-correction
[21], so the adjusted estimates would tend to understate the share of the drop that composition
explains; but if a marker gene itself changes in tumour cells, the bias could go in either
direction. One of the single-cell reference variants used a neuronal panel chosen by us rather
than derived from single-cell data, and the normal-calibrated analysis was added after review
rather than pre-specified. *CNR1* is expressed near the detection limit on some array
platforms. The RNA-seq
cohort is small, and the healthy-mucosa comparison is unpaired. We measured RNA, not protein,
and did not perform experimental validation. The decisive experiment would localise *CNR1* RNA
by in situ hybridisation in tumour and adjacent-normal sections.

## Conclusions

When neural content is measured, the apparent loss of *CNR1* in colorectal tumours is largely
explained by tissue composition, mainly the loss of enteric neural tissue from tumour samples.
Pre-specified robustness criteria were only partly met, and bulk data cannot exclude a smaller
loss of *CNR1* in tumour cells. Analyses of cannabinoid receptor genes in bulk tumour tissue
should account for tissue composition and immune infiltration, and cell-resolved studies are
needed to settle whether tumour cells lose *CNR1*.

## Data and code availability

All data are public: GEO series GSE44076, GSE44861 and GSE104836, and the TCGA colorectal
PanCancer Atlas study on cBioPortal (`coadread_tcga_pan_can_atlas_2018`). The code that
downloads the data, fits every model, draws the figures and renders this manuscript is at
https://github.com/DevilEars/cnr1-crc-composition.

## Contributions and use of AI

This work was carried out by a human author working with AI systems. Contributions by role:

- **De Villiers Neethling:** conceptualisation, choice of research question and venue, agreement
  of the pre-specified robustness criteria, review and approval of every change to the analysis
  code and manuscript, and responsibility for the content.
- **Claude (Anthropic; Claude Opus 5.5, used through the Claude Science plugin and Claude Code):**
  methodology, software, formal analysis, figures, literature review and the first draft of the
  text.
- **Grok (xAI):** independent review of the analysis and its interpretation, using a written
  referee protocol held in the author's repository of AI skills.

Every number in this manuscript is generated by the analysis code, and the full history of the
analysis is in the public repository.

## Competing interests and funding

The author declares no competing interests. This work received no funding.

## References

1. Wang D, et al. Loss of cannabinoid receptor 1 accelerates intestinal tumor growth. *Cancer
   Res.* 2008. https://doi.org/10.1158/0008-5472.CAN-08-0896
2. Tutino V, et al. Down-regulation of cannabinoid type 1 (CB1) receptor and its downstream
   signaling pathways in metastatic colorectal cancer. *Cancers.* 2019.
   https://doi.org/10.3390/cancers11050708
3. Hasenoehrl C, et al. G protein-coupled receptor GPR55 promotes colorectal cancer and has
   opposing effects to cannabinoid receptor 1. *Int J Cancer.* 2018.
   https://doi.org/10.1002/ijc.31030
4. Gustafsson SB, et al. High tumour cannabinoid CB1 receptor immunoreactivity negatively
   impacts disease-specific survival in stage II microsatellite stable colorectal cancer.
   *PLoS ONE.* 2011. https://doi.org/10.1371/journal.pone.0023003
5. Jung CK, et al. Expression of the cannabinoid type I receptor and prognosis following surgery
   in colorectal cancer. *Oncol Lett.* 2013. https://doi.org/10.3892/ol.2012.1081
6. Wright K, et al. Differential expression of cannabinoid receptors in the human colon:
   cannabinoids promote epithelial wound healing. *Gastroenterology.* 2005.
   https://doi.org/10.1053/j.gastro.2005.05.026
7. Human Protein Atlas, *CNR1* single cell type data, release 25, accessed 12 December 2026.
   https://www.proteinatlas.org/ENSG00000118432-CNR1/single+cell. Method: Karlsson M, et al. A
   single-cell type transcriptomics map of human tissues. *Sci Adv.* 2021.
   https://doi.org/10.1126/sciadv.abh2169
8. Martínez-Martínez E, et al. Cannabinoids receptor type 2, CB2, expression correlates with
   human colon cancer progression and predicts patient survival. *Oncoscience.* 2015.
   https://doi.org/10.18632/oncoscience.119
9. Sanz-Pamplona R, et al. Aberrant gene expression in mucosa adjacent to tumor reveals a
   molecular crosstalk in colon cancer. *Mol Cancer.* 2014.
   https://doi.org/10.1186/1476-4598-13-46
10. Solé X, et al. Discovery and validation of new potential biomarkers for early detection of
    colon cancer. *PLoS ONE.* 2014. https://doi.org/10.1371/journal.pone.0106748
11. Ryan BM, et al. Germline variation in NCF4, an innate immunity gene, is associated with an
    increased risk of colorectal cancer. *Int J Cancer.* 2014. https://doi.org/10.1002/ijc.28457
12. Li M, et al. Differentially expressed lncRNAs and mRNAs identified by NGS analysis in
    colorectal cancer patients. *Cancer Med.* 2018. https://doi.org/10.1002/cam4.1696
13. Liu Y, et al. Comparative molecular analysis of gastrointestinal adenocarcinomas. *Cancer
    Cell.* 2018. https://doi.org/10.1016/j.ccell.2018.03.010
14. Hoadley KA, et al. Cell-of-origin patterns dominate the molecular classification of 10,000
    tumors from 33 types of cancer. *Cell.* 2018. https://doi.org/10.1016/j.cell.2018.03.022
15. Cerami E, et al. The cBio cancer genomics portal: an open platform for exploring
    multidimensional cancer genomics data. *Cancer Discov.* 2012.
    https://doi.org/10.1158/2159-8290.CD-12-0095
16. Gao J, et al. Integrative analysis of complex cancer genomics and clinical profiles using the
    cBioPortal. *Sci Signal.* 2013. https://doi.org/10.1126/scisignal.2004088
17. Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis. *Stat Med.* 2002.
    https://doi.org/10.1002/sim.1186
18. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and
    modeling of aggregated data. *Nucleic Acids Res.* 2025. https://doi.org/10.1093/nar/gkae1142
19. Davidson-Pilon C. lifelines: survival analysis in Python. *J Open Source Softw.* 2019.
    https://doi.org/10.21105/joss.01317
20. Seabold S, Perktold J. Statsmodels: econometric and statistical modeling with Python.
    *Proceedings of the Python in Science Conference.* 2010.
    https://doi.org/10.25080/Majora-92bf1922-011
21. Hutcheon JA, Chiolero A, Hanley JA. Random measurement error and regression dilution bias.
    *BMJ.* 2010. https://doi.org/10.1136/bmj.c2289
