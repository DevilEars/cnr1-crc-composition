# Tissue composition explains most of the bulk loss of *CNR1* in colorectal cancer; tumour epithelium also loses it in the largest single-cell dataset

De Villiers Neethling ([ORCID 0009-0008-3955-6395](https://orcid.org/0009-0008-3955-6395)), independent researcher, South Africa

Version 2. The changes from version 1 are listed at the end of the paper.

<!-- Values in double braces are filled from results/numbers.json and
results/numbers_single_cell.json by scripts/05_render_paper.py. Edit this template, never
paper/manuscript.md, and never type a result by hand. -->

## Abstract

**Background.** The cannabinoid receptor gene *CNR1* is reported to be lost in colorectal
cancer, and its silencing has been proposed as a tumour-suppressive mechanism. These reports
compare tumours with adjacent normal tissue, which contains enteric nerves and smooth muscle
that tumours largely lack.

**Methods.** We re-analysed three paired bulk cohorts of tumour and adjacent-normal tissue
({{pooled.n_pairs}} pairs) and {{tcga.n_subtyped}} subtyped TCGA tumours, regressing the paired
change in *CNR1* on the paired change in nervous-system, smooth-muscle and epithelial scores. We
then tested five criteria, fixed before any tumour-normal comparison, in two single-cell
datasets ({{sc_GSE132465_n_patients}} and {{sc_GSE144735_n_patients}} patients) and replicated
them in a third ({{sc_GSE178341_n_patients}} patients). Several analyses were added after review
and are labelled post hoc: a normal-calibrated prediction, random-effects pooling, checks of the
linear model with a spline sensitivity analysis, and a decomposition of the single-cell
pseudo-bulk change.

**Results.** In bulk tissue, *CNR1* was lower in tumours in all three cohorts (pooled raw change
{{pooled.paired_raw.coef:.2f}} log2), with highly heterogeneous raw changes (I² =
{{pooled.paired_raw.i2:.2f}}). After composition adjustment the pooled change was
{{pooled.paired_adjusted.coef:.2f}} log2 (95% CI {{pooled.paired_adjusted.ci_low:.2f}} to
{{pooled.paired_adjusted.ci_high:.2f}}). Two of three pre-specified robustness criteria were not
met, and the linear model failed a test of linearity in every cohort; a spline model that drops
that assumption still met a decision rule fixed before it was fitted, with wider intervals
({{spline.GSE44076.coef:.2f}} and {{spline.GSE44861.coef:.2f}} log2 in the two large cohorts). In
the single-cell data, normal colonic epithelium expressed *CNR1* at a low level, and in the
largest dataset *CNR1* was detected less often in tumour than in normal epithelium in
{{sc_GSE178341_s2_n_lower}} of {{sc_GSE178341_s2_n_patients}} patients (p =
{{sc_GSE178341_s2_p:.1e}}; the test was chosen after the comparison became testable). Tumours
held fewer *CNR1*-carrying stromal cells in the primary datasets (p =
{{sc_primary_s4_p:.3f}}) but not significantly in the replication (p =
{{sc_replication_s4_p:.2f}}). Within the dissociated mucosal cells, composition explained almost
none of the pseudo-bulk drop; in the largest dataset the drop came from tumour epithelium.
*CNR2* sat mainly in B cells.

**Conclusions.** In bulk tissue, most of the apparent loss of *CNR1* is explained by tissue
composition, and the adjusted estimate survives a check without the linearity assumption, but
with less precision than version 1 reported. In the largest single-cell dataset, tumour
epithelium loses the low-level *CNR1* that normal colonocytes express (the test was chosen after
the comparison became testable). We infer, but have not shown
directly, that the composition effect in bulk tissue comes from neural and muscle tissue that
dissociated single-cell samples barely capture. Studies of *CNR1* in bulk tumour tissue should
adjust for tissue composition, and claims of loss in tumour cells need cell-resolved data.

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
neurons and pericytes and is not enriched in colonic epithelial cells [7]. A tumour sample
consists mainly of malignant epithelium and its stroma, while an adjacent-normal sample can
include submucosal and muscular layers with their enteric plexuses. A lower *CNR1* signal in
tumours could therefore reflect a difference in which tissues were sampled rather than a change
within any cell.

We asked how much of the tumour-normal difference in *CNR1* remains after adjusting for tissue
composition, whether the answer replicates across cohorts and platforms, and whether it holds up
against alternative marker panels, scoring methods, random gene sets, positive controls and a
model without the linearity assumption. Version 1 of this paper stopped there and noted that
bulk data cannot exclude a smaller loss of *CNR1* in tumour cells. In this version we test that
directly in single-cell data from tumours and matched normal mucosa [22, 23]. We also examined
*CNR1* across molecular subtypes and stages in TCGA, and *CNR2*, which encodes the CB2 receptor
and has been linked to prognosis in colorectal cancer [8].

## Methods

### Bulk data

Paired tumour and adjacent-normal samples came from three Gene Expression Omnibus series:
GSE44076 ({{GSE44076.n_pairs}} pairs on Affymetrix HG-U219 arrays, with healthy mucosal biopsies
from donors without cancer) [9, 10], GSE44861 ({{GSE44861.n_pairs}} pairs on Affymetrix HT_HG-U133A
arrays) [11] and GSE104836 ({{GSE104836.n_pairs}} pairs, RNA-seq, values as log2(TPM + 1)) [12].
Array data were used as processed by the submitters; where a gene had several probe sets, we
kept the one with the highest mean signal. TCGA colorectal tumours (PanCancer Atlas) with RNA-seq
expression, clinical stage, overall survival and molecular subtype (CIN, MSI, GS, POLE) [13, 14]
were obtained from cBioPortal [15, 16]. Every download is recorded with its address, date and
checksum in the repository's data manifest.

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

Post hoc, after review, we added random-effects pooling as a sensitivity analysis: the
DerSimonian-Laird estimate of the between-cohort variance [24], with the
Hartung-Knapp-Sidik-Jonkman (HKSJ) interval, which uses a t distribution and is better suited to
few studies [25]. We also pooled with each cohort left out in turn. The fixed-effect results
remain the pre-specified ones.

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

### Checks of the linear model (post hoc)

After review we checked each cohort's adjusted model for non-linearity with Ramsey's RESET test
(squared and cubed fitted values) [26], for unequal variance with the Breusch-Pagan [27] and
White [28] tests, and refitted it with heteroscedasticity-robust (HC3) standard errors [29].
Because RESET rejected linearity in every cohort, we refitted the adjusted model with each score
entered as a centred natural cubic regression spline ({{spline.df}} degrees of freedom), in
cohorts with at least {{spline.min_pairs}} pairs. A spline is not zero at zero, so the estimate
is the model's prediction at zero change in every score, with its standard error. Before any
spline was fitted to real data we wrote down a decision rule: the adjusted conclusion survives
only if, in every fitted cohort, the spline estimate's 95% CI includes 0 and the estimate lies
within ±{{spline.margin_log2}} log2 of zero. After that, and still before any real fit, a
known-answer test showed that 3 degrees of freedom biased the value at zero, and we changed the
setting to {{spline.df}}. Both steps are recorded in the configuration file; the order of events
is documented in the repository history but cannot be verified independently.

### Normal-calibrated prediction (post hoc)

After an independent review of version 1's draft, and so not part of the pre-specified
analyses, we added a second estimate. Because every tumour in a pair has less neural content
than its normal sample, the paired intercept is an extrapolation to pairs with no change in
composition. As an alternative, we fitted *CNR1* on the composition scores in the paired normal
samples only, where no tumour-intrinsic change can exist, predicted each paired tumour from its
own scores, and took the mean tumour residual as the change not explained by composition. Its
95% CI is a percentile bootstrap over pairs ({{calib.n_boot}} resamples) that refits the
calibration each time. Cohorts were pooled as above, using the bootstrap standard errors. For
each score we report the share of tumours whose value lies outside the range seen in the normal
samples, which shows how far the prediction extrapolates.

### Single-cell data and criteria

The primary single-cell datasets were GSE132465 (Korean cohort) and GSE144735 (Belgian cohort)
[22], with the submitters' cell-type and subtype labels, analysed as raw UMI counts. Tumour and
normal mucosa came from the same patients; border samples in GSE144735 were left out. The
replication dataset was GSE178341 [23], with the submitters' cluster labels mapped onto the same
definitions before any expression was read: epithelial cells, *CNR1*-carrying stromal subtypes
(smooth muscle cells, pericytes and enteric glia) and B cells (with plasma cells in GSE178341).

Five criteria were fixed in the configuration file on the date recorded there, before any
tumour-normal comparison. S1: in normal epithelium, *CNR1* is below the
{{sc_crit_s1_max_percentile}}th percentile of genes with a similar level in bulk normal colon
(within ±{{sc_bulk_match_log2}} log2 in GSE104836 normal samples). S2: if at least
{{sc_crit_s2_min_positive_cells}} *CNR1*-positive epithelial cells are found in both tumour and
normal tissue, their detection is compared. S3: in normal tissue, the *CNR1*-carrying stromal
subtypes detect *CNR1* at least {{sc_crit_s3_min_ratio}} times as often as epithelial cells. S4
(the main test): across patients with both tissues, tumours hold a smaller share of
*CNR1*-carrying cells (one-sided paired Wilcoxon test, α = {{sc_crit_s4_alpha}}), and the share is
lower in tumour in more than half of the patients of each dataset. S5: B cells carry at least
{{sc_crit_s5_min_b_share:.0%}} of all *CNR2* counts. In GSE178341, S4 used only samples processed
without cell sorting, because sorting changes cell proportions.

Two qualifications apply. The thresholds of S1, S3 and S5 were partly informed by a look at
pooled detection by cell type before the criteria were locked; S2 and S4 were not. S2 fixed when
the epithelial comparison would be made but not which test; the test (one-sided paired Wilcoxon
on per-patient detection, as in S4) was chosen after S2 became testable in GSE178341.

### Decomposition of the single-cell change (post hoc)

To weigh composition against changes within cells, we built a pseudo-bulk *CNR1* level per tissue
from three cell groups (epithelial, *CNR1*-carrying stromal, other): the mean of each patient's
group shares, times the pooled *CNR1* and total counts per cell of each group. Three
counterfactuals each change one thing from normal tissue to its tumour value: the group shares
(composition), the epithelial per-cell levels, and the per-cell levels of the other groups. The
log2 change of each counterfactual over normal measures that part; what the three leave of the
full change is a remainder of non-additivity, not a biological interaction. Intervals are 95%
percentile intervals from {{sc_decomp_n_boot}} resamples of patients. The decomposition was
added after the criteria results. The composition and epithelial counterfactuals are the
primary two. A third counterfactual was examined after the first two left the majority of the
change in GSE132465 unexplained; it is reported as a sensitivity analysis.

### TCGA analyses (exploratory)

*CNR1* was modelled on molecular subtype (CIN as reference), tumour site and stage, with and
without the composition scores. *CNR2* was related to immune cell scores by Spearman correlation
and a joint linear model. Overall survival was modelled with Cox proportional hazards
regression, with hazard ratios per standard deviation of expression, adjusted for age and stage
[19]. These analyses were not pre-specified and are exploratory.

### Software and reproducibility

All analyses ran in Python 3.12 with pandas, statsmodels [20] and lifelines [19], with package
versions locked. One command (`make all`) downloads the data, fits every model, draws the
figures and renders this manuscript; every number in the text is written by the analysis code to
a results file and inserted automatically. New model code is tested on simulated data with known
answers.

## Results

### *CNR1* loss against adjacent normal tissue is mostly a composition effect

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
standard error), the adjusted change was {{pooled.paired_adjusted.coef:.2f}} log2 (95% CI
{{pooled.paired_adjusted.ci_low:.2f}} to {{pooled.paired_adjusted.ci_high:.2f}}; Q =
{{pooled.paired_adjusted.q:.2f}}, {{pooled.paired_adjusted.q_df}} df, p =
{{pooled.paired_adjusted.q_p:.2f}}; I² = {{pooled.paired_adjusted.i2:.2f}}). This residual
heterogeneity comes mainly from GSE104836 ({{GSE104836.n_pairs}} pairs), which contributes
{{GSE104836.paired_adjusted.q_contrib:.2f}} of Q; its adjusted estimate is the least precise of
the three (SE {{GSE104836.paired_adjusted.se:.2f}} log2) (Figure 2).

In the post hoc random-effects analysis, the adjusted change stayed centred on zero
({{pooled_re.paired_adjusted.coef:.2f}} log2; HKSJ 95% CI
{{pooled_re.paired_adjusted.hksj_ci_low:.2f}} to {{pooled_re.paired_adjusted.hksj_ci_high:.2f}}),
so with three cohorts an adjusted change of about this size in either direction cannot be ruled
out. For the raw change the random-effects interval is wide and includes zero (HKSJ 95% CI
{{pooled_re.paired_raw.hksj_ci_low:.2f}} to {{pooled_re.paired_raw.hksj_ci_high:.2f}}; τ² =
{{pooled_re.paired_raw.tau2:.2f}}), because the three cohorts differ so much in the size of the
drop, while the fixed-effect estimate remains strongly negative and the drop is present in every
cohort. Leaving GSE104836 out, the pooled adjusted change was
{{loo.paired_adjusted.GSE104836.fe_coef:.2f}} log2 (95% CI
{{loo.paired_adjusted.GSE104836.fe_ci_low:.2f}} to
{{loo.paired_adjusted.GSE104836.fe_ci_high:.2f}}), so the smallest cohort does not drive the
result. The pooled raw change depended on which cohorts were pooled, from
{{loo.paired_raw.GSE44076.fe_coef:.2f}} without GSE44076 to
{{loo.paired_raw.GSE44861.fe_coef:.2f}} without GSE44861. Random-effects intervals from two
cohorts are too wide to be informative (a t distribution with one degree of freedom) and are
given only in the repository table `cnr1_leave_one_out.csv`.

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
single-cell reference set, which replaces every baseline panel, the nervous-system panel
included, gave {{robust.GSE44076.scref.coef:.2f}} in GSE44076 (95% CI
{{robust.GSE44076.scref.ci_low:.2f}} to {{robust.GSE44076.scref.ci_high:.2f}}), outside the bound
although its CI included 0. Splitting the nervous-system panel into neuron and glia panels gave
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

### Checks of the linear model (post hoc)

The linear adjusted model failed Ramsey's RESET test in every cohort (p =
{{check.GSE44076.reset_p:.3f}} in GSE44076, {{check.GSE44861.reset_p:.3f}} in GSE44861 and
{{check.GSE104836.reset_p:.3f}} in GSE104836): *CNR1* does not change linearly with the
composition scores. The residual variance also changed with the scores in GSE44076
(Breusch-Pagan p = {{check.GSE44076.bp_p:.3f}}) and GSE44861 (p = {{check.GSE44861.bp_p:.1e}}).
Unequal variance did not change the conclusion: with robust (HC3) standard errors the adjusted
change was {{check.GSE44076.hc3_coef:.2f}} log2 in GSE44076 (95% CI
{{check.GSE44076.hc3_ci_low:.2f}} to {{check.GSE44076.hc3_ci_high:.2f}}) and
{{check.GSE44861.hc3_coef:.2f}} in GSE44861 ({{check.GSE44861.hc3_ci_low:.2f}} to
{{check.GSE44861.hc3_ci_high:.2f}}).

Without the linearity assumption, the spline model gave an adjusted change of
{{spline.GSE44076.coef:.2f}} log2 in GSE44076 (95% CI {{spline.GSE44076.ci_low:.2f}} to
{{spline.GSE44076.ci_high:.2f}}; {{spline.GSE44076.n_params}} parameters) and
{{spline.GSE44861.coef:.2f}} in GSE44861 ({{spline.GSE44861.ci_low:.2f}} to
{{spline.GSE44861.ci_high:.2f}}). GSE104836 had too few pairs to fit. The decision rule written
before the fit was therefore {{spline.rule_met}}: the adjusted change remains compatible with
zero. Both spline estimates lie slightly below zero and their intervals are wider than those of
the linear model, so a residual drop of a few tenths of a log2 unit in tumours cannot be
excluded by the bulk data.

### Calibrating on normal tissue (post hoc)

The paired intercept extrapolates: tumour neural content was lower than in the matched normal
sample in {{calib.GSE44076.nervous_system.share_pairs_lower:.0%}} of pairs in GSE44076 and
{{calib.GSE44861.nervous_system.share_pairs_lower:.0%}} in GSE44861. Calibrated on the normal
samples alone, composition explained R² = {{calib.GSE44076.normal_r2:.2f}} of *CNR1* in GSE44076
and {{calib.GSE44861.normal_r2:.2f}} in GSE44861. Tumours showed no clear shortfall from the *CNR1*
predicted from their own composition: the mean tumour residual was {{calib.GSE44076.coef:.2f}}
log2 in GSE44076 (95% CI {{calib.GSE44076.ci_low:.2f}} to {{calib.GSE44076.ci_high:.2f}}),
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
sample mainly mucosa, so it is a weaker design than the paired analysis. Version 1 left the
reason open; the single-cell results below offer one.

### Normal colonic epithelium expresses *CNR1* at a low level

The single-cell datasets held {{sc_GSE132465_n_cells:,}} cells from {{sc_GSE132465_n_patients}}
patients (GSE132465), {{sc_GSE144735_n_cells:,}} from {{sc_GSE144735_n_patients}} (GSE144735) and
{{sc_GSE178341_n_cells:,}} from {{sc_GSE178341_n_patients}} (GSE178341). Criterion S1 was
{{sc_primary_S1_met}} in the primary datasets and {{sc_replication_S1_met}} in the replication.
In normal epithelium, *CNR1* ranked at the {{sc_GSE132465_s1_percentile:.0f}}th and
{{sc_GSE144735_s1_percentile:.0f}}th percentiles of genes with a similar bulk level
({{sc_GSE132465_s1_n_matched}} and {{sc_GSE144735_s1_n_matched}} genes) and at the
{{sc_GSE178341_s1_percentile:.0f}}th in GSE178341, above the threshold. Criterion S3 was
{{sc_primary_S3_met}} in the primary datasets and {{sc_replication_S3_met}} in the replication: in
normal tissue, the *CNR1*-carrying stromal
subtypes detected *CNR1* {{sc_GSE132465_s3_ratio:.1f}} and {{sc_GSE144735_s3_ratio:.1f}} times as
often as epithelial cells in the primary datasets, below the threshold of
{{sc_crit_s3_min_ratio}}, and in GSE178341 less often
({{sc_GSE178341_s3_carry_frac:.2%}} against {{sc_GSE178341_s3_epi_frac:.2%}} of cells). Normal
colonocytes therefore do express *CNR1*, at a low level per cell. Version 1's framing, and our own
expectation before these data, that normal epithelium has essentially no *CNR1* to lose, was
wrong.

### Tumour epithelium loses *CNR1*

In the primary datasets, S2 was {{sc_primary_S2_met}}: tumour and normal epithelium held
{{sc_GSE132465_s2_pos_tumour}} and {{sc_GSE132465_s2_pos_normal}} *CNR1*-positive cells in
GSE132465 and {{sc_GSE144735_s2_pos_tumour}} and {{sc_GSE144735_s2_pos_normal}} in GSE144735. In
GSE178341 S2 was {{sc_replication_S2_met}} ({{sc_GSE178341_s2_pos_tumour}} and
{{sc_GSE178341_s2_pos_normal}} positive cells). There, *CNR1* was detected less often in tumour
than in normal epithelium in {{sc_GSE178341_s2_n_lower}} of {{sc_GSE178341_s2_n_patients}}
patients (median {{sc_GSE178341_s2_median_tumour:.2%}} against
{{sc_GSE178341_s2_median_normal:.2%}} of epithelial cells; one-sided paired Wilcoxon p =
{{sc_GSE178341_s2_p:.1e}}). The choice of this test was made after S2 became testable; given
{{sc_GSE178341_s2_n_lower}} of {{sc_GSE178341_s2_n_patients}} patients in one direction, another
reasonable paired test is unlikely to change the conclusion.

### Tumours hold fewer *CNR1*-carrying stromal cells, but this did not replicate significantly

In the primary datasets, S4 was {{sc_primary_S4_met}}: the share of *CNR1*-carrying stromal cells
was lower in tumour in {{sc_primary_s4_n_lower}} of {{sc_primary_s4_n_patients}} patients
({{sc_GSE132465_s4_n_lower}} of {{sc_GSE132465_s4_n_patients}} and
{{sc_GSE144735_s4_n_lower}} of {{sc_GSE144735_s4_n_patients}}; median
{{sc_primary_s4_median_tumour:.2%}} against {{sc_primary_s4_median_normal:.2%}}; p =
{{sc_primary_s4_p:.3f}}). In GSE178341 it was {{sc_replication_S4_met}}: lower in
{{sc_replication_s4_n_lower}} of {{sc_replication_s4_n_patients}} patients processed without
sorting (median {{sc_replication_s4_median_tumour:.2%}} against
{{sc_replication_s4_median_normal:.2%}}; p = {{sc_replication_s4_p:.2f}}).

### *CNR2* sits in B cells

S5 was {{sc_primary_S5_met}} in the primary datasets and {{sc_replication_S5_met}} in the
replication: B cells carried {{sc_GSE132465_s5_b_share:.0%}} and
{{sc_GSE144735_s5_b_share:.0%}} of *CNR2* counts, and B and plasma cells
{{sc_GSE178341_s5_b_share:.0%}} in GSE178341, in line with *CNR2* tracking the B-cell score in
bulk TCGA tumours (below).

### Composition explains little of the change within the mucosa (post hoc)

The single-cell samples are dissociated mucosa, and the decomposition describes the cells they
captured (Table 1). In GSE178341 the pseudo-bulk *CNR1* level changed by
{{sc_GSE178341_decomp_full_log2:.2f}} log2, and tumour epithelial levels alone accounted for
{{sc_GSE178341_decomp_epithelial_log2:.2f}}; composition accounted for
{{sc_GSE178341_decomp_composition_log2:.2f}}. In GSE132465 the change of
{{sc_GSE132465_decomp_full_log2:.2f}} came mostly from lower *CNR1* per cell in non-epithelial
cells ({{sc_GSE132465_decomp_nonepithelial_log2:.2f}}) and the remainder
({{sc_GSE132465_decomp_interaction_log2:.2f}}), with a smaller epithelial part
({{sc_GSE132465_decomp_epithelial_log2:.2f}}). GSE144735 showed no measurable change
({{sc_GSE144735_decomp_full_log2:.2f}}, {{sc_GSE144735_decomp_n_patients}} patients). The parts
are an accounting of the change, not independent biological mechanisms.

**Table 1.** Post hoc decomposition of the change in pseudo-bulk *CNR1* (tumour over normal,
log2, 95% interval from resampling patients). Epithelial and non-epithelial: per-cell levels of those cell groups.
Composition and epithelial are the primary counterfactuals; non-epithelial is a sensitivity analysis.

| Dataset | Patients | Full change | Composition | Epithelial | Non-epithelial | Remainder |
|---|---|---|---|---|---|---|
| GSE132465 | {{sc_GSE132465_decomp_n_patients}} | {{sc_GSE132465_decomp_full_log2:.2f}} ({{sc_GSE132465_decomp_full_log2_lo:.2f}} to {{sc_GSE132465_decomp_full_log2_hi:.2f}}) | {{sc_GSE132465_decomp_composition_log2:.2f}} ({{sc_GSE132465_decomp_composition_log2_lo:.2f}} to {{sc_GSE132465_decomp_composition_log2_hi:.2f}}) | {{sc_GSE132465_decomp_epithelial_log2:.2f}} ({{sc_GSE132465_decomp_epithelial_log2_lo:.2f}} to {{sc_GSE132465_decomp_epithelial_log2_hi:.2f}}) | {{sc_GSE132465_decomp_nonepithelial_log2:.2f}} ({{sc_GSE132465_decomp_nonepithelial_log2_lo:.2f}} to {{sc_GSE132465_decomp_nonepithelial_log2_hi:.2f}}) | {{sc_GSE132465_decomp_interaction_log2:.2f}} ({{sc_GSE132465_decomp_interaction_log2_lo:.2f}} to {{sc_GSE132465_decomp_interaction_log2_hi:.2f}}) |
| GSE144735 | {{sc_GSE144735_decomp_n_patients}} | {{sc_GSE144735_decomp_full_log2:.2f}} ({{sc_GSE144735_decomp_full_log2_lo:.2f}} to {{sc_GSE144735_decomp_full_log2_hi:.2f}}) | {{sc_GSE144735_decomp_composition_log2:.2f}} ({{sc_GSE144735_decomp_composition_log2_lo:.2f}} to {{sc_GSE144735_decomp_composition_log2_hi:.2f}}) | {{sc_GSE144735_decomp_epithelial_log2:.2f}} ({{sc_GSE144735_decomp_epithelial_log2_lo:.2f}} to {{sc_GSE144735_decomp_epithelial_log2_hi:.2f}}) | {{sc_GSE144735_decomp_nonepithelial_log2:.2f}} ({{sc_GSE144735_decomp_nonepithelial_log2_lo:.2f}} to {{sc_GSE144735_decomp_nonepithelial_log2_hi:.2f}}) | {{sc_GSE144735_decomp_interaction_log2:.2f}} ({{sc_GSE144735_decomp_interaction_log2_lo:.2f}} to {{sc_GSE144735_decomp_interaction_log2_hi:.2f}}) |
| GSE178341 | {{sc_GSE178341_decomp_n_patients}} | {{sc_GSE178341_decomp_full_log2:.2f}} ({{sc_GSE178341_decomp_full_log2_lo:.2f}} to {{sc_GSE178341_decomp_full_log2_hi:.2f}}) | {{sc_GSE178341_decomp_composition_log2:.2f}} ({{sc_GSE178341_decomp_composition_log2_lo:.2f}} to {{sc_GSE178341_decomp_composition_log2_hi:.2f}}) | {{sc_GSE178341_decomp_epithelial_log2:.2f}} ({{sc_GSE178341_decomp_epithelial_log2_lo:.2f}} to {{sc_GSE178341_decomp_epithelial_log2_hi:.2f}}) | {{sc_GSE178341_decomp_nonepithelial_log2:.2f}} ({{sc_GSE178341_decomp_nonepithelial_log2_lo:.2f}} to {{sc_GSE178341_decomp_nonepithelial_log2_hi:.2f}}) | {{sc_GSE178341_decomp_interaction_log2:.2f}} ({{sc_GSE178341_decomp_interaction_log2_lo:.2f}} to {{sc_GSE178341_decomp_interaction_log2_hi:.2f}}) |

### Subtype and stage in TCGA (exploratory)

Among {{tcga.n_subtyped}} subtyped TCGA tumours, genomically stable tumours had higher *CNR1*
than CIN tumours after adjustment for site, stage and composition
({{tcga.cnr1_composition.gs.coef:.2f}} log2, 95% CI {{tcga.cnr1_composition.gs.ci_low:.2f}} to
{{tcga.cnr1_composition.gs.ci_high:.2f}}); MSI tumours did not differ from CIN tumours
({{tcga.cnr1_composition.msi.coef:.2f}}, 95% CI {{tcga.cnr1_composition.msi.ci_low:.2f}} to
{{tcga.cnr1_composition.msi.ci_high:.2f}}). The stage coefficient fell from
{{tcga.cnr1_base.stage.coef:.2f}} to {{tcga.cnr1_composition.stage.coef:.2f}} (p =
{{tcga.cnr1_composition.stage.p:.2f}}) once composition was included (Figure 4). We did not test
formally whether this attenuation exceeds what chance would give, so it is a lead, not a finding.

![Figure 4](../results/figures/fig_cnr1_subtype.png)

**Figure 4.** *CNR1* expression by molecular subtype in TCGA colorectal tumours.

### *CNR2* tracks B cells in TCGA (exploratory)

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

Two findings stand side by side. In bulk tissue, most of the lower *CNR1* signal in colorectal
tumours is explained by differences in tissue composition between tumour and adjacent-normal
samples, provided that neural content is measured. In single-cell data, tumour epithelium loses
the low-level *CNR1* that normal colonocytes express, clearly in the largest dataset.

The bulk explanation is specific: the composition scores fitted *CNR1* in normal tissue far
better than random gene sets, random sets left the drop in place, and established epithelial
tumour-normal changes survived the same adjustment. Every variant that kept the nervous-system
panel gave an adjusted change near zero, while removing it left a clear reduction, which fits
the localisation of CB1 in the enteric nervous system [6] and of *CNR1* in neural cells [7].
Pre-specified criteria (a) and (b) were {{robust.criterion_a.met}} and
{{robust.criterion_b.met}}, and we report them as such: the explanation depends on measuring
neural content. The linear model behind the adjusted estimate also failed a test of linearity in
every cohort. A spline model that drops this assumption met a decision rule written before it
was fitted, but with wider intervals and estimates slightly below zero. So composition explains
most of the bulk drop, and the bulk data are compatible with a residual drop of a few tenths of a
log2 unit.

The single-cell results fill that gap from the other side. Version 1 assumed, from bulk and
atlas data, that colonic epithelium has little *CNR1*; it does have some, and tumours lose it. In
the largest dataset this epithelial loss accounted for essentially all of the change in
pseudo-bulk *CNR1* within the captured cells, while composition accounted for almost none. In
one of the two smaller datasets the change came mostly from non-epithelial cells, so the
cell-level picture is not uniform. The finding that tumours hold fewer *CNR1*-carrying stromal
cells was significant in the primary datasets but not in the replication. Losing *CNR1* in
tumour epithelium fits the reports of promoter methylation in tumours [1], which version 1 could
not support from bulk data.

How do the two fit? The composition effect in bulk tissue rests on the nervous-system and
smooth-muscle scores, that is, on enteric plexuses and muscle layers that are part of a resected
adjacent-normal sample. Dissociated single-cell samples of mucosa capture these layers poorly,
which would explain why composition contributes so little in the single-cell decomposition. We
therefore infer that the bulk composition effect comes from deeper tissue layers, and that the
epithelial loss is a smaller contribution in bulk tissue, where epithelium carries little of the
total *CNR1* signal. This is an inference from the difference between bulk and single-cell
results, not a direct observation, and other explanations, such as cell types that the
single-cell labels do not separate, remain possible. It is consistent with the residual
reduction against healthy mucosal biopsies, which sample mainly the layer in which tumour
epithelium loses *CNR1*.

*CNR1* is itself expressed in enteric neurons, so a nervous-system score partly measures the
cells that carry the *CNR1* signal. Adjusting for it is the composition hypothesis made
explicit, but it cannot on its own separate a loss of neural tissue from a loss of *CNR1* that
tracks neural content. Almost every tumour also had less neural content than its normal sample,
so both the paired intercept and the normal-calibrated prediction extrapolate beyond the data,
and their agreement is expected under the composition hypothesis rather than independent
evidence for it. The higher *CNR1* in genomically stable tumours, independent of composition, is
an exploratory lead, given that the relation between CB1 and outcome has been reported to differ
between molecular subgroups [4]. *CNR2* sat mainly in B cells in both bulk and single-cell data,
which suggests that associations of *CNR2* with outcome [8] should be adjusted for immune
infiltration.

### Limitations

The bulk composition scores are proxies measured with error; random error in the scores biases
the adjustment towards under-correction [21], but if a marker gene itself changes in tumour
cells, the bias could go in either direction. The linear adjusted model is misspecified, and the
spline check could be fitted only in the two larger cohorts. Single-cell profiling detects *CNR1*
in under one per cent of most cell types, so the single-cell comparisons rest on few positive
cells per patient, and dissociation under-samples muscle and nerve. The thresholds of three
single-cell criteria were partly informed by a pooled look at the data, the S2 test was chosen
after S2 became testable, and the decomposition, its third counterfactual (reported as a sensitivity analysis),
the random-effects pooling, the model checks, the spline analysis and the normal-calibrated
estimate were all added after the results they respond to. Each is recorded in `DEVIATIONS.md`
in the repository, with its date, its reason, what had already been seen when it was made, and
whether it changes a reported result; none of them changes a pre-specified number. GSE144735 and GSE104836 are small. The epithelial-loss result is clear
only in GSE178341, where the S2 test was chosen after S2 became testable. We measured RNA, not
protein, and did not perform experimental validation. In situ hybridisation for *CNR1* in tumour and full-thickness
adjacent sections would test both the epithelial loss and the deeper-layer inference directly.

## Conclusions

In bulk colorectal tissue, most of the apparent loss of *CNR1* is explained by tissue
composition, above all by differences in enteric neural content between tumour and
adjacent-normal samples, and the adjusted estimate survives a model without the linearity assumption, with less precision than version 1
reported. At single-cell resolution, in the largest dataset, tumour epithelium also loses the
low-level *CNR1* that normal colonocytes express. Analyses of cannabinoid receptor genes in bulk tumour tissue should account
for tissue composition and immune infiltration, and claims about *CNR1* in tumour cells need
cell-resolved data.

## Data and code availability

All data are public: GEO series GSE44076, GSE44861, GSE104836, GSE132465, GSE144735 and
GSE178341, and the TCGA colorectal PanCancer Atlas study on cBioPortal
(`coadread_tcga_pan_can_atlas_2018`). The code that downloads the data, fits every model, draws
the figures and renders this manuscript is at
https://github.com/DevilEars/cnr1-crc-composition.

## Contributions and use of AI

This work was carried out by a human author working with AI systems. Contributions by role:

- **De Villiers Neethling:** conceptualisation, choice of research question and venue, agreement
  of the pre-specified robustness and single-cell criteria, review and approval of every change
  to the analysis code and manuscript, and responsibility for the content.
- **Claude (Anthropic; Claude Opus 5.5, used through the Claude Science plugin and Claude Code):**
  methodology, software, formal analysis, figures, literature review and the first draft of the
  text.
- **Grok (xAI):** independent review of the analysis and its interpretation, for both versions,
  using a written referee protocol held in the author's repository of AI skills.

Every number in this manuscript is generated by the analysis code, and the full history of the
analysis is in the public repository.

## Competing interests and funding

The author declares no competing interests. This work received no funding.

## Changes from version 1

- Added single-cell analyses with five criteria fixed before any tumour-normal comparison, in two
  primary datasets and one replication dataset, and a post hoc decomposition of the single-cell
  change.
- Corrected version 1's framing that normal colonic epithelium has essentially no *CNR1*, and
  replaced the conclusion that bulk data cannot exclude a loss in tumour cells with the finding
  that tumour epithelium loses *CNR1*.
- In response to an aiXiv agent review: added random-effects pooling with HKSJ intervals and
  leave-one-out pooling, tests of linearity and equal variance, discussion of the residual
  against healthy mucosa, and labelled the TCGA analyses exploratory.
- In response to an independent methods referee: added a spline sensitivity analysis with a
  decision rule fixed before fitting, and weakened the interpretation of the bulk composition
  effect to an inference.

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
22. Lee HO, et al. Lineage-dependent gene expression programs influence the immune landscape of
    colorectal cancer. *Nat Genet.* 2020. https://doi.org/10.1038/s41588-020-0636-z
23. Pelka K, et al. Spatially organized multicellular immune hubs in human colorectal cancer.
    *Cell.* 2021. https://doi.org/10.1016/j.cell.2021.08.003
24. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials.* 1986.
    https://doi.org/10.1016/0197-2456(86)90046-2
25. IntHout J, Ioannidis JPA, Borm GF. The Hartung-Knapp-Sidik-Jonkman method for random effects
    meta-analysis is straightforward and considerably outperforms the standard
    DerSimonian-Laird method. *BMC Med Res Methodol.* 2014. https://doi.org/10.1186/1471-2288-14-25
26. Ramsey JB. Tests for specification errors in classical linear least-squares regression
    analysis. *J R Stat Soc Series B.* 1969. https://doi.org/10.1111/j.2517-6161.1969.tb00796.x
27. Breusch TS, Pagan AR. A simple test for heteroscedasticity and random coefficient variation.
    *Econometrica.* 1979. https://doi.org/10.2307/1911963
28. White H. A heteroskedasticity-consistent covariance matrix estimator and a direct test for
    heteroskedasticity. *Econometrica.* 1980. https://doi.org/10.2307/1912934
29. MacKinnon JG, White H. Some heteroskedasticity-consistent covariance matrix estimators with
    improved finite sample properties. *J Econom.* 1985.
    https://doi.org/10.1016/0304-4076(85)90158-7
