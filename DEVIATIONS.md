# Deviations from locked rules

Every change made after a rule, threshold or criterion was locked in `config.yaml`. See the
pre-locking protocol in `AGENTS.md`. Newest last.

The protocol was adopted after manuscript version 2 was analysed, so the entries below are
recorded retrospectively from the commit history and the dated notes in `config.yaml`. Each
addition was also labelled post hoc in the manuscript when it was made; this file collects
them in one place, as step 6 of the protocol requires. Nothing here was removed from or
contradicts the pre-specified criteria, which stand as locked and are reported whether they
passed or failed.

| Date | Change | Reason | Seen before the change | Changes a reported result? |
|---|---|---|---|---|
| 2026-12-13 | Added the normal-calibrated prediction: calibrate *CNR1* on the composition scores in paired normal samples only, predict each paired tumour from its own scores, report the mean tumour residual with a 2,000-resample percentile bootstrap over pairs. | An independent review of the v1 draft asked for an estimate that does not assume the tumour samples lie inside the calibration range. | The pre-specified paired and composition-adjusted results, and the v1 robustness criteria (a) to (c), for every cohort. | No. It adds a reported estimate; it changes none of the pre-specified numbers, and the manuscript labels it post hoc. |
| 2026-12-23 | Added random-effects pooling (DerSimonian–Laird with HKSJ intervals) beside the pre-specified fixed-effect pooling, and per-cohort checks of the adjusted paired model (RESET, Breusch–Pagan, White, HC3 intercept). | The aiXiv agent review of v1 asked whether the fixed-effect pooling and the linear model were defensible. | All v1 results, including the pooled adjusted change. | No. The fixed-effect results stay primary; the random-effects estimate and the failed checks are reported beside them. |
| 2026-12-23 | Added the pseudo-bulk decomposition: three counterfactuals (group shares, epithelial per-cell levels, other-group per-cell levels) with the remainder as non-additivity. The third counterfactual was added the same day, after the first two left the majority of the change in GSE132465 unexplained. | The first two counterfactuals did not account for the single-cell drop, so the remaining term had to be attributed or shown to be non-additive. | The single-cell criteria results S1 to S5, and the first two counterfactuals' values. | No pre-specified result. The third counterfactual is reported as a sensitivity analysis, with the first two as primary. |
| 2026-12-24 | Added the spline sensitivity analysis and leave-one-cohort-out pooling, with the decision rule in `config.yaml` (`spline_df`, `spline_min_pairs`, `spline_margin_log2`). | The RESET check failed in every cohort, and an independent methods referee asked for a non-linear sensitivity analysis and for the influence of the n = 10 cohort. | The failed RESET checks, and all pooled results. | No. The rule it tests was committed before any spline was fitted to real data. |
| 2026-12-24 | Changed `spline_df` from 3 to 5. | The known-answer test on simulated data showed 3 degrees of freedom bias the estimate at zero composition change (0.34 for a true 0.40 over 5,000 points); 5 recover it (0.41). | Nothing on real data: the change was made before any spline model was fitted to a cohort. Only the simulated known-answer test had been seen. | No. |
| 2026-12-24 | Softened the epithelial-loss claim in the manuscript. | An independent methods referee judged the claim stronger than the evidence, which is clear in only one of the three datasets. | The full single-cell and decomposition results. | It changes wording, not a number. |
