"""Step 3: fit all models; write results/tables/*.csv and results/numbers.json."""

import pandas as pd

from cnr1crc import DATA_PROCESSED, RESULTS, config, models, numbers, robustness


def main() -> None:
    cfg = config.load()
    cann = cfg["genes"]["cannabinoid"]
    tables = RESULTS / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    nums: dict = {}

    # Paired cohorts: claims C1, C2; replication and pooling (analysis A)
    array_scores = list(cfg["panels"]["array"])
    replication = []
    calibration = []
    checks = []
    splines = []
    for cohort in cfg["cohorts"]:
        cid = cohort["id"]
        df = pd.read_parquet(DATA_PROCESSED / f"{cid}.parquet")
        # Genes absent from a platform must be listed in missing_ok (checked in prepare);
        # the BH family for the tumour-normal tests is then the remaining genes.
        not_tested = [g for g in cann if g in (cohort.get("missing_ok") or [])]
        tested = [g for g in cann if g not in not_tested]
        if not_tested:
            print(
                f"{cid}: tumour-normal tests and BH correction over {len(tested)} of "
                f"{len(cann)} genes; not on platform: {not_tested}"
            )
        pt = models.paired_tests(df, tested)
        pt.to_csv(tables / f"{cid}_tumour_vs_normal.csv", index=False)
        comp = models.composition_models(df, "CNR1", array_scores)
        comp.to_csv(tables / f"{cid}_cnr1_composition.csv", index=False)
        c = comp.set_index("model")
        nums[f"{cid}.n_pairs"] = int(pt["n_pairs"].iloc[0])
        nums[f"{cid}.cnr1_fold_change"] = pt.set_index("gene").loc["CNR1", "fold_change"]
        nums[f"{cid}.cnr1_pct_lower"] = pt.set_index("gene").loc[
            "CNR1", "pct_pairs_lower_in_tumour"
        ]
        nums[f"{cid}.nontumour_r2"] = c.loc["nontumour_r2", "coef"]
        nums[f"{cid}.rho_nervous"] = c.loc["nontumour_spearman_nervous_system", "coef"]
        nums[f"{cid}.rho_smooth"] = c.loc["nontumour_spearman_smooth_muscle", "coef"]
        for m in ("paired_raw", "paired_adjusted", "vs_mucosa_raw", "vs_mucosa_adjusted"):
            if m in c.index:
                for k in ("coef", "se", "ci_low", "ci_high", "p"):
                    nums[f"{cid}.{m}.{k}"] = c.loc[m, k]
        nums[f"{cid}.n_genes_tested"] = len(tested)
        # Post hoc (added after independent review): calibrate on normals, predict tumours
        cal = models.normal_calibrated(
            df, "CNR1", array_scores, cfg["normal_calibration"]["n_boot"], cfg["seed"]
        )
        calibration.append({"cohort": cid, **cal})
        # Post hoc (after the aiXiv review): checks of the adjusted paired model
        if cfg["review_checks"]["model_checks"]:
            chk = models.paired_adjusted_checks(df, "CNR1", array_scores)
            checks.append({"cohort": cid, **chk})
            for k, v in chk.items():
                nums[f"check.{cid}.{k}"] = v
        # Post hoc (after the referee report): spline-adjusted change, larger cohorts only
        rc = cfg["review_checks"]
        n_pairs = len(models.pair_tables(df, ["CNR1"])[0])
        if n_pairs >= rc["spline_min_pairs"]:
            spl = models.spline_adjusted(df, "CNR1", array_scores, rc["spline_df"])
            ok = (
                spl["ci_low"] <= 0 <= spl["ci_high"]
                and abs(spl["coef"]) <= rc["spline_margin_log2"]
            )
            splines.append({"cohort": cid, **spl, "rule_met": ok})
            for k, v in spl.items():
                nums[f"spline.{cid}.{k}"] = v
        else:
            splines.append({"cohort": cid, "n": n_pairs, "rule_met": None})
        nums[f"spline.{cid}.fitted"] = n_pairs >= rc["spline_min_pairs"]
        for k, v in cal.items():
            nums[f"calib.{cid}.{k}"] = v
        for m in ("paired_raw", "paired_adjusted"):
            replication.append(
                {
                    "cohort": cid,
                    "model": m,
                    **c.loc[m].dropna().to_dict(),
                    "genes_tested": len(tested),
                    "genes_not_on_platform": " ".join(not_tested),
                }
            )

    # Fixed-effect inverse-variance pooling from each model's own standard error
    rep = pd.DataFrame(replication)
    nums["pooled.cohorts"] = ", ".join(rep["cohort"].unique())
    nums["pooled.n_pairs"] = int(rep.loc[rep["model"] == "paired_raw", "n"].sum())
    pooled_rows = []
    for m in ("paired_raw", "paired_adjusted"):
        r = rep["model"] == m
        pooled = models.fixed_effect_pool(rep.loc[r, "coef"], rep.loc[r, "se"])
        rep.loc[r, "q_contrib"] = pooled.pop("q_contrib")
        for cid, qc in zip(rep.loc[r, "cohort"], rep.loc[r, "q_contrib"], strict=True):
            nums[f"{cid}.{m}.q_contrib"] = qc
        pooled_rows.append({"cohort": "pooled", "model": m, "n": rep.loc[r, "n"].sum(), **pooled})
        for k, v in pooled.items():
            nums[f"pooled.{m}.{k}"] = v
    # Post hoc (after the aiXiv review): random-effects pooling beside the fixed effect
    re_rows = []
    for m in cfg["review_checks"]["random_effects"]:
        src = pd.DataFrame(calibration) if m == "calibrated" else rep[rep["model"] == m]
        re = models.random_effects_pool(src["coef"], src["se"])
        re_rows.append({"model": m, **re})
        for k, v in re.items():
            nums[f"pooled_re.{m}.{k}"] = v
    pd.DataFrame(re_rows).to_csv(tables / "cnr1_random_effects.csv", index=False)
    sp = pd.DataFrame(splines)
    sp.to_csv(tables / "cnr1_spline_adjusted.csv", index=False)
    fitted = sp["rule_met"].notna()
    nums["spline.n_cohorts_fitted"] = int(fitted.sum())
    for k in ("spline_df", "spline_min_pairs", "spline_margin_log2"):
        nums[f"spline.{k.removeprefix('spline_')}"] = cfg["review_checks"][k]
    nums["spline.rule_met"] = "met" if sp.loc[fitted, "rule_met"].all() else "not met"
    if cfg["review_checks"]["leave_one_out"]:
        loo_rows = []
        for m in cfg["review_checks"]["random_effects"]:
            src = pd.DataFrame(calibration) if m == "calibrated" else rep[rep["model"] == m]
            for row in models.leave_one_out(src["cohort"], src["coef"], src["se"]):
                loo_rows.append({"model": m, **row})
                for k, v in row.items():
                    if k != "left_out":
                        nums[f"loo.{m}.{row['left_out']}.{k}"] = v
        pd.DataFrame(loo_rows).to_csv(tables / "cnr1_leave_one_out.csv", index=False)
    if checks:
        pd.DataFrame(checks).to_csv(tables / "cnr1_adjusted_model_checks.csv", index=False)
    rep = pd.concat([rep, pd.DataFrame(pooled_rows)], ignore_index=True)
    cols = ["cohort", "model", "n", "coef", "se", "ci_low", "ci_high", "p", "r2", "q_contrib"]
    cols += ["k", "q", "q_df", "q_p", "i2", "genes_tested", "genes_not_on_platform"]
    counts = ["n", "k", "q_df", "genes_tested"]
    rep[counts] = rep[counts].astype("Int64")
    rep[cols].to_csv(tables / "cnr1_composition_replication.csv", index=False)

    # Normal-calibrated tumour residuals, pooled with each cohort's bootstrap standard error
    cal = pd.DataFrame(calibration)
    nums["calib.n_boot"] = cfg["normal_calibration"]["n_boot"]
    pooled_cal = models.fixed_effect_pool(cal["coef"], cal["se"])
    pooled_cal.pop("q_contrib")
    for k, v in pooled_cal.items():
        nums[f"calib.pooled.{k}"] = v
    cal = pd.concat([cal, pd.DataFrame([{"cohort": "pooled", **pooled_cal}])], ignore_index=True)
    cal.to_csv(tables / "cnr1_normal_calibrated.csv", index=False)

    # Robustness of the adjusted change: variants, positive controls, null (analysis C)
    frames = {
        c["id"]: pd.read_parquet(DATA_PROCESSED / f"{c['id']}_all_genes.parquet")
        for c in cfg["cohorts"]
    }
    rob, pc, null, crit = robustness.run(cfg, frames)
    base = rob[(rob["variant"] == "baseline") & (rob["cohort"] != "pooled")]
    for cid, coef in zip(base["cohort"], base["coef"], strict=True):
        if abs(coef - nums[f"{cid}.paired_adjusted.coef"]) > 1e-9:
            raise ValueError(f"{cid}: robustness baseline differs from the paired model")
    rob.to_csv(tables / "cnr1_robustness.csv", index=False)
    pc.to_csv(tables / "positive_controls.csv", index=False)
    null.to_csv(tables / "null_panels_summary.csv", index=False)
    nums.update(robustness.numbers(rob, pc, null, crit, cfg["robustness"]))
    # Share of each cohort's raw drop left when the nervous-system panel is left out
    for cid in (c["id"] for c in cfg["cohorts"]):
        key = f"robust.{cid}.without_nervous_system.coef"
        if key in nums:
            nums[f"robust.{cid}.without_nervous_system.share_of_raw"] = (
                nums[key] / nums[f"{cid}.paired_raw.coef"]
            )
    print(
        "robustness criteria: "
        + ", ".join(f"({k}) {'met' if crit[f'{k}_met'] else 'NOT met'}" for k in "abc")
    )

    # TCGA: claims C3 to C6
    tcga = pd.read_parquet(DATA_PROCESSED / "tcga.parquet")
    surv = models.tcga_gene_survival(tcga, cann)
    surv.to_csv(tables / "tcga_stage_survival.csv", index=False)

    sub = tcga[tcga["subtype"].notna()]
    comp_scores = ["smooth_muscle", "nervous_system", "epithelium", "fibroblast"]
    st = models.subtype_models(sub, "CNR1", cfg["tcga"]["subtypes_main"], comp_scores)
    st.to_csv(tables / "tcga_cnr1_subtype.csv", index=False)
    s = st.set_index(["model", "term"])
    for m in ("base", "composition"):
        for term, key in (
            ("C(subtype)[T.GS]", "gs"),
            ("C(subtype)[T.MSI]", "msi"),
            ("stage", "stage"),
        ):
            for k in ("coef", "ci_low", "ci_high", "p"):
                nums[f"tcga.cnr1_{m}.{key}.{k}"] = s.loc[(m, term), k]
    nums["tcga.n_subtyped"] = len(sub)

    imm = models.immune_models(sub, "CNR2", ["b_cell", "plasma_cell", "t_cell", "myeloid"])
    imm.to_csv(tables / "tcga_cnr2_immune.csv", index=False)
    i = imm.set_index(["model", "term"])
    nums["tcga.cnr2_rho_bcell"] = i.loc[("spearman", "b_cell"), "coef"]
    nums["tcga.cnr2_rho_tcell"] = i.loc[("spearman", "t_cell"), "coef"]
    nums["tcga.cnr2_joint_r2"] = i.loc[("joint_ols", "b_cell"), "r2"]
    nums["tcga.cnr2_bcell_coef"] = i.loc[("joint_ols", "b_cell"), "coef"]
    nums["tcga.cnr2_tcell_p"] = i.loc[("joint_ols", "t_cell"), "p"]

    cox = pd.DataFrame(
        [
            {"model": "CNR2 | age, stage", **models.cox_per_sd(sub, "CNR2", ["age", "stage"])},
            {
                "model": "CNR2 | age, stage, B and T cells",
                **models.cox_per_sd(sub, "CNR2", ["age", "stage", "b_cell", "t_cell"]),
            },
        ]
    )
    cox.to_csv(tables / "tcga_cnr2_survival.csv", index=False)
    for k in ("hr_per_sd", "ci_low", "ci_high", "n", "deaths"):
        nums[f"tcga.cnr2_cox.{k}"] = cox.iloc[0][k]

    numbers.write(nums, RESULTS / "numbers.json")
    print(f"models: {len(nums)} numbers written to results/numbers.json")


if __name__ == "__main__":
    main()
