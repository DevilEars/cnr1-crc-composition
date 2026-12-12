"""Step 3: fit all models; write results/tables/*.csv and results/numbers.json."""

import pandas as pd

from cnr1crc import DATA_PROCESSED, RESULTS, config, models, numbers


def main() -> None:
    cfg = config.load()
    cann = cfg["genes"]["cannabinoid"]
    tables = RESULTS / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    nums: dict = {}

    # Paired array cohorts: claims C1, C2
    array_scores = list(cfg["panels"]["array"])
    for cohort in cfg["cohorts"]:
        cid = cohort["id"]
        df = pd.read_parquet(DATA_PROCESSED / f"{cid}.parquet")
        pt = models.paired_tests(df, cann)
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
                for k in ("coef", "ci_low", "ci_high", "p"):
                    nums[f"{cid}.{m}.{k}"] = c.loc[m, k]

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
