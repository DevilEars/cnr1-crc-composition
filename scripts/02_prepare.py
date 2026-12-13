"""Step 2: tidy raw data into data/processed/*.parquet, with composition scores."""

import json

from cnr1crc import DATA_PROCESSED, DATA_RAW, config, prepare, scores


def main() -> None:
    cfg = config.load()
    genes = config.all_genes(cfg)
    DATA_PROCESSED.mkdir(parents=True, exist_ok=True)

    panel_genes = {g for members in cfg["panels"]["array"].values() for g in members}
    required = list(dict.fromkeys([*cfg["genes"]["cannabinoid"], *sorted(panel_genes)]))
    probes = {}
    for cohort in cfg["cohorts"]:
        if cohort["source"] == "geo_soft":
            soft = DATA_RAW / "geo" / f"{cohort['id']}_family.soft.gz"
            df = prepare.prepare_geo_cohort(cohort, genes, soft)
            probes[cohort["id"]] = df.attrs["probes"]
        elif cohort["source"] == "geo_suppl_table":
            df = prepare.prepare_table_cohort(cohort, genes, DATA_RAW / "geo" / cohort["file"])
        else:
            raise ValueError(f"unknown source {cohort['source']!r} for {cohort['id']}")
        absent = prepare.check_cohort_genes(df, cohort, required, panel_genes)
        if absent:
            print(f"{cohort['id']}: not on platform (missing_ok in config.yaml): {absent}")
        try:
            df = df.join(scores.mean_score(df, cfg["panels"]["array"]))
        except ValueError as e:
            raise ValueError(f"{cohort['id']}: {e}") from e
        df.to_parquet(DATA_PROCESSED / f"{cohort['id']}.parquet")

        # Every gene on the platform, for the robustness analyses (analysis C)
        if cohort["source"] == "geo_soft":
            full = prepare.prepare_geo_cohort_all_genes(cohort, soft)
        else:
            full = prepare.prepare_table_cohort(cohort, None, DATA_RAW / "geo" / cohort["file"])
        shared = [g for g in required if g in df.columns]
        if not full[shared].reindex(df.index).equals(df[shared]):
            raise ValueError(f"{cohort['id']}: full gene matrix disagrees with the baseline genes")
        full.to_parquet(DATA_PROCESSED / f"{cohort['id']}_all_genes.parquet")
        print(f"{cohort['id']}: {full.shape[1] - 2} genes on the platform")

    tcga = prepare.prepare_tcga(cfg, genes)
    tcga = tcga.join(scores.z_score(tcga[genes], cfg["panels"]["tcga"]))
    tcga.to_parquet(DATA_PROCESSED / "tcga.parquet")
    (DATA_PROCESSED / "probes.json").write_text(json.dumps(probes, indent=2, sort_keys=True))
    print(f"prepared: {len(cfg['cohorts'])} paired cohort(s); TCGA {len(tcga)} primary tumours")


if __name__ == "__main__":
    main()
