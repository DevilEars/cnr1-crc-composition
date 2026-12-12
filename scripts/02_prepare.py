"""Step 2: tidy raw data into data/processed/*.parquet, with composition scores."""

import json

from cnr1crc import DATA_PROCESSED, DATA_RAW, config, prepare, scores


def main() -> None:
    cfg = config.load()
    genes = config.all_genes(cfg)
    DATA_PROCESSED.mkdir(parents=True, exist_ok=True)

    probes = {}
    for cohort in cfg["cohorts"]:
        soft = DATA_RAW / "geo" / f"{cohort['id']}_family.soft.gz"
        df = prepare.prepare_geo_cohort(cohort, genes, soft)
        probes[cohort["id"]] = df.attrs["probes"]
        df = df.join(scores.mean_score(df, cfg["panels"]["array"]))
        df.to_parquet(DATA_PROCESSED / f"{cohort['id']}.parquet")

    tcga = prepare.prepare_tcga(cfg, genes)
    tcga = tcga.join(scores.z_score(tcga[genes], cfg["panels"]["tcga"]))
    tcga.to_parquet(DATA_PROCESSED / "tcga.parquet")
    (DATA_PROCESSED / "probes.json").write_text(json.dumps(probes, indent=2, sort_keys=True))
    print(f"prepared: {len(cfg['cohorts'])} array cohort(s); TCGA {len(tcga)} primary tumours")


if __name__ == "__main__":
    main()
