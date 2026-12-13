"""Step 1: download all public data into data/raw/ (skips files already current)."""

from cnr1crc import config, fetch


def main() -> None:
    cfg = config.load()
    genes = config.all_genes(cfg)
    t = cfg["tcga"]
    entrez = fetch.cbioportal_gene_ids(genes)
    fetch.cbioportal_expression(t["expression_profile"], t["sample_list"], entrez)
    fetch.cbioportal_clinical(t["study"])
    for cohort in cfg["cohorts"]:
        if cohort["source"] == "geo_soft":
            fetch.geo_soft(cohort["id"])
        elif cohort["source"] == "geo_suppl_table":
            fetch.geo_supplementary(cohort["id"], cohort["file"])
        else:
            raise ValueError(f"unknown source {cohort['source']!r} for {cohort['id']}")
    print(f"fetched: {len(genes)} genes from cBioPortal, {len(cfg['cohorts'])} GEO cohort(s)")


if __name__ == "__main__":
    main()
