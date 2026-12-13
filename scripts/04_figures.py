"""Step 4: draw figures into results/figures/."""

import json

import pandas as pd

from cnr1crc import DATA_PROCESSED, RESULTS, config, plots


def main() -> None:
    cfg = config.load()
    figs = RESULTS / "figures"
    cid = cfg["cohorts"][0]["id"]
    geo = pd.read_parquet(DATA_PROCESSED / f"{cid}.parquet")
    comp = pd.read_csv(RESULTS / "tables" / f"{cid}_cnr1_composition.csv")
    tcga = pd.read_parquet(DATA_PROCESSED / "tcga.parquet")
    sub = tcga[tcga["subtype"].notna()]
    plots.composition_figure(geo, comp, sub, figs / "fig_composition.png", cfg["seed"])
    plots.subtype_figure(
        sub, ["CIN", "MSI", "GS", "POLE"], figs / "fig_cnr1_subtype.png", cfg["seed"]
    )
    nums = json.loads((RESULTS / "numbers.json").read_text(encoding="utf-8"))
    cohorts = [c["id"] for c in cfg["cohorts"]]
    plots.replication_figure(nums, cohorts, figs / "fig_replication.png")
    rob = pd.read_csv(RESULTS / "tables" / "cnr1_robustness.csv")
    pc = pd.read_csv(RESULTS / "tables" / "positive_controls.csv")
    plots.robustness_figure(rob, pc, cfg["robustness"]["criteria"], figs / "fig_robustness.png")
    print("figures written to results/figures/")


if __name__ == "__main__":
    main()
