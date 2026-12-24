"""Step 3b: single-cell analysis (config.yaml single_cell): fetch the GEO files, score the
pre-specified criteria S1 to S5 and the post hoc decomposition of the pseudo-bulk drop,
and write results/tables/single_cell_*.csv and
results/numbers_single_cell.json. Downloads about 1.4 GB on first run."""

from pathlib import Path

import pandas as pd

from cnr1crc import DATA_RAW, RESULTS, config, fetch, numbers, prepare
from cnr1crc import single_cell as sc

GEO = DATA_RAW / "geo"


def bulk_reference(cfg: dict) -> pd.Series:
    """Mean log2(TPM + 1) of every gene in the bulk reference cohort's normal samples."""
    cohort = next(c for c in cfg["cohorts"] if c["id"] == cfg["single_cell"]["bulk_reference"])
    path = fetch.geo_supplementary(cohort["id"], cohort["file"])
    df = prepare.prepare_table_cohort(cohort, None, path)
    return df[df["group"] == "normal"].drop(columns=["group", "pair_id"]).mean()


def fetch_files(accession: str, spec: dict, keys: tuple[str, ...]) -> dict[str, Path]:
    return {k: fetch.geo_supplementary(accession, spec[k]) for k in keys}


def flatten(prefix: str, d: dict) -> dict:
    return {f"{prefix}_{k}": (float(v) if isinstance(v, float) else v) for k, v in d.items()}


def main() -> None:
    cfg = config.load()
    scfg = cfg["single_cell"]
    crit, tol = scfg["criteria"], scfg["bulk_match_log2"]
    bulk = bulk_reference(cfg)
    nums, rows, patients, decomp = {}, [], [], []
    # Settings that the manuscript quotes, so that no threshold is typed by hand
    nums.update({f"sc_crit_{k}": v for k, v in crit.items()})
    nums["sc_bulk_match_log2"] = tol
    nums["sc_decomp_n_boot"] = scfg["decomposition"]["n_boot"]

    analyses = {"primary": [], "replication": []}
    for acc, spec in scfg["datasets"].items():
        f = fetch_files(acc, spec, ("counts", "annotation"))
        cells, epi = sc.read_lee(f["counts"], f["annotation"], spec, scfg)
        analyses["primary"].append((acc, cells, epi, ["unsorted"]))
        print(f"{acc}: {len(cells)} cells")
    for acc, spec in scfg["replication_mapping"].items():
        f = fetch_files(acc, spec, ("counts", "clusters", "metadata"))
        cells, epi = sc.read_pelka(f["counts"], f["clusters"], f["metadata"], spec)
        analyses["replication"].append((acc, cells, epi, spec["s4_processing"]))
        print(f"{acc}: {len(cells)} cells")

    for name, items in analyses.items():
        per, shares = [], []
        for acc, cells, epi, processing in items:
            out, sh = sc.evaluate(cells, epi, bulk, crit, tol, processing)
            dec = sc.decompose_boot(
                sc.group_summary(cells, processing), scfg["decomposition"]["n_boot"], cfg["seed"]
            )
            decomp.append({"analysis": name, "dataset": acc, **dec})
            nums.update(flatten(f"sc_{acc}_decomp", dec))
            out["n_cells"] = len(cells)
            out["n_patients"] = int(cells["patient"].nunique())
            per.append(out)
            shares.append(sh)
            rows.append({"analysis": name, "dataset": acc, **out})
            patients.append(sh.assign(analysis=name, dataset=acc).reset_index())
            nums.update(flatten(f"sc_{acc}", out))
        s4 = sc.s4_test(shares, per, crit)
        v = sc.verdict(per, s4, crit)
        s4["met"] = "met" if s4["met"] else "not met"
        nums.update(flatten(f"sc_{name}_s4", s4))
        # Verdicts as words, like the v1 robustness criteria; S2's verdict is whether the
        # epithelial comparison could be tested at all
        words = {"S2": ("testable", "not testable")}
        nums.update(
            {
                f"sc_{name}_{k}_met": words.get(k, ("met", "not met"))[0 if val else 1]
                for k, val in v.items()
            }
        )
        print(name, v, f"S4 p = {s4['p']:.3g} ({s4['n_lower']}/{s4['n_patients']} lower)")

    tables = RESULTS / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(tables / "single_cell_criteria.csv", index=False)
    pd.DataFrame(decomp).to_csv(tables / "single_cell_decomposition.csv", index=False)
    pd.concat(patients).to_csv(tables / "single_cell_s4_patients.csv", index=False)
    numbers.write(nums, RESULTS / "numbers_single_cell.json")
    print(f"single cell: {len(nums)} numbers written to results/numbers_single_cell.json")


if __name__ == "__main__":
    main()
