"""Turn raw downloads into tidy tables in data/processed/."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from cnr1crc import DATA_RAW


def parse_soft(
    path: Path, genes: set[str], symbol_column: str
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Stream a GEO SOFT family file, keeping only probes for `genes`.

    Returns (values: samples x probes, sample metadata: samples x characteristics) and,
    as `values.attrs["probe_gene"]`, the probe-to-gene map.
    """
    probe_gene: dict[str, str] = {}
    values: dict[str, dict[str, float]] = {}
    meta: dict[str, dict[str, str]] = {}
    section, sample, mode, header, sym_idx = None, None, None, None, None
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("^PLATFORM"):
                section = "platform"
            elif line.startswith("^SAMPLE"):
                section, sample = "sample", line.split("=", 1)[1].strip()
                values[sample], meta[sample] = {}, {}
            elif section == "sample" and line.startswith("!Sample_characteristics_ch1"):
                text = line.split("=", 1)[1].strip()
                if ": " in text:
                    key, val = text.split(": ", 1)
                    meta[sample][key] = val
            elif line.startswith(("!platform_table_begin", "!sample_table_begin")):
                mode = "header"
            elif line.startswith(("!platform_table_end", "!sample_table_end")):
                mode = None
            elif mode == "header":
                header = line.rstrip("\n").split("\t")
                sym_idx = header.index(symbol_column) if symbol_column in header else None
                mode = "rows"
            elif mode == "rows":
                parts = line.rstrip("\n").split("\t")
                if section == "platform":
                    if sym_idx is not None and sym_idx < len(parts) and parts[sym_idx] in genes:
                        probe_gene[parts[0]] = parts[sym_idx]
                elif parts[0] in probe_gene:
                    values[sample][parts[0]] = float(parts[1])
    vals = pd.DataFrame(values).T
    vals.attrs["probe_gene"] = probe_gene
    return vals, pd.DataFrame(meta).T


def best_probe_per_gene(values: pd.DataFrame, probe_gene: dict[str, str]) -> pd.DataFrame:
    """Collapse probes to genes, keeping each gene's probe with the highest mean signal."""
    best = {}
    for gene in sorted(set(probe_gene.values())):
        probes = [p for p, g in probe_gene.items() if g == gene and p in values.columns]
        if probes:
            best[gene] = max(probes, key=lambda p: values[p].mean())
    out = values[list(best.values())].copy()
    out.columns = list(best.keys())
    out.attrs["probes"] = best
    return out


def prepare_geo_cohort(cohort: dict, genes: list[str], soft_path: Path) -> pd.DataFrame:
    vals, meta = parse_soft(soft_path, set(genes), cohort["gene_symbol_column"])
    expr = best_probe_per_gene(vals, vals.attrs["probe_gene"])
    labels = {v: k for k, v in cohort["labels"].items()}
    df = expr.join(meta)
    df["group"] = df[cohort["sample_type_field"]].map(labels)
    df["pair_id"] = df[cohort["pair_field"]]
    df.index.name = "sample"
    df.attrs["probes"] = expr.attrs["probes"]
    return df


def _load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def prepare_tcga(cfg: dict, genes: list[str]) -> pd.DataFrame:
    """Primary tumours x (log2(RSEM+1) per gene + clinical fields)."""
    t = cfg["tcga"]
    rows = []
    for g in genes:
        p = DATA_RAW / "cbioportal" / "expression" / t["expression_profile"] / f"{g}.json"
        rows += [
            {"sample": x["sampleId"], "patient": x["patientId"], "gene": g, "value": x["value"]}
            for x in _load_json(p)
        ]
    long = pd.DataFrame(rows)
    expr = long.pivot_table(index=["sample", "patient"], columns="gene", values="value")
    expr = np.log2(expr.clip(lower=0) + 1).reset_index()
    expr = expr[expr["sample"].str.endswith(t["primary_suffix"])]

    clin_dir = DATA_RAW / "cbioportal" / "clinical" / t["study"]
    pat = pd.DataFrame(_load_json(clin_dir / "patient.json")).pivot(
        index="patientId", columns="clinicalAttributeId", values="value"
    )
    df = expr.merge(pat, left_on="patient", right_index=True, how="left")
    stage = df["AJCC_PATHOLOGIC_TUMOR_STAGE"].str.replace("STAGE ", "", regex=False)
    df["stage"] = stage.str.rstrip("ABC").map({"I": 1, "II": 2, "III": 3, "IV": 4})
    df["age"] = pd.to_numeric(df["AGE"], errors="coerce")
    df["os_months"] = pd.to_numeric(df["OS_MONTHS"], errors="coerce")
    df["os_event"] = df["OS_STATUS"].astype(str).str.startswith("1").astype(float)
    df.loc[df["OS_STATUS"].isna(), "os_event"] = np.nan
    parts = df["SUBTYPE"].str.split("_")
    df["site"], df["subtype"] = parts.str[0], parts.str[1]
    return df.set_index("sample")
