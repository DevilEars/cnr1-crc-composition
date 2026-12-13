"""Turn raw downloads into tidy tables in data/processed/."""

from __future__ import annotations

import contextlib
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from cnr1crc import DATA_RAW


def parse_soft(
    path: Path,
    genes: set[str],
    symbol_column: str,
    aliases: dict[str, str] | None = None,
    platform: str | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Stream a GEO SOFT family file, keeping only probes for `genes`.

    `aliases` maps a platform's gene symbol to the symbol used in `genes` (for platforms
    annotated with withdrawn symbols). With `platform`, only that platform's table and
    samples are read.

    Returns (values: samples x probes, sample metadata: samples x characteristics) and,
    as `values.attrs["probe_gene"]`, the probe-to-gene map.
    """
    aliases = aliases or {}
    probe_gene: dict[str, str] = {}
    values: dict[str, dict[str, float]] = {}
    meta: dict[str, dict[str, str]] = {}
    section, sample, mode, header, sym_idx = None, None, None, None, None
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("^PLATFORM"):
                gpl = line.split("=", 1)[1].strip()
                section = "platform" if platform in (None, gpl) else "other"
            elif line.startswith("^SAMPLE"):
                section, sample = "sample", line.split("=", 1)[1].strip()
                values[sample], meta[sample] = {}, {}
            elif section == "sample" and line.startswith("!Sample_platform_id"):
                if platform not in (None, line.split("=", 1)[1].strip()):
                    del values[sample], meta[sample]
                    section = "other"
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
                    if sym_idx is not None and sym_idx < len(parts):
                        symbol = aliases.get(parts[sym_idx], parts[sym_idx])
                        if symbol in genes:
                            probe_gene[parts[0]] = symbol
                elif section == "sample" and parts[0] in probe_gene:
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
    vals, meta = parse_soft(
        soft_path,
        set(genes),
        cohort["gene_symbol_column"],
        aliases=cohort.get("symbol_aliases"),
        platform=cohort.get("platform"),
    )
    expr = best_probe_per_gene(vals, vals.attrs["probe_gene"])
    labels = {v: k for k, v in cohort["labels"].items()}
    df = expr.join(meta)
    df["group"] = df[cohort["sample_type_field"]].map(labels)
    df["pair_id"] = df[cohort["pair_field"]]
    df.index.name = "sample"
    df.attrs["probes"] = expr.attrs["probes"]
    return df


def parse_soft_matrix(
    path: Path,
    symbol_column: str,
    aliases: dict[str, str] | None = None,
    platform: str | None = None,
) -> tuple[pd.DataFrame, dict[str, str], pd.DataFrame]:
    """Every annotated probe of a GEO SOFT family file, as a samples x probes matrix.

    Same parsing rules as `parse_soft` (aliases, platform filter, a probe kept only when
    its symbol column holds one symbol), but values go into one array per sample so a
    whole platform fits in memory. Returns (values, probe -> gene map, sample metadata).
    """
    aliases = aliases or {}
    probe_gene: dict[str, str] = {}
    probe_idx: dict[str, int] = {}
    values: dict[str, np.ndarray] = {}
    meta: dict[str, dict[str, str]] = {}
    section, sample, mode, sym_idx = None, None, None, None
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("^PLATFORM"):
                gpl = line.split("=", 1)[1].strip()
                section = "platform" if platform in (None, gpl) else "other"
            elif line.startswith("^SAMPLE"):
                section, sample = "sample", line.split("=", 1)[1].strip()
                values[sample] = np.full(len(probe_idx), np.nan)
                meta[sample] = {}
            elif section == "sample" and line.startswith("!Sample_platform_id"):
                if platform not in (None, line.split("=", 1)[1].strip()):
                    del values[sample], meta[sample]
                    section = "other"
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
                    if sym_idx is not None and sym_idx < len(parts):
                        symbol = aliases.get(parts[sym_idx], parts[sym_idx])
                        if symbol and "///" not in symbol:
                            probe_gene[parts[0]] = symbol
                            probe_idx[parts[0]] = len(probe_idx)
                elif section == "sample" and parts[0] in probe_idx:
                    with contextlib.suppress(ValueError):  # empty value: left missing
                        values[sample][probe_idx[parts[0]]] = float(parts[1])
    vals = pd.DataFrame(
        np.vstack(list(values.values())), index=list(values), columns=list(probe_idx)
    )
    return vals, probe_gene, pd.DataFrame(meta).T


def collapse_probes(values: pd.DataFrame, probe_gene: dict[str, str]) -> pd.DataFrame:
    """Vectorised `best_probe_per_gene` for whole platforms: each gene keeps its probe with
    the highest mean signal (first in platform order on ties)."""
    means = values.mean()
    genes = pd.Series(probe_gene).reindex(values.columns)
    best = means.groupby(genes.to_numpy(), sort=True).idxmax().dropna()
    out = values[best.to_numpy()].copy()
    out.columns = best.index
    return out


def prepare_geo_cohort_all_genes(cohort: dict, soft_path: Path) -> pd.DataFrame:
    """Like `prepare_geo_cohort`, for every gene on the platform (robustness analyses)."""
    vals, probe_gene, meta = parse_soft_matrix(
        soft_path,
        cohort["gene_symbol_column"],
        aliases=cohort.get("symbol_aliases"),
        platform=cohort.get("platform"),
    )
    df = collapse_probes(vals, probe_gene)
    labels = {v: k for k, v in cohort["labels"].items()}
    df["group"] = meta[cohort["sample_type_field"]].map(labels)
    df["pair_id"] = meta[cohort["pair_field"]]
    df.index.name = "sample"
    return df


TRANSFORMS = {"none": lambda x: x, "log2_plus_1": lambda x: np.log2(x.clip(lower=0) + 1)}


def prepare_table_cohort(cohort: dict, genes: list[str] | None, table_path: Path) -> pd.DataFrame:
    """A gene x sample expression table (e.g. RNA-seq TPM from GEO supplementary files).
    With `genes` None, every gene in the table is kept.

    The first column is the gene symbol. Sample columns are matched by the cohort's
    `sample_column_regex`, whose named groups `pair` and `type` give the pair id and the
    sample-type code (mapped to a group through `type_codes`); other columns are ignored.
    A symbol listed more than once keeps its row with the highest mean, as for probes.
    """
    raw = pd.read_csv(table_path, sep="\t", index_col=0)
    pattern = re.compile(cohort["sample_column_regex"])
    codes = {v: k for k, v in cohort["type_codes"].items()}
    samples = {c: m for c in raw.columns if (m := pattern.match(str(c)))}
    if not samples:
        raise ValueError(f"{cohort['id']}: no column matches {pattern.pattern!r}")
    aliases = cohort.get("symbol_aliases") or {}
    sym = raw.index.astype(str).map(lambda g: aliases.get(g, g))
    keep = sym.isin(genes) if genes is not None else np.ones(len(sym), dtype=bool)
    vals = raw.loc[keep, list(samples)].astype(float)
    vals.index = sym[keep]
    order = vals.mean(axis=1).to_numpy().argsort(kind="stable")[::-1]  # highest mean first
    vals = vals.iloc[order]
    vals = vals[~vals.index.duplicated()]
    df = TRANSFORMS[cohort.get("transform", "none")](vals.T).sort_index(axis=1)
    df["group"] = [codes.get(samples[c]["type"]) for c in df.index]
    df["pair_id"] = [samples[c]["pair"] for c in df.index]
    df.index.name = "sample"
    return df


def check_cohort_genes(
    df: pd.DataFrame, cohort: dict, required: list[str], panel_genes: set[str]
) -> list[str]:
    """Fail unless every required gene is present or listed in the cohort's `missing_ok`.

    `missing_ok` may not list a panel gene (a platform that names a panel gene differently
    needs a `symbol_aliases` entry), nor a gene that is present. Returns the absent genes.
    """
    cid, ok = cohort["id"], set(cohort.get("missing_ok") or [])
    if ok & panel_genes:
        raise ValueError(
            f"{cid}: missing_ok lists panel genes {sorted(ok & panel_genes)}; "
            "panel genes must be present, mapped through symbol_aliases if renamed"
        )
    absent = [g for g in required if g not in df.columns]
    if unexpected := sorted(set(absent) - ok):
        raise ValueError(
            f"{cid}: genes missing from expression data: {unexpected}; list them in the "
            "cohort's missing_ok (or symbol_aliases, if renamed) in config.yaml"
        )
    if stale := sorted(ok - set(absent)):
        raise ValueError(f"{cid}: missing_ok lists genes that are present: {stale}")
    return absent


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
