"""Cell-type composition scores from marker-gene panels."""

from __future__ import annotations

import pandas as pd


def mean_score(expr: pd.DataFrame, panels: dict[str, list[str]]) -> pd.DataFrame:
    """Panel score = mean of the panel genes' (log-scale) expression. Used for arrays.

    Every panel gene must be present: a platform that uses another symbol needs a
    `symbol_aliases` entry in the cohort's config, which maps it before scoring.
    """
    missing = {n: [g for g in genes if g not in expr.columns] for n, genes in panels.items()}
    missing = {n: g for n, g in missing.items() if g}
    if missing:
        raise ValueError(
            f"panel genes missing from expression data: {missing}; if the platform uses "
            "another symbol, add it to the cohort's symbol_aliases in config.yaml"
        )
    return pd.DataFrame({name: expr[genes].mean(axis=1) for name, genes in panels.items()})


def z_score(expr: pd.DataFrame, panels: dict[str, list[str]]) -> pd.DataFrame:
    """Panel score = mean of per-gene z-scores across samples. Used for TCGA."""
    z = (expr - expr.mean()) / expr.std()
    return pd.DataFrame({name: z[genes].mean(axis=1) for name, genes in panels.items()})
