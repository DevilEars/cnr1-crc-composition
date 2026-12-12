"""Cell-type composition scores from marker-gene panels."""

from __future__ import annotations

import pandas as pd


def mean_score(expr: pd.DataFrame, panels: dict[str, list[str]]) -> pd.DataFrame:
    """Panel score = mean of the panel genes' (log-scale) expression. Used for arrays."""
    return pd.DataFrame({name: expr[genes].mean(axis=1) for name, genes in panels.items()})


def z_score(expr: pd.DataFrame, panels: dict[str, list[str]]) -> pd.DataFrame:
    """Panel score = mean of per-gene z-scores across samples. Used for TCGA."""
    z = (expr - expr.mean()) / expr.std()
    return pd.DataFrame({name: z[genes].mean(axis=1) for name, genes in panels.items()})
