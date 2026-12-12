"""Load config.yaml."""

from __future__ import annotations

from functools import cache
from typing import Any

import yaml

from cnr1crc import ROOT


@cache
def load(path: str | None = None) -> dict[str, Any]:
    with open(path or ROOT / "config.yaml", encoding="utf-8") as f:
        return yaml.safe_load(f)


def all_genes(cfg: dict[str, Any]) -> list[str]:
    """Every gene the analysis needs: cannabinoid genes plus all panel genes."""
    genes = set(cfg["genes"]["cannabinoid"])
    for panels in cfg["panels"].values():
        for members in panels.values():
            genes.update(members)
    return sorted(genes)
