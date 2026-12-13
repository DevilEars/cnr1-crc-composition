"""Figures. Plain matplotlib; one PNG per figure."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

BLUE, ORANGE, GREY = "#4C72B0", "#DD8452", "#6B6B6B"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    }
)


def composition_figure(
    geo: pd.DataFrame, comp: pd.DataFrame, tcga: pd.DataFrame, out: Path, seed: int
) -> Path:
    """a: CNR1 vs nervous-system score in non-tumour tissue; b: raw vs adjusted estimates;
    c: CNR2 vs B-cell score in TCGA."""
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.9), gridspec_kw={"wspace": 0.45})
    for grp, col, mk, lab in (
        ("normal", BLUE, "o", "adjacent normal"),
        ("mucosa", ORANGE, "s", "healthy mucosa"),
    ):
        s = geo[geo["group"] == grp]
        a.scatter(s["nervous_system"], s["CNR1"], s=8, c=col, marker=mk, alpha=0.6, lw=0, label=lab)
    a.set(xlabel="Nervous-system score", ylabel="CNR1 (log2)", title="Tracks gut nerves")
    a.legend(frameon=False, fontsize=7, loc="upper left")

    order = ["paired_raw", "paired_adjusted", "vs_mucosa_raw", "vs_mucosa_adjusted"]
    labels = [
        "Paired vs normal, raw",
        "Paired vs normal, adjusted",
        "vs healthy mucosa, raw",
        "vs healthy mucosa, adjusted",
    ]
    est = comp.set_index("model").loc[order]
    ys = np.arange(len(order))[::-1]
    for y, (_, r), lab in zip(ys, est.iterrows(), labels, strict=True):
        b.plot([r["ci_low"], r["ci_high"]], [y, y], c=BLUE, lw=1.2)
        b.plot(r["coef"], y, "o", c=BLUE, ms=4.5, mfc="white" if "raw" in lab else BLUE)
        b.text(-1.95, y + 0.2, lab, fontsize=7)
    b.axvline(0, c=GREY, lw=0.8, ls="--")
    b.set(
        yticks=[],
        xlim=(-2.0, 0.6),
        ylim=(-0.4, 3.75),
        xlabel="Tumour CNR1 difference (log2)",
        title="Smaller once adjusted",
    )
    b.spines["left"].set_visible(False)

    c.scatter(tcga["b_cell"], tcga["CNR2"], s=6, c=BLUE, alpha=0.45, lw=0)
    c.set(xlabel="B-cell score (z)", ylabel="CNR2 (log2)", title="CNR2 marks B cells")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    return out


def subtype_figure(tcga: pd.DataFrame, subtypes: list[str], out: Path, seed: int) -> Path:
    rng = np.random.default_rng(seed)
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    for i, s in enumerate(subtypes):
        v = tcga.loc[tcga["subtype"] == s, "CNR1"].dropna().to_numpy()
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=5, c=BLUE, alpha=0.45, lw=0)
        ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, c="k", lw=2)
        ax.text(i, ax.get_ylim()[1], f"n={len(v)}", ha="center", va="bottom", fontsize=7)
    ax.set(
        xticks=range(len(subtypes)),
        xticklabels=subtypes,
        ylabel="CNR1 (log2 RSEM+1)",
        xlabel="Molecular subtype",
    )
    fig.savefig(out)
    plt.close(fig)
    return out


def replication_figure(nums: dict, cohorts: list[str], out: Path) -> Path:
    """Forest plot from numbers.json: raw and composition-adjusted paired CNR1 change per
    cohort, and the pooled (fixed-effect) adjusted change, with 95% CIs. No pooled raw
    point: the raw changes are too heterogeneous for a fixed-effect pool."""
    rows = [*cohorts, "pooled"]
    fig, ax = plt.subplots(figsize=(5.2, 0.55 * len(rows) + 1.0))
    styles = (
        ("paired_raw", "raw", "white", 0.15),
        ("paired_adjusted", "composition-adjusted", BLUE, -0.15),
    )
    for model, label, face, dy in styles:
        for i, c in enumerate(rows):
            if c == "pooled" and model == "paired_raw":
                continue
            y = len(rows) - 1 - i + (dy if c != "pooled" else 0)
            k = f"{c}.{model}"
            ax.plot([nums[f"{k}.ci_low"], nums[f"{k}.ci_high"]], [y, y], c=BLUE, lw=1.2)
            marker = "D" if c == "pooled" else "o"
            lab = label if i == 0 else None
            ax.plot(nums[f"{k}.coef"], y, marker, c=BLUE, mfc=face, ms=5, label=lab)
    ax.axvline(0, c=GREY, lw=0.8, ls="--")
    ax.axhline(0.5, c=GREY, lw=0.5)
    note = (
        f"raw I² {nums['pooled.paired_raw.i2']:.2f}; "
        f"adjusted I² {nums['pooled.paired_adjusted.i2']:.2f}, "
        f"p = {nums['pooled.paired_adjusted.q_p']:.2f}"
    )
    ax.text(0.02, 0, note, transform=ax.get_yaxis_transform(), va="center", fontsize=7)
    labels = [f"{c} ({nums[f'{c}.n_pairs']} pairs)" for c in cohorts]
    ax.set_yticks(range(len(rows))[::-1], [*labels, "Pooled adjusted (fixed effect)"])
    ax.set(
        xlabel="CNR1 change, tumour \u2212 adjacent normal (log2), 95% CI",
        ylim=(-0.6, len(rows) + 0.2),  # headroom for the legend
    )
    ax.legend(frameon=False, fontsize=7, loc="upper left", ncols=2)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    return out
