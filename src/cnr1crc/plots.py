"""Figures. Plain matplotlib; one PNG per figure."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

BLUE, ORANGE, GREY = "#4C72B0", "#DD8452", "#6B6B6B"

# The width of every figure, in inches. paper/pdf-template.typ sets
# `image(width: 100%)`, so the PDF scales each figure to the text block: A4 less 2.2 cm
# margins each side = 470.56 pt = 6.536 in. Authoring at that width makes the scale
# factor exactly 1, so text renders at the size it is set in and every figure matches
# every other. A figure authored at another width is silently enlarged or shrunk by the
# layout, which is what made the subtype figure's labels larger than the rest.
# tests/test_figure_width.py fails if any saved figure departs from this.
FIG_WIDTH_IN = 6.536

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
        # Not "tight": trimming makes the saved width differ from FIG_WIDTH_IN, which
        # would reintroduce per-figure scaling and leave nothing to assert against.
        "savefig.bbox": "standard",
        "figure.constrained_layout.use": True,
    }
)


def composition_figure(
    geo: pd.DataFrame, comp: pd.DataFrame, tcga: pd.DataFrame, out: Path, seed: int
) -> Path:
    """a: CNR1 vs nervous-system score in non-tumour tissue; b: raw vs adjusted estimates;
    c: CNR2 vs B-cell score in TCGA."""
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(FIG_WIDTH_IN, 2.9))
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
    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, 3.0))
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
    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, 0.55 * len(rows) + 1.0))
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


def robustness_figure(rob: pd.DataFrame, pc: pd.DataFrame, criteria: dict, out: Path) -> Path:
    """Top: composition-adjusted CNR1 change with 95% CI for every variant, per cohort and
    pooled (baseline highlighted; shaded band = criterion (a) margin in its cohorts).
    Bottom: positive-control genes, raw vs adjusted change, per cohort."""
    cohorts = [c for c in dict.fromkeys(rob["cohort"]) if c != "pooled"]
    cols = [*cohorts, "pooled"]
    variants = list(dict.fromkeys(rob["variant"]))
    fam = rob.drop_duplicates("variant").set_index("variant")["family"]
    fig = plt.figure(figsize=(FIG_WIDTH_IN, 6.2))
    gs = fig.add_gridspec(2, len(cols), height_ratios=[3.2, 1.3])
    ys = np.arange(len(variants))[::-1]
    margin = criteria["margin_log2"]
    # Criterion cohorts and the pooled column share one x-axis so their estimates can be
    # compared by eye; any other cohort keeps its own scale and says so in its title.
    shared = [*criteria["cohorts"], "pooled"]
    ran = rob[rob["cohort"].isin(shared) & (rob["status"] == "ran")]
    lo = min(ran["ci_low"].min(), -margin)
    hi = max(ran["ci_high"].max(), margin)
    pad = 0.05 * (hi - lo)
    shared_xlim = (lo - pad, hi + pad)
    for j, c in enumerate(cols):
        ax = fig.add_subplot(gs[0, j])
        r = rob[rob["cohort"] == c].set_index("variant")
        if c in criteria["cohorts"]:
            ax.axvspan(-margin, margin, color=GREY, alpha=0.12, lw=0)
        for y, v in zip(ys, variants, strict=True):
            if v not in r.index or r.loc[v, "status"] != "ran":
                ax.text(0, y, "skipped", fontsize=6, color=GREY, ha="center", va="center")
                continue
            col, ms = (ORANGE, 5.5) if v == "baseline" else (BLUE, 3.5)
            ax.plot([r.loc[v, "ci_low"], r.loc[v, "ci_high"]], [y, y], c=col, lw=1)
            ax.plot(r.loc[v, "coef"], y, "D" if c == "pooled" else "o", c=col, ms=ms)
        for k in range(1, len(variants)):  # rule between variant families
            if fam[variants[k]] != fam[variants[k - 1]]:
                ax.axhline(ys[k] + 0.5, c=GREY, lw=0.4)
        ax.axvline(0, c=GREY, lw=0.8, ls="--")
        ax.set_ylim(-0.7, len(variants) - 0.3)
        ax.set_yticks(ys, variants if j == 0 else [], fontsize=7)
        if c in shared:
            ax.set_xlim(*shared_xlim)
        title = "Pooled\n(fixed effect)" if c == "pooled" else c
        if c not in shared:
            title += "\n(own scale)"
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("Adjusted change\n(log2)", fontsize=7)
        ax.tick_params(axis="x", labelsize=7)

    genes = list(dict.fromkeys(pc["gene"]))
    gy = np.arange(len(genes))[::-1]
    for j, c in enumerate(cohorts):
        ax = fig.add_subplot(gs[1, j])
        p = pc[pc["cohort"] == c].set_index("gene")
        for y, g in zip(gy, genes, strict=True):
            if not p.loc[g, "on_platform"]:
                ax.text(0, y, "not on platform", fontsize=6, color=GREY, ha="center")
                continue
            for lab, face, dy in (("raw", "white", 0.17), ("adjusted", BLUE, -0.17)):
                lo, hi = p.loc[g, f"{lab}_ci_low"], p.loc[g, f"{lab}_ci_high"]
                ax.plot([lo, hi], [y + dy, y + dy], c=BLUE, lw=1)
                ax.plot(p.loc[g, f"{lab}_coef"], y + dy, "o", c=BLUE, mfc=face, ms=4)
        ax.axvline(0, c=GREY, lw=0.8, ls="--")
        labels = [f"{g} ({p.loc[g, 'expected']})" for g in genes]
        ax.set_yticks(gy, labels if j == 0 else [], fontsize=7)
        ax.set_title(f"Positive controls\n{c}", fontsize=8)
        ax.set_xlabel("Tumour − normal\n(log2)", fontsize=7)
        ax.tick_params(axis="x", labelsize=7)
    key = fig.add_subplot(gs[1, len(cols) - 1])
    key.axis("off")
    handles = [
        plt.Line2D([], [], c=ORANGE, marker="o", ms=5.5, label="baseline panels"),
        plt.Line2D([], [], c=BLUE, marker="o", ms=3.5, label="variant"),
        plt.Line2D([], [], c=BLUE, marker="o", mfc="white", ms=4, label="control: raw"),
        plt.Line2D([], [], c=BLUE, marker="o", ms=4, label="control: adjusted"),
        plt.Rectangle((0, 0), 1, 1, color=GREY, alpha=0.12, label=f"±{margin} log2 (a)"),
    ]
    key.legend(handles=handles, frameon=False, fontsize=7, loc="center left")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    return out
