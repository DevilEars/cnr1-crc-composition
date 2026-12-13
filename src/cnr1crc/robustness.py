"""Robustness of the composition-adjusted change (analysis C).

Panel-set and method variants, positive-control genes, null calibration with random gene
sets matched on expression, and the pre-specified criteria. Configured in config.yaml
(`robustness`); every function works on one cohort's full gene matrix (samples x genes
plus `group` and `pair_id`) and returns plain rows or tables.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from cnr1crc import models, scores

NONTUMOUR = ["normal", "mucosa"]
META = ["group", "pair_id"]


# ---------- panel-set variants ----------


def build_panel_set(spec: dict, baseline: dict[str, list[str]]) -> dict[str, list[str]]:
    """A named panel set: its own `panels`, or `extends: baseline` with panels `split`
    into several (in place) and panels `add`ed at the end."""
    if "panels" in spec:
        return {k: list(v) for k, v in spec["panels"].items()}
    if spec.get("extends") != "baseline":
        raise ValueError(f"a panel set needs `panels` or `extends: baseline`: {spec}")
    out: dict[str, list[str]] = {}
    split = spec.get("split", {})
    for name, genes in baseline.items():
        if name in split:
            out.update({k: list(v) for k, v in split[name].items()})
        else:
            out[name] = list(genes)
    out.update({k: list(v) for k, v in spec.get("add", {}).items()})
    return out


def panel_variants(baseline: dict[str, list[str]], rcfg: dict) -> list[dict]:
    """Every variant as {variant, family, panels, method}, baseline first: named panel
    sets, leave-one-panel-out, leave-one-gene-out (panels of 2 or more genes), then the
    methods applied to the baseline panels."""
    base = {k: list(v) for k, v in baseline.items()}
    out = [{"variant": "baseline", "family": "baseline", "panels": base}]
    for name, spec in rcfg.get("panel_sets", {}).items():
        out.append({"variant": name, "family": "panel_set", "panels": build_panel_set(spec, base)})
    if rcfg.get("leave_one_panel_out"):
        for p in base:
            panels = {k: v for k, v in base.items() if k != p}
            out.append(
                {"variant": f"without {p}", "family": "leave_one_panel_out", "panels": panels}
            )
    if rcfg.get("leave_one_gene_out"):
        for p, genes in base.items():
            if len(genes) < 2:
                continue
            for g in genes:
                panels = {**base, p: [x for x in genes if x != g]}
                out.append(
                    {
                        "variant": f"{p} without {g}",
                        "family": "leave_one_gene_out",
                        "panels": panels,
                    }
                )
    for m in rcfg.get("methods", []):
        if m not in ("pc1", "rlm"):
            raise ValueError(f"unknown robustness method {m!r}")
        out.append({"variant": m, "family": "method", "panels": base, "method": m})
    return out


def intersect_panels(
    panels: dict[str, list[str]], available: set[str], min_genes: int
) -> tuple[dict[str, list[str]], dict[str, list[str]], list[str]]:
    """Restrict each panel to the genes on the platform.

    Returns (kept panels, dropped genes per panel, failing panels). A panel fails when it
    keeps fewer than min(min_genes, its configured size) genes: the rule guards against
    genes lost to the platform, not against panels defined small.
    """
    kept, dropped, failing = {}, {}, []
    for name, genes in panels.items():
        on = [g for g in genes if g in available]
        if len(on) < len(genes):
            dropped[name] = [g for g in genes if g not in available]
        if len(on) < min(min_genes, len(genes)):
            failing.append(name)
        kept[name] = on
    return kept, dropped, failing


# ---------- scores and fits ----------


def pc1_score(expr: pd.DataFrame, panels: dict[str, list[str]]) -> pd.DataFrame:
    """Panel score = first principal component of the panel's z-scored genes, signed so
    it correlates positively with the mean score."""
    out = {}
    for name, genes in panels.items():
        x = expr[genes].to_numpy(dtype=float)
        sd = x.std(axis=0, ddof=1)
        if not np.isfinite(x).all() or (sd == 0).any():
            raise ValueError(f"panel {name}: PC1 needs finite, non-constant genes")
        z = (x - x.mean(axis=0)) / sd
        _, _, vt = np.linalg.svd(z, full_matrices=False)
        s = z @ vt[0]
        if np.corrcoef(s, x.mean(axis=1))[0, 1] < 0:
            s = -s
        out[name] = s
    return pd.DataFrame(out, index=expr.index)


def _with_scores(expr: pd.DataFrame, gene: str, panel_scores: pd.DataFrame):
    d = expr[[*META, gene]].copy()
    cols = [f"score_{name}" for name in panel_scores.columns]
    d[cols] = panel_scores.to_numpy()
    return d, cols


def adjusted_change(
    expr: pd.DataFrame,
    gene: str,
    panels: dict[str, list[str]],
    score: str = "mean",
    method: str = "ols",
) -> dict:
    """Composition-adjusted paired change in `gene` and the composition R^2 in
    non-tumour tissue (always OLS), for one panel set, score type and regression method."""
    sc = scores.mean_score(expr, panels) if score == "mean" else pc1_score(expr, panels)
    d, cols = _with_scores(expr, gene, sc)
    comp = models.composition_models(d, gene, cols).set_index("model")
    if method == "ols":
        res = {
            k: comp.loc["paired_adjusted", k] for k in ("n", "coef", "se", "ci_low", "ci_high", "p")
        }
    else:
        res = models.paired_adjusted_rlm(d, gene, cols)
        res.pop("model")
    return {**res, "nontumour_r2": comp.loc["nontumour_r2", "coef"]}


def variant_rows(
    expr: pd.DataFrame, cid: str, baseline: dict[str, list[str]], rcfg: dict, gene: str
) -> list[dict]:
    """One row per variant for one cohort: genes per panel, dropped genes, and the
    adjusted estimate, or the reason the variant was skipped."""
    available = set(expr.columns) - set(META)
    rows = []
    for v in panel_variants(baseline, rcfg):
        kept, dropped, failing = intersect_panels(
            v["panels"], available, rcfg["min_genes_per_panel"]
        )
        row = {
            "cohort": cid,
            "variant": v["variant"],
            "family": v["family"],
            "panels": ", ".join(kept),
            "n_genes": "; ".join(f"{k}: {len(g)}" for k, g in kept.items()),
            "dropped_genes": "; ".join(f"{k}: {' '.join(g)}" for k, g in dropped.items()),
        }
        if failing:
            reason = "too few genes on platform: " + ", ".join(failing)
            rows.append({**row, "status": "skipped", "skip_reason": reason})
            continue
        m = v.get("method")
        res = adjusted_change(
            expr,
            gene,
            kept,
            score="pc1" if m == "pc1" else "mean",
            method="rlm" if m == "rlm" else "ols",
        )
        rows.append({**row, "status": "ran", **res})
    return rows


def pool_variants(rows: pd.DataFrame) -> pd.DataFrame:
    """Fixed-effect pooled estimate per variant across the cohorts where it ran."""
    ran = rows[rows["status"] == "ran"]
    out = []
    for (variant, family), g in ran.groupby(["variant", "family"], sort=False):
        p = models.fixed_effect_pool(g["coef"], g["se"])
        p.pop("q_contrib")
        out.append(
            {
                "cohort": "pooled",
                "variant": variant,
                "family": family,
                "panels": g["panels"].iloc[0],
                "status": "ran",
                "pooled_cohorts": " ".join(g["cohort"]),
                "n": int(g["n"].sum()),
                **p,
            }
        )
    return pd.DataFrame(out)


# ---------- positive controls ----------


def positive_control_rows(
    expr: pd.DataFrame, cid: str, baseline: dict[str, list[str]], controls: dict
) -> list[dict]:
    """Raw and baseline-adjusted paired change for each positive-control gene. A change is
    `*_kept` when its 95% CI excludes 0 in the expected direction."""
    sc = scores.mean_score(expr, baseline)
    rows = []
    for direction in ("up", "down"):
        for g in controls[direction]:
            row = {"cohort": cid, "gene": g, "expected": direction, "on_platform": g in expr}
            if g in expr:
                d, cols = _with_scores(expr, g, sc)
                c = models.composition_models(d, g, cols).set_index("model")
                for m, lab in (("paired_raw", "raw"), ("paired_adjusted", "adjusted")):
                    for k in ("n", "coef", "se", "ci_low", "ci_high", "p"):
                        row[f"{lab}_{k}"] = c.loc[m, k]
                    lo, hi = row[f"{lab}_ci_low"], row[f"{lab}_ci_high"]
                    row[f"{lab}_kept"] = bool(lo > 0) if direction == "up" else bool(hi < 0)
            rows.append(row)
    return rows


# ---------- null calibration ----------


def expression_bins(means: pd.Series, n_bins: int) -> pd.Series:
    """Quantile bin (0 = lowest) of each gene's mean expression; ties broken by order."""
    return pd.Series(
        pd.qcut(means.rank(method="first"), n_bins, labels=False), index=means.index
    ).astype(int)


def matched_random_sets(
    bins: pd.Series,
    panels: dict[str, list[str]],
    exclude: set[str],
    n_sets: int,
    rng: np.random.Generator,
) -> list[dict[str, list[str]]]:
    """Random fake panels: each panel gene is replaced by a gene from its own expression
    bin, never an excluded gene and never one already used in the same set."""
    pool = bins.drop(index=[g for g in exclude if g in bins.index])
    by_bin = {b: g.index.to_numpy() for b, g in pool.groupby(pool)}
    need = sum(len(v) for v in panels.values())
    for g in (g for v in panels.values() for g in v):
        if len(by_bin.get(bins[g], [])) <= need:
            raise ValueError(f"expression bin of {g} has too few genes to sample from")
    sets = []
    for _ in range(n_sets):
        used: set[str] = set()
        fake = {}
        for name, genes in panels.items():
            picks = []
            for g in genes:
                cand = by_bin[bins[g]]
                while (x := cand[rng.integers(len(cand))]) in used:
                    pass
                used.add(x)
                picks.append(x)
            fake[name] = picks
        sets.append(fake)
    return sets


def composition_fit(
    y_nt: np.ndarray, s_nt: np.ndarray, dy: np.ndarray, ds: np.ndarray
) -> tuple[float, float, float]:
    """Fast OLS of the two composition models: (non-tumour R^2, adjusted paired change,
    its standard error). Same models as `models.composition_models`."""
    x = np.column_stack([np.ones(len(y_nt)), s_nt])
    b, *_ = np.linalg.lstsq(x, y_nt, rcond=None)
    r = y_nt - x @ b
    r2 = 1 - (r @ r) / ((y_nt - y_nt.mean()) @ (y_nt - y_nt.mean()))
    x = np.column_stack([np.ones(len(dy)), ds])
    b, *_ = np.linalg.lstsq(x, dy, rcond=None)
    r = dy - x @ b
    s2 = (r @ r) / (len(dy) - x.shape[1])
    se = np.sqrt(s2 * np.linalg.inv(x.T @ x)[0, 0])
    return float(r2), float(b[0]), float(se)


def null_calibration(
    expr: pd.DataFrame,
    cid: str,
    baseline: dict[str, list[str]],
    gene: str,
    n_sets: int,
    n_bins: int,
    seed: int,
) -> tuple[dict, pd.DataFrame]:
    """Adjusted change in `gene` and its non-tumour composition R^2 with matched random
    gene sets in place of the baseline panels. Returns (summary row, null draws)."""
    genes = [c for c in expr.columns if c not in META]
    x = expr[genes]
    eligible = x.columns[(x.notna().all() & (x.std() > 0)).to_numpy()]
    bins = expression_bins(x[eligible].mean(), n_bins)
    exclude = {gene} | {g for gs in baseline.values() for g in gs}
    sets = matched_random_sets(bins, baseline, exclude, n_sets, np.random.default_rng(seed))

    cols = list(dict.fromkeys([gene, *bins.index, *exclude]))
    pos = {g: i for i, g in enumerate(cols)}
    nt = expr.loc[expr["group"].isin(NONTUMOUR), cols].to_numpy(dtype=float)
    t, n = models.pair_tables(expr, cols)
    d = (t - n).to_numpy(dtype=float)
    y_nt, dy = nt[:, pos[gene]], d[:, pos[gene]]

    def fit(panels):
        idx = [[pos[g] for g in genes] for genes in panels.values()]
        s_nt = np.column_stack([nt[:, i].mean(axis=1) for i in idx])
        ds = np.column_stack([d[:, i].mean(axis=1) for i in idx])
        return composition_fit(y_nt, s_nt, dy, ds)

    real_r2, real_adj, _ = fit(baseline)
    draws = pd.DataFrame([fit(s) for s in sets], columns=["nontumour_r2", "coef", "se"])
    q = draws.quantile([0.025, 0.5, 0.975])
    summary = {
        "cohort": cid,
        "n_sets": n_sets,
        "n_genes_eligible": len(bins),
        "real_nontumour_r2": real_r2,
        "null_r2_p2_5": q.loc[0.025, "nontumour_r2"],
        "null_r2_median": q.loc[0.5, "nontumour_r2"],
        "null_r2_p97_5": q.loc[0.975, "nontumour_r2"],
        "real_r2_percentile": 100 * (draws["nontumour_r2"] < real_r2).mean(),
        "real_adjusted": real_adj,
        "null_adjusted_p2_5": q.loc[0.025, "coef"],
        "null_adjusted_median": q.loc[0.5, "coef"],
        "null_adjusted_p97_5": q.loc[0.975, "coef"],
        "real_adjusted_percentile": 100 * (draws["coef"] < real_adj).mean(),
    }
    return summary, draws


# ---------- pre-specified criteria ----------


def evaluate_criteria(rob: pd.DataFrame, pc: pd.DataFrame, crit: dict) -> dict:
    """Criteria (a), (b), (c) from config.yaml; skipped variants are not evaluated."""
    ran = rob[rob["status"] == "ran"]
    a = ran[ran["cohort"].isin(crit["cohorts"])]
    a_fail = a[(a["coef"].abs() > crit["margin_log2"]) | ~a["ci_includes_0"].astype(bool)]
    b = ran[ran["cohort"] == "pooled"]
    b_fail = b[~b["ci_includes_0"].astype(bool)]
    c = pc[(pc["cohort"] == crit["control_cohort"]) & pc["on_platform"]]
    kept = int(c["adjusted_kept"].sum())
    return {
        "a_met": a_fail.empty,
        "a_n_variants": len(a),
        "a_n_fail": len(a_fail),
        "a_fail_variants": "; ".join(a_fail["cohort"] + " " + a_fail["variant"]),
        "a_max_abs": float(a["coef"].abs().max()),
        "b_met": b_fail.empty,
        "b_n_variants": len(b),
        "b_n_fail": len(b_fail),
        "b_fail_variants": "; ".join(b_fail["variant"]),
        "c_met": kept >= crit["min_controls_kept"],
        "c_n_kept": kept,
        "c_n_controls": len(c),
    }


def run(cfg: dict, frames: dict[str, pd.DataFrame], gene: str = "CNR1"):
    """All robustness analyses. Returns (variants table, positive controls table, null
    summary table, criteria)."""
    rcfg, baseline = cfg["robustness"], cfg["panels"]["array"]
    rows, pc_rows, null_rows = [], [], []
    for cid, expr in frames.items():
        rows += variant_rows(expr, cid, baseline, rcfg, gene)
        pc_rows += positive_control_rows(expr, cid, baseline, rcfg["positive_controls"])
        ns = rcfg["null_sets"]
        summary, _ = null_calibration(
            expr, cid, baseline, gene, ns["n_sets"], ns["expression_bins"], cfg["seed"]
        )
        null_rows.append(summary)
    rob = pd.DataFrame(rows)
    rob = pd.concat([rob, pool_variants(rob)], ignore_index=True)
    ran = rob["status"] == "ran"
    rob["ci_includes_0"] = pd.Series(pd.NA, index=rob.index, dtype="boolean")
    rob.loc[ran, "ci_includes_0"] = (rob.loc[ran, "ci_low"] <= 0) & (rob.loc[ran, "ci_high"] >= 0)
    pc = pd.DataFrame(pc_rows)
    return rob, pc, pd.DataFrame(null_rows), evaluate_criteria(rob, pc, rcfg["criteria"])


def numbers(
    rob: pd.DataFrame, pc: pd.DataFrame, null: pd.DataFrame, crit: dict, rcfg: dict
) -> dict:
    """Keys for results/numbers.json (prefixes robust., posctrl., null.)."""
    out: dict = {}
    for cid, g in rob.groupby("cohort", sort=False):
        r = g[g["status"] == "ran"]
        p = f"robust.{cid}"
        out[f"{p}.n_variants"] = len(g)
        out[f"{p}.n_run"] = len(r)
        out[f"{p}.n_skipped"] = int((g["status"] == "skipped").sum())
        out[f"{p}.adj_min"] = float(r["coef"].min())
        out[f"{p}.adj_max"] = float(r["coef"].max())
        out[f"{p}.n_ci_includes_0"] = int(r["ci_includes_0"].sum())
    c = rcfg["criteria"]
    out["robust.criteria.cohorts"] = " and ".join(c["cohorts"])
    out["robust.criteria.margin_log2"] = c["margin_log2"]
    out["robust.criteria.control_cohort"] = c["control_cohort"]
    out["robust.criteria.min_controls_kept"] = c["min_controls_kept"]
    for k in ("a", "b", "c"):
        out[f"robust.criterion_{k}.met"] = "met" if crit[f"{k}_met"] else "not met"
    for k in ("a_n_variants", "a_n_fail", "a_max_abs", "b_n_variants", "b_n_fail"):
        out[f"robust.criterion_{k[0]}.{k[2:]}"] = crit[k]
    out["robust.criterion_a.fail_variants"] = crit["a_fail_variants"] or "none"
    out["robust.criterion_b.fail_variants"] = crit["b_fail_variants"] or "none"
    out["robust.criterion_c.n_kept"] = crit["c_n_kept"]

    # Descriptive (not a criterion): variants with and without the focus panel
    focus = rcfg["focus_panel"]
    out["robust.focus_panel"] = focus
    ran = rob[rob["status"] == "ran"].copy()
    ran["has_focus"] = ran["panels"].str.split(", ").apply(lambda ps: focus in ps)
    ran["fails"] = (ran["coef"].abs() > c["margin_log2"]) | ~ran["ci_includes_0"].astype(bool)
    in_a = ran[ran["cohort"].isin(c["cohorts"])]
    for key, sub in (("a", in_a), ("b", ran[ran["cohort"] == "pooled"])):
        k = sub if key == "a" else sub.assign(fails=~sub["ci_includes_0"].astype(bool))
        p = f"robust.criterion_{key}"
        out[f"{p}.n_fail_focus_absent"] = int((k["fails"] & ~k["has_focus"]).sum())
        out[f"{p}.n_fail_focus_present"] = int((k["fails"] & k["has_focus"]).sum())
        out[f"{p}.n_variants_focus_present"] = int(k["has_focus"].sum())
        out[f"{p}.n_variants_focus_absent"] = int((~k["has_focus"]).sum())
    present = in_a[in_a["has_focus"]]
    out["robust.focus_present.adj_min"] = float(present["coef"].min())
    out["robust.focus_present.adj_max"] = float(present["coef"].max())
    out["robust.focus_present.n_ci_includes_0"] = int(present["ci_includes_0"].sum())
    for row in ran[~ran["has_focus"]].itertuples():
        slug = row.variant.replace(" ", "_")
        for k in ("coef", "ci_low", "ci_high"):
            out[f"robust.{row.cohort}.{slug}.{k}"] = getattr(row, k)
    out["robust.criterion_c.n_controls"] = crit["c_n_controls"]
    for _, row in pc[pc["on_platform"]].iterrows():
        for lab in ("raw", "adjusted"):
            for k in ("coef", "ci_low", "ci_high"):
                out[f"posctrl.{row['cohort']}.{row['gene']}.{lab}.{k}"] = row[f"{lab}_{k}"]
    for _, row in null.iterrows():
        for k, v in row.items():
            if k != "cohort":
                out[f"null.{row['cohort']}.{k}"] = v
    return out
