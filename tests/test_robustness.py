"""Robustness analyses (analysis C) checked on simulated data with known answers."""

import numpy as np
import pandas as pd
import pytest

from cnr1crc import models, robustness

BASE = {"A": ["a1", "a2", "a3"], "B": ["b1", "b2"], "C": ["c1"]}


def _cohort(n=80, effect=0.0, seed=0, n_background=300):
    """Paired cohort with a full gene matrix. Cell abundances A, B drive their marker genes;
    CNR1 = 1 + 0.9 * A + effect * tumour; tumours lose A. Background genes span a range of
    mean expression."""
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        for group, a_mean in (("normal", 5.0), ("tumour", 3.5)):
            a, b = rng.normal(a_mean, 0.6), rng.normal(6, 0.5)
            row = {"group": group, "pair_id": f"p{i}"}
            row.update({g: a + rng.normal(0, 0.3) for g in ("a1", "a2", "a3")})
            row.update({g: b + rng.normal(0, 0.3) for g in ("b1", "b2")})
            row["c1"] = rng.normal(8, 0.4)
            row["CNR1"] = 1 + 0.9 * a + (effect if group == "tumour" else 0) + rng.normal(0, 0.2)
            row.update({f"bg{k}": rng.normal(k / 30, 0.5) for k in range(n_background)})
            rows.append(row)
    return pd.DataFrame(rows)


def test_pc1_score_is_signed_to_follow_the_mean():
    rng = np.random.default_rng(1)
    f = rng.normal(size=200)
    expr = pd.DataFrame({f"g{i}": w * f + rng.normal(0, 0.3, 200) for i, w in enumerate((1, 2, 3))})
    for flip in (1, -1):  # the SVD sign is arbitrary; the score's sign must not be
        s = robustness.pc1_score(flip * expr if flip == 1 else expr, {"p": ["g0", "g1", "g2"]})["p"]
        assert np.corrcoef(s, expr.mean(axis=1))[0, 1] > 0.95
        assert np.corrcoef(s, f)[0, 1] > 0.95
    # one gene loading against the others: still positive with the mean of the panel
    expr["g3"] = -0.5 * f + rng.normal(0, 0.3, 200)
    s = robustness.pc1_score(expr, {"p": ["g0", "g1", "g2", "g3"]})["p"]
    assert np.corrcoef(s, expr[["g0", "g1", "g2", "g3"]].mean(axis=1))[0, 1] > 0


def test_leave_one_out_enumeration():
    rcfg = {"leave_one_panel_out": True, "leave_one_gene_out": True, "methods": ["pc1", "rlm"]}
    v = {x["variant"]: x for x in robustness.panel_variants(BASE, rcfg)}
    assert list(v)[0] == "baseline" and v["baseline"]["panels"] == BASE
    lopo = [k for k, x in v.items() if x["family"] == "leave_one_panel_out"]
    assert lopo == ["without A", "without B", "without C"]
    assert v["without B"]["panels"] == {"A": BASE["A"], "C": ["c1"]}
    logo = [k for k, x in v.items() if x["family"] == "leave_one_gene_out"]
    # 3 + 2 genes; the 1-gene panel C has no leave-one-gene-out variant
    assert logo == [
        "A without a1",
        "A without a2",
        "A without a3",
        "B without b1",
        "B without b2",
    ]
    assert v["A without a2"]["panels"] == {"A": ["a1", "a3"], "B": BASE["B"], "C": ["c1"]}
    assert [k for k, x in v.items() if x["family"] == "method"] == ["pc1", "rlm"]
    assert len(v) == 1 + 3 + 5 + 2


def test_panel_set_split_and_add():
    spec = {
        "extends": "baseline",
        "split": {"B": {"B1": ["b1"], "B2": ["b2"]}},
        "add": {"D": ["d"]},
    }
    out = robustness.build_panel_set(spec, BASE)
    assert list(out) == ["A", "B1", "B2", "C", "D"]
    assert out["B2"] == ["b2"] and out["D"] == ["d"]


def test_platform_intersection_and_minimum_gene_rule():
    panels = {
        "five_lose3": ["g1", "g2", "g3", "g4", "g5"],
        "four_lose1": ["h1", "h2", "h3", "h4"],
        "two_keep2": ["e1", "e2"],
        "two_lose1": ["f1", "f2"],
    }
    available = {"g1", "g2", "h1", "h2", "h3", "e1", "e2", "f1"}
    kept, dropped, failing = robustness.intersect_panels(panels, available, min_genes=3)
    assert kept["five_lose3"] == ["g1", "g2"] and kept["four_lose1"] == ["h1", "h2", "h3"]
    assert dropped == {"five_lose3": ["g3", "g4", "g5"], "four_lose1": ["h4"], "two_lose1": ["f2"]}
    # below min(3, configured size): 2 of 5 fails, 3 of 4 passes, 2 of 2 passes, 1 of 2 fails
    assert failing == ["five_lose3", "two_lose1"]


def test_variant_skipped_and_recorded_when_platform_lacks_genes():
    expr = _cohort(n=30).drop(columns=["a2", "a3"])  # panel A keeps 1 of 3 genes
    rcfg = {"min_genes_per_panel": 3, "panel_sets": {}, "methods": []}
    rows = robustness.variant_rows(expr, "X", {"A": BASE["A"], "B": BASE["B"]}, rcfg, "CNR1")
    assert len(rows) == 1 and rows[0]["status"] == "skipped"
    assert rows[0]["dropped_genes"] == "A: a2 a3" and "A" in rows[0]["skip_reason"]


def test_matched_random_sets_respect_bins_exclusions_and_seed():
    rng = np.random.default_rng(2)
    means = pd.Series(rng.normal(6, 2, 500), index=[f"g{i}" for i in range(500)])
    bins = robustness.expression_bins(means, 10)
    assert bins.value_counts().tolist() == [50] * 10
    panels = {"P": ["g1", "g2", "g3"], "Q": ["g4", "g5"]}
    exclude = {"g1", "g2", "g3", "g4", "g5", "g6"}
    sets = robustness.matched_random_sets(bins, panels, exclude, 200, np.random.default_rng(7))
    assert len(sets) == 200
    for s in sets:
        drawn = s["P"] + s["Q"]
        assert len(set(drawn)) == 5 and not set(drawn) & exclude
        assert [bins[g] for g in drawn] == [bins[g] for g in panels["P"] + panels["Q"]]
    again = robustness.matched_random_sets(bins, panels, exclude, 200, np.random.default_rng(7))
    assert sets == again
    assert len({tuple(s["P"]) for s in sets}) > 150  # varied draws


def test_fast_composition_fit_matches_statsmodels():
    df = _cohort(n=60, effect=-0.4)
    df["sA"], df["sB"] = df[BASE["A"]].mean(axis=1), df[BASE["B"]].mean(axis=1)
    c = models.composition_models(df, "CNR1", ["sA", "sB"]).set_index("model")
    nt = df[df["group"] == "normal"]
    t, n = models.pair_tables(df, ["CNR1", "sA", "sB"])
    d = t - n
    r2, coef, se = robustness.composition_fit(
        nt["CNR1"].to_numpy(),
        nt[["sA", "sB"]].to_numpy(),
        d["CNR1"].to_numpy(),
        d[["sA", "sB"]].to_numpy(),
    )
    assert r2 == pytest.approx(c.loc["nontumour_r2", "coef"])
    assert coef == pytest.approx(c.loc["paired_adjusted", "coef"])
    assert se == pytest.approx(c.loc["paired_adjusted", "se"])


def test_null_calibration_ranks_true_panels_and_recovers_their_adjustment():
    df = _cohort(n=60, effect=0.0, n_background=150)
    summary, draws = robustness.null_calibration(df, "X", {"A": BASE["A"]}, "CNR1", 200, 5, 3)
    assert len(draws) == 200
    assert summary["real_r2_percentile"] == 100.0  # the true panel beats every random set
    df["sA"] = df[BASE["A"]].mean(axis=1)
    c = models.composition_models(df, "CNR1", ["sA"]).set_index("model")
    assert summary["real_adjusted"] == pytest.approx(c.loc["paired_adjusted", "coef"])
    assert summary["real_nontumour_r2"] == pytest.approx(c.loc["nontumour_r2", "coef"])
    # random sets leave the composition drop (raw about -1.35); the true panel removes most
    assert summary["null_adjusted_median"] < -1.0
    assert abs(summary["real_adjusted"]) < 0.25 * abs(summary["null_adjusted_median"])


def test_rlm_resists_outlying_pairs():
    df = _cohort(n=80, effect=-0.5, seed=4)
    df["sA"] = df[BASE["A"]].mean(axis=1)
    bad = df["pair_id"].isin([f"p{i}" for i in range(6)]) & (df["group"] == "tumour")
    df.loc[bad, "CNR1"] += 4  # six gross outliers
    ols = models.composition_models(df, "CNR1", ["sA"]).set_index("model").loc["paired_adjusted"]
    rlm = models.paired_adjusted_rlm(df, "CNR1", ["sA"])
    assert abs(rlm["coef"] - (-0.5)) < 0.1
    assert abs(ols["coef"] - (-0.5)) > 0.2


def test_criteria_evaluation_known_answer():
    rob = pd.DataFrame(
        {
            "cohort": ["C1", "C1", "C2", "C3", "pooled", "pooled"],
            "variant": ["base", "v", "base", "base", "base", "v"],
            "status": ["ran"] * 6,
            "coef": [0.1, -0.35, 0.05, -2.0, 0.02, -0.3],
            "ci_includes_0": [True, True, True, False, True, False],
        }
    )
    pc = pd.DataFrame(
        {
            "cohort": ["C1"] * 6,
            "on_platform": [True] * 6,
            "adjusted_kept": [True, True, True, True, False, True],
        }
    )
    crit = {
        "cohorts": ["C1", "C2"],
        "margin_log2": 0.3,
        "control_cohort": "C1",
        "min_controls_kept": 5,
    }
    r = robustness.evaluate_criteria(rob, pc, crit)
    assert not r["a_met"] and r["a_n_fail"] == 1 and r["a_fail_variants"] == "C1 v"  # C3 not in (a)
    assert not r["b_met"] and r["b_fail_variants"] == "v"
    assert r["c_met"] and r["c_n_kept"] == 5


# ---------- known answers for the adjustment itself ----------

SD_A, DROP, BETA = 0.6, 1.5, 0.9  # abundance SD per sample, tumour loss of A, CNR1 slope


def _raw_drop(df):
    t, n = models.pair_tables(df, ["CNR1"])
    return float((t - n)["CNR1"].mean())


def _measured_cohort(n, marker_sd, seed):
    """CNR1 = 1 + BETA * A + noise; tumours lose DROP of A; no tumour-intrinsic change (0).
    Three marker genes measure A with independent error of SD `marker_sd`."""
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        for group, a_mean in (("normal", 5.0), ("tumour", 5.0 - DROP)):
            a = rng.normal(a_mean, SD_A)
            row = {"group": group, "pair_id": f"p{i}", "CNR1": 1 + BETA * a + rng.normal(0, 0.2)}
            row.update({g: a + rng.normal(0, marker_sd) for g in BASE["A"]})
            rows.append(row)
    return pd.DataFrame(rows)


def test_noise_free_markers_recover_true_change_of_zero():
    df = _measured_cohort(n=2000, marker_sd=0.0, seed=11)
    r = robustness.adjusted_change(df, "CNR1", {"A": BASE["A"]})
    assert _raw_drop(df) == pytest.approx(-BETA * DROP, abs=0.05)
    assert abs(r["coef"]) < 0.05  # true tumour-intrinsic change is 0
    assert r["ci_low"] < 0 < r["ci_high"]


def test_noisy_markers_under_correct_by_the_reliability_attenuation():
    """With score error, the difference-model slope is attenuated by the reliability
    lambda = var(dA) / (var(dA) + var(d error)), so the adjusted change keeps a fraction
    (1 - lambda) of the raw drop."""
    marker_sd = 0.6
    df = _measured_cohort(n=2000, marker_sd=marker_sd, seed=12)
    var_da = 2 * SD_A**2
    var_de = 2 * marker_sd**2 / len(BASE["A"])  # error of a 3-gene mean, in both samples
    lam = var_da / (var_da + var_de)  # = 0.75
    expected = -BETA * DROP * (1 - lam)  # = -0.3375
    r = robustness.adjusted_change(df, "CNR1", {"A": BASE["A"]})
    assert _raw_drop(df) < r["coef"] < 0  # between the raw drop and the true value
    assert r["coef"] == pytest.approx(expected, abs=0.06)
