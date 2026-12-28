"""Models checked on simulated data with known answers."""

import numpy as np
import pandas as pd
import pytest
import statsmodels.formula.api as smf
from scipy import stats

from cnr1crc import models


def _paired_cohort(n=200, tumour_effect=0.0, seed=0):
    """Simulated cohort: CNR1 = 2 + 0.8*nervous + tumour_effect*is_tumour + noise.
    Tumours have lower nervous-system content than adjacent normal tissue."""
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        for group, ens_mean in (("normal", 5.0), ("tumour", 3.5)):
            ens = rng.normal(ens_mean, 0.6)
            sm, epi = rng.normal(6, 0.5), rng.normal(11, 0.3)
            cnr1 = 2 + 0.8 * ens + (tumour_effect if group == "tumour" else 0) + rng.normal(0, 0.2)
            rows.append(
                {
                    "group": group,
                    "pair_id": f"p{i}",
                    "CNR1": cnr1,
                    "nervous_system": ens,
                    "smooth_muscle": sm,
                    "epithelium": epi,
                }
            )
    for i in range(n // 2):
        ens = rng.normal(3.8, 0.5)
        rows.append(
            {
                "group": "mucosa",
                "pair_id": f"m{i}",
                "CNR1": 2 + 0.8 * ens + rng.normal(0, 0.2),
                "nervous_system": ens,
                "smooth_muscle": rng.normal(6, 0.5),
                "epithelium": rng.normal(11, 0.3),
            }
        )
    return pd.DataFrame(rows)


SCORES = ["smooth_muscle", "nervous_system", "epithelium"]


def test_pure_composition_effect_is_removed_by_adjustment():
    df = _paired_cohort(tumour_effect=0.0)
    c = models.composition_models(df, "CNR1", SCORES).set_index("model")
    assert c.loc["paired_raw", "coef"] < -1.0  # raw drop driven by lost nerve tissue
    assert c.loc["paired_adjusted", "ci_low"] < 0 < c.loc["paired_adjusted", "ci_high"]


def test_true_tumour_effect_survives_adjustment():
    df = _paired_cohort(tumour_effect=-0.5)
    c = models.composition_models(df, "CNR1", SCORES).set_index("model")
    assert abs(c.loc["paired_adjusted", "coef"] - (-0.5)) < 0.1
    assert abs(c.loc["vs_mucosa_adjusted", "coef"] - (-0.5)) < 0.15


def test_paired_tests_detects_shift_and_corrects():
    df = _paired_cohort(tumour_effect=-0.5)
    pt = models.paired_tests(df, ["CNR1", "epithelium"]).set_index("gene")
    assert pt.loc["CNR1", "q_bh"] < 1e-6
    assert pt.loc["CNR1", "pct_pairs_lower_in_tumour"] > 90
    assert (pt["q_bh"] >= pt["p"]).all()


def test_cox_recovers_hazard_direction():
    rng = np.random.default_rng(1)
    n = 800
    x = rng.normal(size=n)
    t = rng.exponential(1 / np.exp(0.5 * x))  # true HR per SD = e^0.5
    df = pd.DataFrame(
        {
            "g": x,
            "os_months": t * 12,
            "os_event": 1.0,
            "age": rng.normal(65, 10, n),
            "stage": rng.integers(1, 5, n),
        }
    )
    r = models.cox_per_sd(df, "g", ["age", "stage"])
    assert r["ci_low"] < np.exp(0.5) < r["ci_high"]


# ---------- fixed-effect pooling ----------


def test_pool_equal_weights_known_answer():
    r = models.fixed_effect_pool([1.0, 2.0, 3.0], [1.0, 1.0, 1.0])
    assert r["coef"] == pytest.approx(2.0)
    assert r["se"] == pytest.approx(1 / np.sqrt(3))
    assert r["ci_low"] == pytest.approx(2.0 - 1.959964 / np.sqrt(3), abs=1e-6)
    assert r["q"] == pytest.approx(2.0) and r["q_df"] == 2
    assert r["q_p"] == pytest.approx(np.exp(-1))  # chi-square(2) survival at 2
    assert r["i2"] == 0.0  # Q equals its df
    assert r["q_contrib"].tolist() == pytest.approx([1.0, 0.0, 1.0])


def test_pool_weights_by_inverse_variance_and_measures_heterogeneity():
    # weights 100 and 25: pooled = (100*0 + 25*1) / 125 = 0.2
    r = models.fixed_effect_pool([0.0, 1.0], [0.1, 0.2])
    assert r["coef"] == pytest.approx(0.2)
    assert r["se"] == pytest.approx(np.sqrt(1 / 125))
    assert r["q"] == pytest.approx(100 * 0.04 + 25 * 0.64)  # = 20
    assert r["i2"] == pytest.approx((20 - 1) / 20)


def test_pool_uses_model_se_from_small_df_study():
    """A 7-observation study has a t-based CI (df = 6); its own SE, not width / 3.92,
    must enter the weights. Answer computed by hand from the fitted SEs."""
    rng = np.random.default_rng(3)
    fits = []
    for n in (200, 150, 7):
        d = pd.DataFrame({"y": 0.3 + rng.normal(0, 1, n)})
        fits.append(smf.ols("y ~ 1", data=d).fit())
    b = np.array([f.params["Intercept"] for f in fits])
    se = np.array([f.bse["Intercept"] for f in fits])
    small = fits[2]
    width = np.diff(small.conf_int().loc["Intercept"].to_numpy())[0]
    assert width / 3.92 == pytest.approx(se[2] * stats.t.ppf(0.975, 6) / 1.96, rel=1e-3)
    assert width / 3.92 > 1.2 * se[2]  # the shortcut would overstate the small study's SE

    r = models.fixed_effect_pool(b, se)
    w = 1 / se**2
    est = (w * b).sum() / w.sum()
    q = (w * (b - est) ** 2).sum()
    assert r["coef"] == pytest.approx(est)
    assert r["se"] == pytest.approx(np.sqrt(1 / w.sum()))
    assert r["q"] == pytest.approx(q)
    assert r["q_p"] == pytest.approx(stats.chi2.sf(q, 2))
    assert r["i2"] == pytest.approx(max(0.0, (q - 2) / q))


def test_pool_recovers_common_effect_on_simulated_studies():
    rng = np.random.default_rng(4)
    se = rng.uniform(0.05, 0.3, 40)
    r = models.fixed_effect_pool(-0.4 + rng.normal(0, se), se)
    assert r["ci_low"] < -0.4 < r["ci_high"]
    assert r["q_df"] == 39 and r["i2"] < 0.3


def test_pool_rejects_bad_input():
    with pytest.raises(ValueError):
        models.fixed_effect_pool([0.1, 0.2], [0.1, 0.0])


@pytest.mark.parametrize("effect", [0.0, -0.5])
def test_normal_calibrated_recovers_tumour_intrinsic_change(effect):
    """Calibrating on normals and predicting tumours recovers the simulated
    tumour-intrinsic change, and its bootstrap CI covers it."""
    df = _paired_cohort(n=1000, tumour_effect=effect, seed=7)
    scores = ["nervous_system", "smooth_muscle", "epithelium"]
    r = models.normal_calibrated(df, "CNR1", scores, n_boot=300, seed=1)
    assert r["n"] == 1000
    assert r["coef"] == pytest.approx(effect, abs=0.03)
    assert r["ci_low"] < effect < r["ci_high"]
    assert r["normal_r2"] > 0.8  # CNR1 is mostly nervous-system content in normals


def test_normal_calibrated_reports_known_extrapolation_shares():
    """Tumour nervous content ~ N(3.5, 0.6), normal ~ N(5, 0.6): the share of pairs
    with lower tumour content is P(Z < 1.5 / (0.6 * sqrt 2)) = 0.962."""
    df = _paired_cohort(n=2000, seed=8)
    r = models.normal_calibrated(df, "CNR1", ["nervous_system"], n_boot=50, seed=1)
    expected = stats.norm.cdf(1.5 / (0.6 * np.sqrt(2)))
    assert r["nervous_system.share_pairs_lower"] == pytest.approx(expected, abs=0.015)


def test_normal_calibrated_outside_range_share_exact():
    """Hand-built cohort: normals span 4 to 6; of four tumours, two lie outside that range."""
    rows = []
    for i, (nn, tt) in enumerate([(4.0, 3.0), (5.0, 5.5), (6.0, 6.5), (5.5, 4.5)]):
        rows.append({"group": "normal", "pair_id": f"p{i}", "nervous_system": nn, "CNR1": nn})
        rows.append({"group": "tumour", "pair_id": f"p{i}", "nervous_system": tt, "CNR1": tt})
    r = models.normal_calibrated(pd.DataFrame(rows), "CNR1", ["nervous_system"], 20, 1)
    assert r["nervous_system.share_tumours_outside_normal_range"] == 0.5
    assert r["nervous_system.share_pairs_lower"] == 0.5
    assert r["coef"] == pytest.approx(0.0, abs=1e-9)  # CNR1 = score exactly: no residual


def _extrapolating_cohort(n, effect, seed):
    """Every tumour's nervous score lies below every normal's (normals 4.5 to 5.5, tumours
    1 to 3), as in the real cohorts; CNR1 = 2 + 0.8 * nervous + effect * tumour + noise."""
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        for group, lo, hi in (("normal", 4.5, 5.5), ("tumour", 1.0, 3.0)):
            ens = rng.uniform(lo, hi)
            cnr1 = 2 + 0.8 * ens + (effect if group == "tumour" else 0) + rng.normal(0, 0.2)
            rows.append({"group": group, "pair_id": f"p{i}", "nervous_system": ens, "CNR1": cnr1})
    return pd.DataFrame(rows)


@pytest.mark.parametrize("effect", [0.0, -0.5])
def test_normal_calibrated_when_every_tumour_is_outside_the_normal_range(effect):
    """With a correct linear model the extrapolated estimate is still unbiased, and its
    bootstrap CI widens to reflect the extrapolation; across 200 simulated cohorts the 95%
    percentile CI covers the true effect in at least 90% of them."""
    r = models.normal_calibrated(
        _extrapolating_cohort(500, effect, 3), "CNR1", ["nervous_system"], n_boot=300, seed=1
    )
    assert r["nervous_system.share_tumours_outside_normal_range"] == 1.0
    assert r["coef"] == pytest.approx(effect, abs=0.1)
    covered = 0
    for s in range(200):
        c = models.normal_calibrated(
            _extrapolating_cohort(60, effect, 100 + s),
            "CNR1",
            ["nervous_system"],
            n_boot=200,
            seed=s,
        )
        covered += c["ci_low"] <= effect <= c["ci_high"]
    assert covered >= 180


# ---------- random-effects pooling and model checks (added after the aiXiv review) ----------


def test_random_effects_equal_se_closed_form():
    # Equal standard errors s: tau^2 = sample variance - s^2, estimate = mean,
    # HKSJ variance = sample variance / k
    b = np.array([0.1, 0.9, -0.4, 0.6])
    s = 0.2
    out = models.random_effects_pool(b, [s] * 4)
    v = b.var(ddof=1)
    assert out["tau2"] == pytest.approx(v - s**2)
    assert out["coef"] == pytest.approx(b.mean())
    assert out["se"] == pytest.approx(np.sqrt(v / 4))
    assert out["hksj_se"] == pytest.approx(np.sqrt(v / 4))
    t = stats.t.ppf(0.975, 3)
    assert out["hksj_ci_high"] - out["hksj_ci_low"] == pytest.approx(2 * t * np.sqrt(v / 4))


def test_random_effects_without_heterogeneity_equals_fixed_effect():
    b, se = [0.20, 0.21, 0.19], [0.3, 0.2, 0.4]
    re = models.random_effects_pool(b, se)
    fe = models.fixed_effect_pool(b, se)
    assert re["tau2"] == 0
    assert re["coef"] == pytest.approx(fe["coef"])
    assert re["se"] == pytest.approx(fe["se"])


def test_random_effects_rejects_one_study():
    with pytest.raises(ValueError):
        models.random_effects_pool([0.1], [0.2])


def _paired_frame(diff_y, x):
    """Tumour and normal rows whose differences are diff_y (gene) and x (one score)."""
    n = len(x)
    ids = [f"p{i}" for i in range(n)]
    normal = pd.DataFrame({"pair_id": ids, "group": "normal", "G": 0.0, "S": 0.0})
    tumour = pd.DataFrame({"pair_id": ids, "group": "tumour", "G": diff_y, "S": x})
    return pd.concat([normal, tumour], ignore_index=True)


def test_checks_flag_nonlinearity_and_unequal_variance():
    rng = np.random.default_rng(7)
    x = rng.uniform(-2, 2, 200)
    linear = models.paired_adjusted_checks(
        _paired_frame(0.5 + x + rng.normal(0, 0.3, 200), x), "G", ["S"]
    )
    assert linear["reset_p"] > 0.05 and linear["bp_p"] > 0.05
    assert linear["hc3_coef"] == pytest.approx(0.5, abs=0.1)
    curved = models.paired_adjusted_checks(
        _paired_frame(x**2 + rng.normal(0, 0.3, 200), x), "G", ["S"]
    )
    assert curved["reset_p"] < 1e-6
    assert linear["white_p"] > 0.05
    # Spread grows with the score: both tests see it
    trend = models.paired_adjusted_checks(
        _paired_frame(x + rng.normal(0, 0.05 + 0.4 * (x + 2), 200), x), "G", ["S"]
    )
    assert trend["bp_p"] < 1e-3 and trend["white_p"] < 1e-3
    # Spread grows in both directions: only White's test, with squared terms, sees it
    sym = models.paired_adjusted_checks(
        _paired_frame(x + rng.normal(0, 0.05 + 0.5 * np.abs(x), 200), x), "G", ["S"]
    )
    assert sym["bp_p"] > 0.05 and sym["white_p"] < 1e-3


# ---------- spline sensitivity and leave-one-out (added after the referee report) ----------


def test_spline_recovers_value_at_zero_where_linear_is_biased():
    rng = np.random.default_rng(11)
    x = rng.uniform(-2, 2, 120)
    # True change at zero composition change is 0.4; the curve biases a straight line
    frame = _paired_frame(0.4 + x**2 + rng.normal(0, 0.2, 120), x)
    lin = models.paired_adjusted_checks(frame, "G", ["S"])
    spl = models.spline_adjusted(frame, "G", ["S"], spline_df=5)
    assert abs(lin["hc3_coef"] - 0.4) > 0.8
    assert spl["coef"] == pytest.approx(0.4, abs=0.1)
    assert spl["ci_low"] < 0.4 < spl["ci_high"]
    # Centred spline: df columns plus the intercept, and a full-rank design
    assert spl["n_params"] == 6


def test_spline_bias_at_zero_is_small_with_five_df():
    # Large sample, so what is left is bias, not noise
    rng = np.random.default_rng(11)
    x = rng.uniform(-2, 2, 5000)
    frame = _paired_frame(0.4 + x**2 + rng.normal(0, 0.2, 5000), x)
    assert models.spline_adjusted(frame, "G", ["S"], spline_df=5)["coef"] == pytest.approx(
        0.4, abs=0.05
    )


def test_spline_agrees_with_linear_on_straight_line():
    rng = np.random.default_rng(12)
    x = rng.uniform(-2, 2, 120)
    frame = _paired_frame(-0.7 + 0.5 * x + rng.normal(0, 0.2, 120), x)
    lin = models.paired_adjusted_checks(frame, "G", ["S"])
    spl = models.spline_adjusted(frame, "G", ["S"], spline_df=5)
    assert spl["coef"] == pytest.approx(lin["hc3_coef"], abs=0.05)


def test_leave_one_out_matches_direct_pooling():
    b, se = [0.1, -0.3, 0.8], [0.1, 0.2, 0.5]
    rows = models.leave_one_out(["a", "b", "c"], b, se)
    assert [r["left_out"] for r in rows] == ["a", "b", "c"]
    direct = models.fixed_effect_pool([0.1, -0.3], [0.1, 0.2])
    assert rows[2]["fe_coef"] == pytest.approx(direct["coef"])
    assert rows[2]["re_coef"] == pytest.approx(
        models.random_effects_pool([0.1, -0.3], [0.1, 0.2])["coef"]
    )
    assert rows[0]["fe_k"] == 2
