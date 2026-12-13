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
