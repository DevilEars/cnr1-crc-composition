"""Models checked on simulated data with known answers."""

import numpy as np
import pandas as pd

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
