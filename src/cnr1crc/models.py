"""Statistical models. Each function returns plain tables / dicts; nothing is printed."""

from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from lifelines import CoxPHFitter
from scipy import stats
from statsmodels.stats.multitest import multipletests


def bh(p: pd.Series) -> np.ndarray:
    return multipletests(p, method="fdr_bh")[1]


def _coef(fit, term: str | int) -> dict:
    """One coefficient by name, or by position for results that carry plain arrays."""
    if isinstance(term, int):
        ci = np.asarray(fit.conf_int())[term]
        pick = lambda x: np.asarray(x)[term]  # noqa: E731
    else:
        ci = fit.conf_int().loc[term].to_numpy()
        pick = lambda x: x[term]  # noqa: E731
    return {
        "coef": pick(fit.params),
        "se": pick(fit.bse),
        "ci_low": ci[0],
        "ci_high": ci[1],
        "p": pick(fit.pvalues),
    }


# ---------- paired array cohorts ----------


def pair_tables(df: pd.DataFrame, cols: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Tumour and normal rows aligned by pair_id (patients with both)."""
    t = df[df["group"] == "tumour"].set_index("pair_id")[cols]
    n = df[df["group"] == "normal"].set_index("pair_id")[cols]
    ids = t.index.intersection(n.index)
    return t.loc[ids], n.loc[ids]


def paired_tests(df: pd.DataFrame, genes: list[str]) -> pd.DataFrame:
    """Wilcoxon signed-rank, tumour vs matched normal, BH-corrected across genes."""
    t, n = pair_tables(df, genes)
    rows = []
    for g in genes:
        d = t[g] - n[g]
        rows.append(
            {
                "gene": g,
                "n_pairs": len(d),
                "median_normal": n[g].median(),
                "median_tumour": t[g].median(),
                "median_log2fc": d.median(),
                "fold_change": 2 ** d.median(),
                "pct_pairs_lower_in_tumour": (d < 0).mean() * 100,
                "p": stats.wilcoxon(t[g], n[g]).pvalue,
            }
        )
    out = pd.DataFrame(rows)
    out["q_bh"] = bh(out["p"])
    return out


def composition_models(df: pd.DataFrame, gene: str, scores: list[str]) -> pd.DataFrame:
    """Does tissue composition explain the tumour-normal difference in `gene`?

    Rows: composition R^2 in non-tumour tissue; raw and composition-adjusted paired
    change (intercept of the difference model); raw and adjusted tumour vs healthy mucosa.
    """
    rows = []
    nontum = df[df["group"].isin(["normal", "mucosa"])]
    fit = smf.ols(f"{gene} ~ " + " + ".join(scores), data=nontum).fit()
    rows.append({"model": "nontumour_r2", "n": int(fit.nobs), "coef": fit.rsquared})
    for s in scores:
        rho, p = stats.spearmanr(nontum[gene], nontum[s])
        rows.append({"model": f"nontumour_spearman_{s}", "n": len(nontum), "coef": rho, "p": p})

    t, n = pair_tables(df, [gene, *scores])
    diff = t - n
    raw = smf.ols(f"{gene} ~ 1", data=diff).fit()
    adj = smf.ols(f"{gene} ~ " + " + ".join(scores), data=diff).fit()
    rows.append({"model": "paired_raw", "n": int(raw.nobs), **_coef(raw, "Intercept")})
    rows.append(
        {
            "model": "paired_adjusted",
            "n": int(adj.nobs),
            "r2": adj.rsquared,
            **_coef(adj, "Intercept"),
        }
    )

    tm = df[df["group"].isin(["tumour", "mucosa"])].copy()
    if (tm["group"] == "mucosa").any():
        tm["is_tumour"] = (tm["group"] == "tumour").astype(int)
        raw_m = smf.ols(f"{gene} ~ is_tumour", data=tm).fit()
        adj_m = smf.ols(f"{gene} ~ is_tumour + " + " + ".join(scores), data=tm).fit()
        rows.append({"model": "vs_mucosa_raw", "n": int(raw_m.nobs), **_coef(raw_m, "is_tumour")})
        rows.append(
            {"model": "vs_mucosa_adjusted", "n": int(adj_m.nobs), **_coef(adj_m, "is_tumour")}
        )
    return pd.DataFrame(rows)


def normal_calibrated(
    df: pd.DataFrame, gene: str, scores: list[str], n_boot: int, seed: int
) -> dict:
    """Calibrate `gene` on composition scores in the paired normal samples only (where no
    tumour-intrinsic change can exist), predict each paired tumour from its own scores,
    and return the mean tumour residual: the change not explained by composition.

    The 95% CI is a percentile bootstrap over pairs that refits the calibration each time,
    so it includes the calibration model's uncertainty. Also returns, per score, the share
    of pairs whose score fell in the tumour and the share of tumours whose score lies
    outside the normal samples' range: where that share is large, the prediction
    extrapolates beyond the calibration data.
    """
    t, n = pair_tables(df, [gene, *scores])
    xt = np.column_stack([np.ones(len(t)), t[scores].to_numpy(float)])
    xn = np.column_stack([np.ones(len(n)), n[scores].to_numpy(float)])
    yt, yn = t[gene].to_numpy(float), n[gene].to_numpy(float)

    def mean_residual(idx: np.ndarray) -> float:
        beta = np.linalg.lstsq(xn[idx], yn[idx], rcond=None)[0]
        return float((yt[idx] - xt[idx] @ beta).mean())

    everyone = np.arange(len(t))
    est = mean_residual(everyone)
    beta = np.linalg.lstsq(xn, yn, rcond=None)[0]
    r2 = 1 - ((yn - xn @ beta) ** 2).sum() / ((yn - yn.mean()) ** 2).sum()
    rng = np.random.default_rng(seed)
    boots = np.array([mean_residual(rng.integers(0, len(t), len(t))) for _ in range(n_boot)])
    out = {
        "n": len(t),
        "coef": est,
        "se": float(boots.std(ddof=1)),
        "ci_low": float(np.quantile(boots, 0.025)),
        "ci_high": float(np.quantile(boots, 0.975)),
        "normal_r2": float(r2),
    }
    for s in scores:
        out[f"{s}.share_pairs_lower"] = float((t[s] < n[s]).mean())
        lo, hi = n[s].min(), n[s].max()
        out[f"{s}.share_tumours_outside_normal_range"] = float(((t[s] < lo) | (t[s] > hi)).mean())
    return out


def paired_adjusted_rlm(df: pd.DataFrame, gene: str, scores: list[str]) -> dict:
    """Composition-adjusted paired change in `gene` (intercept of the difference model)
    from robust regression (RLM, Huber T) instead of OLS."""
    t, n = pair_tables(df, [gene, *scores])
    diff = t - n
    fit = smf.rlm(f"{gene} ~ " + " + ".join(scores), data=diff, M=sm.robust.norms.HuberT()).fit()
    return {"model": "paired_adjusted_rlm", "n": int(fit.nobs), **_coef(fit, "Intercept")}


def fixed_effect_pool(coef, se) -> dict:
    """Fixed-effect inverse-variance pooled estimate across studies, with Cochran's Q and I^2.

    `se` must be each study's own standard error (e.g. a fitted model's), not one derived
    from a CI: for small-sample t-based CIs, width / 3.92 overstates it. Weights are
    1/se^2; the pooled CI and p use the normal distribution. I^2 = (Q - df) / Q, floored
    at 0 (0 when Q is 0). `q_contrib` holds each study's share of Q, in input order.
    """
    b, s = np.asarray(coef, dtype=float), np.asarray(se, dtype=float)
    if b.shape != s.shape or b.size < 1 or not (s > 0).all():
        raise ValueError("need matching, non-empty estimates and positive standard errors")
    w = 1 / s**2
    est = float((w * b).sum() / w.sum())
    se_pooled = float(np.sqrt(1 / w.sum()))
    z = stats.norm.ppf(0.975)
    contrib = w * (b - est) ** 2
    q = float(contrib.sum())
    df = b.size - 1
    return {
        "k": int(b.size),
        "coef": est,
        "se": se_pooled,
        "ci_low": est - z * se_pooled,
        "ci_high": est + z * se_pooled,
        "p": float(2 * stats.norm.sf(abs(est / se_pooled))),
        "q": q,
        "q_df": df,
        "q_p": float(stats.chi2.sf(q, df)) if df > 0 else np.nan,
        "i2": max(0.0, (q - df) / q) if q > 0 else 0.0,
        "q_contrib": contrib,
    }


def random_effects_pool(coef, se) -> dict:
    """Random-effects pooled estimate (DerSimonian-Laird between-study variance tau^2).

    Gives the normal-based CI and, because three or so studies make that CI too narrow,
    the Hartung-Knapp-Sidik-Jonkman (HKSJ) CI: a weighted residual variance with a t
    distribution on k - 1 degrees of freedom. With tau^2 = 0 the estimate equals the
    fixed-effect one.
    """
    b, s = np.asarray(coef, dtype=float), np.asarray(se, dtype=float)
    if b.shape != s.shape or b.size < 2 or not (s > 0).all():
        raise ValueError("need at least two estimates with positive standard errors")
    k = b.size
    w = 1 / s**2
    fe = (w * b).sum() / w.sum()
    q = float((w * (b - fe) ** 2).sum())
    c = w.sum() - (w**2).sum() / w.sum()
    tau2 = max(0.0, (q - (k - 1)) / c)
    ws = 1 / (s**2 + tau2)
    est = float((ws * b).sum() / ws.sum())
    se_re = float(np.sqrt(1 / ws.sum()))
    z = stats.norm.ppf(0.975)
    se_hk = float(np.sqrt((ws * (b - est) ** 2).sum() / ((k - 1) * ws.sum())))
    t = stats.t.ppf(0.975, k - 1)
    return {
        "k": int(k),
        "tau2": float(tau2),
        "coef": est,
        "se": se_re,
        "ci_low": est - z * se_re,
        "ci_high": est + z * se_re,
        "p": float(2 * stats.norm.sf(abs(est / se_re))),
        "hksj_se": se_hk,
        "hksj_ci_low": est - t * se_hk,
        "hksj_ci_high": est + t * se_hk,
        "hksj_p": float(2 * stats.t.sf(abs(est / se_hk), k - 1)) if se_hk > 0 else 0.0,
    }


def paired_adjusted_checks(df: pd.DataFrame, gene: str, scores: list[str]) -> dict:
    """Checks of the composition-adjusted paired difference model (OLS, as in
    composition_models): Ramsey RESET for non-linearity (squared and cubed fitted values),
    Breusch-Pagan for variance that trends with the scores, White's test for variance that
    also changes with their squares and products, and the intercept with
    heteroscedasticity-robust (HC3) standard errors."""
    from statsmodels.stats.diagnostic import het_breuschpagan, het_white, linear_reset

    t, n = pair_tables(df, [gene, *scores])
    diff = t - n
    fit = smf.ols(f"{gene} ~ " + " + ".join(scores), data=diff).fit()
    reset = linear_reset(fit, power=3, test_type="fitted", use_f=True)
    bp = het_breuschpagan(fit.resid, fit.model.exog)
    white = het_white(fit.resid, fit.model.exog)
    hc3 = _coef(fit.get_robustcov_results(cov_type="HC3"), 0)
    return {
        "n": int(fit.nobs),
        "reset_f": float(reset.fvalue),
        "reset_p": float(reset.pvalue),
        "bp_lm": float(bp[0]),
        "bp_p": float(bp[1]),
        "white_lm": float(white[0]),
        "white_p": float(white[1]),
        **{f"hc3_{k}": float(v) for k, v in hc3.items()},
    }


def spline_adjusted(df: pd.DataFrame, gene: str, scores: list[str], spline_df: int) -> dict:
    """Composition-adjusted paired change in `gene` without assuming straight lines: each
    score's paired difference enters as a natural cubic regression spline (patsy `cr`).

    A spline basis is not zero at zero, so the intercept no longer means "no change in
    composition". The estimate is instead the model's prediction at zero change in every
    score, with its standard error from the fitted covariance.
    """
    t, n = pair_tables(df, [gene, *scores])
    diff = t - n
    terms = " + ".join(f"cr({s}, df={spline_df}, constraints='center')" for s in scores)
    fit = smf.ols(f"{gene} ~ {terms}", data=diff).fit()
    pred = fit.get_prediction(pd.DataFrame({s: [0.0] for s in scores})).summary_frame(alpha=0.05)
    est, se = float(pred["mean"].iloc[0]), float(pred["mean_se"].iloc[0])
    return {
        "n": int(fit.nobs),
        "n_params": int(fit.df_model + 1),
        "coef": est,
        "se": se,
        "ci_low": float(pred["mean_ci_lower"].iloc[0]),
        "ci_high": float(pred["mean_ci_upper"].iloc[0]),
        "p": float(2 * stats.t.sf(abs(est / se), fit.df_resid)),
    }


def leave_one_out(labels, coef, se) -> list[dict]:
    """Fixed- and random-effects pooling with each study left out in turn."""
    labels, b, s = list(labels), np.asarray(coef, float), np.asarray(se, float)
    rows = []
    for i, lab in enumerate(labels):
        keep = np.arange(len(b)) != i
        fe = fixed_effect_pool(b[keep], s[keep])
        fe.pop("q_contrib")
        re = random_effects_pool(b[keep], s[keep])
        rows.append(
            {
                "left_out": lab,
                **{f"fe_{k}": v for k, v in fe.items()},
                **{f"re_{k}": v for k, v in re.items()},
            }
        )
    return rows


# ---------- TCGA ----------


def standardise(x: pd.Series) -> pd.Series:
    return (x - x.mean()) / x.std()


def cox_per_sd(df: pd.DataFrame, var: str, covariates: list[str]) -> dict:
    """Cox model of overall survival: hazard ratio per 1 SD of `var`, adjusted."""
    cols = ["os_months", "os_event", var, *covariates]
    d = df.dropna(subset=cols)
    d = d[d["os_months"] > 0].copy()
    d["x"] = standardise(d[var])
    cph = CoxPHFitter().fit(d[["x", *covariates, "os_months", "os_event"]], "os_months", "os_event")
    s = cph.summary.loc["x"]
    return {
        "n": len(d),
        "deaths": int(d["os_event"].sum()),
        "hr_per_sd": s["exp(coef)"],
        "ci_low": s["exp(coef) lower 95%"],
        "ci_high": s["exp(coef) upper 95%"],
        "p": s["p"],
    }


def tcga_gene_survival(df: pd.DataFrame, genes: list[str]) -> pd.DataFrame:
    """Per gene: Spearman with stage, and Cox OS adjusted for age and stage."""
    rows = []
    staged = df.dropna(subset=["stage"])
    for g in genes:
        rho, p = stats.spearmanr(staged["stage"], staged[g])
        rows.append(
            {
                "gene": g,
                "stage_rho": rho,
                "stage_p": p,
                **{f"os_{k}": v for k, v in cox_per_sd(df, g, ["age", "stage"]).items()},
            }
        )
    out = pd.DataFrame(rows)
    out["stage_q_bh"] = bh(out["stage_p"])
    out["os_q_bh"] = bh(out["os_p"])
    return out


def subtype_models(
    df: pd.DataFrame, gene: str, subtypes: list[str], scores: list[str]
) -> pd.DataFrame:
    """`gene` by molecular subtype (reference = first subtype), adjusted for site and stage,
    without and with composition scores."""
    y = df[df["subtype"].isin(subtypes)].dropna(subset=["stage"]).copy()
    y["subtype"] = pd.Categorical(y["subtype"], categories=subtypes)
    rows = []
    for label, extra in (("base", []), ("composition", scores)):
        f = f"{gene} ~ C(subtype) + C(site) + stage" + "".join(f" + {s}" for s in extra)
        fit = smf.ols(f, data=y).fit()
        for term in fit.params.index:
            if term.startswith("C(subtype)") or term == "stage":
                rows.append({"model": label, "term": term, "n": int(fit.nobs), **_coef(fit, term)})
    return pd.DataFrame(rows)


def immune_models(df: pd.DataFrame, gene: str, immune: list[str]) -> pd.DataFrame:
    """Spearman of `gene` with each score, then a joint OLS on the immune scores."""
    rows = []
    for s in immune:
        rho, p = stats.spearmanr(df[gene], df[s])
        rows.append({"model": "spearman", "term": s, "n": len(df), "coef": rho, "p": p})
    fit = smf.ols(f"{gene} ~ " + " + ".join(immune), data=df).fit()
    for s in immune:
        rows.append(
            {
                "model": "joint_ols",
                "term": s,
                "n": int(fit.nobs),
                "r2": fit.rsquared,
                **_coef(fit, s),
            }
        )
    return pd.DataFrame(rows)
