"""A compact two-sample Mendelian randomisation implementation.

Inputs are summary statistics with columns:
    snp, beta, se, ea, oa, eaf

Methods: inverse-variance weighted (IVW), MR-Egger, weighted median.
These are teaching-grade implementations, not a replacement for
TwoSampleMR/MR-Base for a publishable analysis.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

PALINDROMIC = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
COLUMNS = ["snp", "beta", "se", "ea", "oa", "eaf"]


def harmonize(exposure: pd.DataFrame, outcome: pd.DataFrame) -> pd.DataFrame:
    """Merge on SNP and align the outcome to the exposure effect allele."""
    exp = exposure[COLUMNS].copy()
    out = outcome[COLUMNS].copy()
    m = exp.merge(out, on="snp", suffixes=("_exp", "_out"))

    for col in ("ea_exp", "oa_exp", "ea_out", "oa_out"):
        m[col] = m[col].astype(str).str.upper()

    swap = (m["ea_exp"] == m["oa_out"]) & (m["oa_exp"] == m["ea_out"])
    m.loc[swap, "beta_out"] *= -1
    m.loc[swap, "eaf_out"] = 1 - m.loc[swap, "eaf_out"]
    m.loc[swap, ["ea_out", "oa_out"]] = m.loc[swap, ["oa_out", "ea_out"]].values

    m = m[(m["ea_exp"] == m["ea_out"]) & (m["oa_exp"] == m["oa_out"])].copy()
    palindromic = [
        (a, b) in PALINDROMIC for a, b in zip(m["ea_exp"], m["oa_exp"])
    ]
    m["palindromic"] = palindromic
    # Ambiguous strand: palindromic SNP with allele frequency near 0.5.
    m = m[~(m["palindromic"] & m["eaf_out"].between(0.42, 0.58))]
    return m.reset_index(drop=True)


def ivw(b_exp, b_out, se_exp, se_out) -> dict:
    """Fixed-effect inverse-variance weighted estimate (delta-method SE)."""
    b_exp, b_out = np.asarray(b_exp, float), np.asarray(b_out, float)
    se_exp, se_out = np.asarray(se_exp, float), np.asarray(se_out, float)
    ratio = b_out / b_exp
    se_ratio = np.sqrt(
        se_out**2 / b_exp**2 + b_out**2 * se_exp**2 / b_exp**4
    )
    weights = 1 / se_ratio**2
    est = float(np.sum(weights * ratio) / np.sum(weights))
    se = float(np.sqrt(1 / np.sum(weights)))
    q = float(np.sum(weights * (ratio - est) ** 2))
    df = max(len(ratio) - 1, 1)
    return {
        "method": "IVW",
        "estimate": est,
        "se": se,
        "p": float(2 * stats.norm.sf(abs(est / se))),
        "Q": q,
        "Q_p": float(stats.chi2.sf(q, df)),
        "n_snps": int(len(ratio)),
    }


def mr_egger(b_exp, b_out, se_exp, se_out) -> dict:
    """MR-Egger regression; the intercept is a directional-pleiotropy test."""
    b_exp, b_out = np.asarray(b_exp, float), np.asarray(b_out, float)
    se_out = np.asarray(se_out, float)
    sign = np.where(b_exp < 0, -1.0, 1.0)
    bx, by = b_exp * sign, b_out * sign
    weights = 1 / se_out**2
    X = np.column_stack([np.ones_like(bx), bx])
    xtw = X.T * weights
    beta = np.linalg.solve(xtw @ X, xtw @ by)
    resid = by - X @ beta
    dof = max(len(bx) - X.shape[1], 1)
    sigma2 = float(resid @ (weights * resid) / dof)
    cov = np.linalg.inv(xtw @ X) * sigma2
    se = np.sqrt(np.diag(cov))
    return {
        "method": "MR-Egger",
        "estimate": float(beta[1]),
        "se": float(se[1]),
        "p": float(2 * stats.norm.sf(abs(beta[1] / se[1]))),
        "intercept": float(beta[0]),
        "intercept_p": float(2 * stats.norm.sf(abs(beta[0] / se[0]))),
        "n_snps": int(len(bx)),
    }


def _weighted_median(values, weights) -> float:
    order = np.argsort(values)
    values, weights = values[order], weights[order]
    cumulative = np.cumsum(weights) / np.sum(weights)
    return float(values[np.searchsorted(cumulative, 0.5)])


def weighted_median(b_exp, b_out, se_exp, se_out, n_boot: int = 5000) -> dict:
    b_exp, b_out = np.asarray(b_exp, float), np.asarray(b_out, float)
    se_out = np.asarray(se_out, float)
    ratio = b_out / b_exp
    weights = 1 / (se_out / np.abs(b_exp)) ** 2
    est = _weighted_median(ratio, weights)
    rng = np.random.default_rng(42)
    boot = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(ratio), len(ratio))
        boot.append(_weighted_median(ratio[idx], weights[idx]))
    se = float(np.std(boot, ddof=1))
    return {
        "method": "Weighted median",
        "estimate": est,
        "se": se,
        "p": float(2 * stats.norm.sf(abs(est / se))) if se > 0 else float("nan"),
        "n_snps": int(len(ratio)),
    }


def run_mr(exposure: pd.DataFrame, outcome: pd.DataFrame) -> dict:
    m = harmonize(exposure, outcome)
    m = m[m["beta_exp"].abs() > 1e-8]
    if len(m) < 3:
        raise ValueError(f"only {len(m)} usable SNPs after harmonisation")
    args = (m["beta_exp"], m["beta_out"], m["se_exp"], m["se_out"])
    return {
        "n_snps": int(len(m)),
        "ivw": ivw(*args),
        "egger": mr_egger(*args),
        "weighted_median": weighted_median(*args),
    }
