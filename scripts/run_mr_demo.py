#!/usr/bin/env python
"""Run the MR module on synthetic summary statistics with a known effect."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)

from longevity_lab.mr import run_mr

COMPLEMENT = {"A": "G", "G": "A", "C": "T", "T": "C"}


def simulate(true_effect=0.3, pleiotropy=0.0, n_snps=15, seed=42):
    rng = np.random.default_rng(seed)
    b_exp = rng.uniform(0.1, 0.5, n_snps)
    se_exp = rng.uniform(0.01, 0.04, n_snps)
    b_out = true_effect * b_exp + pleiotropy + rng.normal(0, 0.02, n_snps)
    se_out = rng.uniform(0.02, 0.05, n_snps)
    ea = rng.choice(list("ACGT"), n_snps)
    oa = [COMPLEMENT[x] for x in ea]
    eaf = rng.uniform(0.05, 0.95, n_snps)
    snps = [f"rs{i + 1}" for i in range(n_snps)]

    def frame(beta, se):
        return pd.DataFrame(
            {"snp": snps, "beta": beta, "se": se, "ea": ea, "oa": oa, "eaf": eaf}
        )

    return frame(b_exp, se_exp), frame(b_out, se_out)


def main() -> None:
    cases = [
        ("null (true effect 0)", {"true_effect": 0.0}),
        ("causal (true effect 0.30)", {"true_effect": 0.30}),
        ("causal + directional pleiotropy", {"true_effect": 0.30, "pleiotropy": 0.05}),
    ]
    for label, kwargs in cases:
        exposure, outcome = simulate(**kwargs)
        result = run_mr(exposure, outcome)
        print(f"\n{label}  (n={result['n_snps']} SNPs)")
        for key in ("ivw", "egger", "weighted_median"):
            m = result[key]
            extra = (
                f" intercept_p={m['intercept_p']:.3f}"
                if "intercept_p" in m
                else ""
            )
            print(
                f"  {m['method']:<16} est={m['estimate']:+.3f} "
                f"se={m['se']:.3f} p={m['p']:.3g}{extra}"
            )


if __name__ == "__main__":
    main()
