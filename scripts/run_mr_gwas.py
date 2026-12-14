#!/usr/bin/env python
"""Two-sample MR on real GWAS summary statistics: BMI -> longevity."""

from __future__ import annotations

import json
import math
from pathlib import Path

from longevity_lab.gwas import load_real
from longevity_lab.mr import run_mr


def _fmt(est: float, se: float) -> str:
    return (
        f"OR={math.exp(est):.3f} "
        f"(95% CI {math.exp(est - 1.96 * se):.3f}-{math.exp(est + 1.96 * se):.3f})"
    )


def main() -> None:
    exposure, outcome, info = load_real()
    print(
        f"instruments={info['instruments']} "
        f"matched={info['matched_in_outcome']} "
        f"mean F={info['mean_f']:.1f} (min {info['min_f']:.1f})"
    )
    result = run_mr(exposure, outcome)
    print(f"SNPs after harmonisation: {result['n_snps']}")
    for method in ("ivw", "egger", "weighted_median"):
        r = result[method]
        print(f"{method:16s} {_fmt(r['estimate'], r['se'])} p={r['p']:.2e}")
    egger = result["egger"]
    print(f"Egger intercept p={egger['intercept_p']:.3f}")

    out = Path("results")
    out.mkdir(exist_ok=True)
    payload = {"exposure": "BMI (Yengo 2018)", "outcome": "Longevity >90th percentile (Deelen 2019)",
               "gwas_info": info, **result}
    (out / "mr_gwas.json").write_text(json.dumps(payload, indent=2))

    lines = [
        "# BMI -> longevity: two-sample MR on real GWAS summary statistics",
        "",
        "- Exposure: BMI, Yengo et al. 2018 (GCST006900)",
        "- Outcome: survival past the 90th percentile, Deelen et al. 2019 (GCST008598)",
        f"- Instruments: {info['instruments']} distance-pruned SNPs; "
        f"{info['matched_in_outcome']} matched in the outcome; "
        f"mean F = {info['mean_f']:.1f}",
        "",
        "| method | OR per 1-SD BMI | 95% CI | p |",
        "|---|---:|---:|---:|",
    ]
    for method in ("ivw", "egger", "weighted_median"):
        r = result[method]
        lines.append(
            f"| {r['method']} | {math.exp(r['estimate']):.3f} | "
            f"{math.exp(r['estimate'] - 1.96 * r['se']):.3f}-"
            f"{math.exp(r['estimate'] + 1.96 * r['se']):.3f} | {r['p']:.2e} |"
        )
    lines += [
        "",
        f"MR-Egger intercept p = {egger['intercept_p']:.3f} "
        "(small p suggests directional pleiotropy).",
        "",
        "## Limitations",
        "",
        "- Distance pruning is not LD clumping; correlated instruments may remain.",
        "- Source P values are rounded to two significant digits; pruning ties are",
        "  broken by the stronger z-statistic, then by position.",
        "- Exposure and outcome both draw on UK Biobank participants, so sample",
        "  overlap can bias the estimate (typically toward the observational one).",
        "- The outcome is a case-control survival phenotype, not lifespan itself.",
        "",
    ]
    (out / "mr_gwas.md").write_text("\n".join(lines))
    print("wrote results/mr_gwas.{json,md}")


if __name__ == "__main__":
    main()
