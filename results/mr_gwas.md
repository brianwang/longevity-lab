# BMI -> longevity: two-sample MR on real GWAS summary statistics

- Exposure: BMI, Yengo et al. 2018 (GCST006900)
- Outcome: survival past the 90th percentile, Deelen et al. 2019 (GCST008598)
- Instruments: 724 distance-pruned SNPs; 724 matched in the outcome; mean F = 66.0

| method | OR per 1-SD BMI | 95% CI | p |
|---|---:|---:|---:|
| IVW | 0.677 | 0.609-0.753 | 6.65e-13 |
| MR-Egger | 0.709 | 0.517-0.972 | 3.29e-02 |
| Weighted median | 0.625 | 0.574-0.680 | 9.45e-28 |

MR-Egger intercept p = 0.679 (small p suggests directional pleiotropy).

## Limitations

- Distance pruning is not LD clumping; correlated instruments may remain.
- Source P values are rounded to two significant digits; pruning ties are
  broken by the stronger z-statistic, then by position.
- Exposure and outcome both draw on UK Biobank participants, so sample
  overlap can bias the estimate (typically toward the observational one).
- The outcome is a case-control survival phenotype, not lifespan itself.
