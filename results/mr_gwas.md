# BMI -> longevity: two-sample MR on real GWAS summary statistics

- Exposure: BMI, Yengo et al. 2018 (GCST006900)
- Outcome: survival past the 90th percentile, Deelen et al. 2019 (GCST008598)
- Instruments: 723 distance-pruned SNPs; 723 matched in the outcome; mean F = 65.5

| method | OR per 1-SD BMI | 95% CI | p |
|---|---:|---:|---:|
| IVW | 0.684 | 0.615-0.760 | 2.54e-12 |
| MR-Egger | 0.712 | 0.518-0.979 | 3.63e-02 |
| Weighted median | 0.639 | 0.573-0.713 | 9.53e-16 |

MR-Egger intercept p = 0.712 (small p suggests directional pleiotropy).

## Limitations

- Distance pruning is not LD clumping; correlated instruments may remain.
- Exposure and outcome both draw on UK Biobank participants, so sample
  overlap can bias the estimate (typically toward the observational one).
- The outcome is a case-control survival phenotype, not lifespan itself.
