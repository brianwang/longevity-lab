# longevity-lab

[![ci](https://github.com/brianwang/longevity-lab/actions/workflows/ci.yml/badge.svg)](https://github.com/brianwang/longevity-lab/actions/workflows/ci.yml)

Reproducible computational experiments on ageing and lifespan.

Three small, honest modules:

1. **Structure → lifespan.** Can 2D chemical descriptors predict whether a
   compound extends lifespan in a model organism? Trained on
   [DrugAge](https://genomics.senescence.info/drugs/), evaluated with grouped
   cross-validation against a class-prior baseline.
2. **Two-sample Mendelian randomisation.** IVW, MR-Egger and weighted-median
   estimators from summary statistics, with allele harmonisation.
3. **Real GWAS pipeline.** Instrument selection, outcome matching and MR on
   published summary statistics from the GWAS Catalog (BMI → longevity).

No wet lab, no medical claims. Everything here is a hypothesis generator.

## Results: DrugAge

Run on 2026-12-14 (see `results/summary.md`):

| group | rows | compounds | positives | RF ROC AUC | dummy ROC AUC |
|---|---:|---:|---:|---:|---:|
| *C. elegans* | 544 | 544 | 415 | 0.645 ± 0.017 | 0.493 |
| *D. melanogaster* | 261 | 261 | 172 | 0.602 ± 0.068 | 0.493 |
| *M. musculus* | 81 | 81 | 57 | 0.706 ± 0.124 | 0.534 |
| pooled | 942 | 764 | 686 | 0.620 ± 0.041 | 0.489 |
| pooled + Morgan FP | 942 | 764 | 686 | 0.644 ± 0.045 | 0.489 |

![ROC](results/roc.png)

Read this honestly: the classifier is above chance but weak. The top
descriptors (QED, partial charges, BalabanJ, Kappa shape indices, logP) are
mostly drug-likeness and size — the model is not discovering a mechanism.
AUC 0.62–0.71 is a baseline that better features have to beat, not evidence
that structure determines lifespan.

Adding 2,048 Morgan fingerprint bits (radius 2) lifts the pooled AUC by
0.024 — real but modest. Both curves nearly coincide, so the figure relies on
its legend rather than in-plot labels.

![Feature importance](results/feature_importance.png)

Labels are `median(avg_lifespan_change) > 0` per (compound, species). Rows are
grouped by compound in CV, so the same molecule never spans train and test.
Average precision is omitted from the table because the classes are imbalanced
(686/942 positive) and a dummy AP would sit near the prevalence.

## Results: BMI → longevity (real GWAS MR)

Two-sample MR on published summary statistics (see `results/mr_gwas.md`):

- Exposure: BMI, Yengo et al. 2018, GWAS Catalog **GCST006900**
- Outcome: survival past the 90th percentile, Deelen et al. 2019,
  **GCST008598**
- 723 SNPs at P < 5e-8, greedily pruned to 1 Mb spacing; 701 survived
  harmonisation; mean F = 65.5 (min 28.4)

| method | OR per 1-SD BMI | 95% CI | p |
|---|---:|---:|---:|
| IVW | 0.684 | 0.615–0.760 | 2.5e-12 |
| MR-Egger | 0.712 | 0.518–0.979 | 0.036 |
| Weighted median | 0.639 | 0.573–0.713 | 9.5e-16 |

Egger intercept p = 0.71, so this run finds no evidence of directional
pleiotropy. Genetically predicted higher BMI associates with lower odds of
surviving past the 90th percentile, consistent with the observational
literature. The estimate is not causal-proof: exposure and outcome both draw
on UK Biobank, and correlated instruments may survive distance pruning.

## Quickstart

Requires Python 3.12 and [uv](https://docs.astral.sh/uv/).

```bash
uv sync
uv run python scripts/run_drugage.py   # ~10 min first run: downloads data + PubChem lookups
uv run python scripts/run_mr_demo.py   # synthetic validation of the MR estimators
uv run python scripts/run_mr_gwas.py   # real GWAS MR; first run downloads ~180 MB
uv run pytest
```

The PubChem lookups are cached in `data/cache/cas_smiles.json`, so reruns are
fast. 764 of 1,010 compounds got a structure; names without a PubChem hit are
dropped and counted in the log.

### MR demo output

| scenario | IVW | MR-Egger intercept p |
|---|---:|---:|
| null (true 0) | 0.007 | 0.685 |
| causal (true 0.30) | 0.306 | 0.685 |
| causal + balanced pleiotropy | 0.436 | 0.000 |

The last row is the point: IVW is inflated, and the Egger intercept flags it.

## How it works

- `drugage.py` — downloads the DrugAge CSV (GitHub mirror; the canonical host
  failed TLS when this repo was created), normalises values like `"12.5%"`
  and aggregates to one row per compound × species.
- `chem.py` — resolves CAS (then name) to SMILES through PubChem PUG REST,
  with an on-disk cache, rate limiting, and retry/back-off; computes 28 RDKit
  descriptors plus an optional 2,048-bit Morgan fingerprint.
- `model.py` — random forest vs `DummyClassifier(strategy="stratified")`,
  5-fold `StratifiedGroupKFold` grouped by compound, ROC AUC and AP; also
  produces out-of-fold probabilities for the figure.
- `mr.py` — harmonises effect alleles (flips swapped alleles, drops ambiguous
  palindromic SNPs with EAF 0.42–0.58), then IVW (delta-method SE, Cochran's
  Q), MR-Egger (intercept = directional pleiotropy test), weighted median
  (bootstrap SE).
- `gwas.py` — streams GWAS Catalog summary statistics, selects instruments at
  P < 5e-8, prunes them to 1 Mb spacing, matches rows in the outcome file and
  builds MR inputs; computes F-statistics.
- `plots.py` — headless matplotlib figures for ROC and feature importance.

## Data and attribution

- DrugAge: de Magalhães et al., *DrugAge: a database of drugs and compounds
  that modulate lifespan in model organisms.* Data is downloaded at runtime
  and never committed.
- PubChem PUG REST for structure lookups.
- GWAS summary statistics from the GWAS Catalog FTP
  (`ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/`): Yengo et al. 2018
  (GCST006900) and Deelen et al. 2019 (GCST008598). Downloaded on demand,
  gitignored.

## Limitations

- DrugAge is small, heterogeneous and publication-biased: negative results are
  under-reported, doses and strains vary, and many compounds have no CAS.
- Descriptors are 2D only — no target, pathway, dose or formulation.
- Grouped CV prevents compound leakage but species/strain confounding remains.
- Instrument pruning is distance-based, not LD clumping (no LD reference panel
  is shipped); correlated instruments may remain.
- The GWAS MR run has sample overlap (UKB in both exposure and outcome), and
  the outcome is a case-control survival phenotype, not lifespan.
- These MR estimators remain teaching-grade. For anything publishable use
  TwoSampleMR or MR-Base, and follow STROBE-MR.

## Roadmap

- [x] MR module on real summary statistics for an ageing-related trait
- [x] Fingerprints / learned representations alongside descriptors
- [ ] LD clumping with a reference panel instead of distance pruning
- [ ] External validation on compounds absent from DrugAge
- [ ] Ageing-clock and biomarker modules

## Safety

This is research software, not medical advice. Nothing here supports
self-administration of any compound, and no result here establishes efficacy
or safety in humans.

## License

MIT — see [LICENSE](LICENSE).
