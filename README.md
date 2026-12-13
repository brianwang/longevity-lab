# longevity-lab

Reproducible computational experiments on ageing and lifespan.

Two small, honest modules:

1. **Structure → lifespan.** Can 2D chemical descriptors predict whether a
   compound extends lifespan in a model organism? Trained on
   [DrugAge](https://genomics.senescence.info/drugs/), evaluated with grouped
   cross-validation against a class-prior baseline.
2. **Two-sample Mendelian randomisation.** IVW, MR-Egger and weighted-median
   estimators from summary statistics, with allele harmonisation.

No wet lab, no medical claims. Everything here is a hypothesis generator.

## Results: DrugAge

Run on 2026-12-14 (see `results/summary.md`):

| group | rows | compounds | positives | RF ROC AUC | dummy ROC AUC |
|---|---:|---:|---:|---:|---:|
| *C. elegans* | 544 | 544 | 415 | 0.645 ± 0.017 | 0.493 |
| *D. melanogaster* | 261 | 261 | 172 | 0.602 ± 0.068 | 0.493 |
| *M. musculus* | 81 | 81 | 57 | 0.706 ± 0.124 | 0.534 |
| pooled | 942 | 764 | 686 | 0.620 ± 0.041 | 0.489 |

Read this honestly: the classifier is above chance but weak. The top
descriptors (QED, partial charges, BalabanJ, Kappa shape indices, logP) are
mostly drug-likeness and size — the model is not discovering a mechanism.
AUC 0.62–0.71 is a baseline that better features have to beat, not evidence
that structure determines lifespan.

Labels are `median(avg_lifespan_change) > 0` per (compound, species). Rows are
grouped by compound in CV, so the same molecule never spans train and test.
Average precision is omitted from the table because the classes are imbalanced
(686/942 positive) and a dummy AP would sit near the prevalence.

## Quickstart

Requires Python 3.12 and [uv](https://docs.astral.sh/uv/).

```bash
uv sync
uv run python scripts/run_drugage.py   # ~10 min first run: downloads data + PubChem lookups
uv run python scripts/run_mr_demo.py   # synthetic validation of the MR estimators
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
  descriptors. Transient failures are not cached.
- `model.py` — random forest vs `DummyClassifier(strategy="stratified")`,
  5-fold `StratifiedGroupKFold` grouped by compound, ROC AUC and AP.
- `mr.py` — harmonises effect alleles (flips swapped alleles, drops ambiguous
  palindromic SNPs with EAF 0.42–0.58), then IVW (delta-method SE, Cochran's
  Q), MR-Egger (intercept = directional pleiotropy test), weighted median
  (bootstrap SE).

These MR estimators are teaching-grade. For anything publishable use
TwoSampleMR or MR-Base, and follow STROBE-MR.

## Data and attribution

- DrugAge: de Magalhães et al., *DrugAge: a database of drugs and compounds
  that modulate lifespan in model organisms.* Data is downloaded at runtime
  and never committed.
- PubChem PUG REST for structure lookups.

## Limitations

- DrugAge is small, heterogeneous and publication-biased: negative results are
  under-reported, doses and strains vary, and many compounds have no CAS.
- Descriptors are 2D only — no target, pathway, dose or formulation.
- Grouped CV prevents compound leakage but species/strain confounding remains.
- The MR module is validated on synthetic data only; no real GWAS analysis is
  included yet.

## Roadmap

- [ ] MR module on real summary statistics for an ageing-related trait
- [ ] Fingerprints / learned representations alongside descriptors
- [ ] External validation on compounds absent from DrugAge
- [ ] Ageing-clock and biomarker modules

## Safety

This is research software, not medical advice. Nothing here supports
self-administration of any compound, and no result here establishes efficacy
or safety in humans.

## License

MIT — see [LICENSE](LICENSE).
