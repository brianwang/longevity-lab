# DrugAge: can chemical structure predict lifespan extension?

- Raw records: **3265**
- Compound-species rows: **1297**
- Compounds with SMILES: **764**

| group | n | compounds | positives | RF ROC AUC | dummy ROC AUC | RF AP |
|---|---:|---:|---:|---:|---:|---:|
| Caenorhabditis elegans | 544 | 544 | 415 | 0.645 ± 0.017 | 0.493 | 0.859 |
| Drosophila melanogaster | 261 | 261 | 172 | 0.602 ± 0.068 | 0.493 | 0.729 |
| Mus musculus | 81 | 81 | 57 | 0.706 ± 0.124 | 0.534 | 0.855 |
| pooled | 942 | 764 | 686 | 0.620 ± 0.041 | 0.489 | 0.801 |
| pooled + fingerprint | 942 | 764 | 686 | 0.644 ± 0.045 | 0.489 | 0.826 |

## Limitations

- Small, heterogeneous, publication-biased dataset.
- Descriptors only; no target, pathway or dose information.
- Grouped CV by compound, but species/strain confounding remains.
- A hypothesis generator, not evidence of efficacy or safety.
