#!/usr/bin/env python
"""End-to-end DrugAge run: data -> SMILES -> descriptors -> grouped CV."""

from __future__ import annotations

import json
import os
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)  # data/ and results/ paths are relative to the repo root

from longevity_lab.chem import (
    FEATURE_NAMES,
    FP_NAMES,
    load_cache,
    resolve_smiles,
    save_cache,
)
from longevity_lab.drugage import compound_level, download, load
from longevity_lab.model import (
    build_dataset,
    evaluate_dataset,
    feature_importance,
    oof_predictions,
)
from longevity_lab.plots import plot_importance, plot_roc

MIN_COMPOUNDS_PER_SPECIES = 30
MIN_DATASET = 40


def main() -> None:
    raw = load(download())
    comp = compound_level(raw)
    print(f"records={len(raw)} compound-species rows={len(comp)}")

    per_species = comp.groupby("species")["key"].nunique().sort_values(ascending=False)
    keep = [s for s in per_species.index if per_species[s] >= MIN_COMPOUNDS_PER_SPECIES]
    print("species kept:", {s: int(per_species[s]) for s in keep})

    keys = (
        comp[comp["species"].isin(keep)][["key", "cas", "compound"]]
        .drop_duplicates("key")
    )
    cache = load_cache()
    todo = [r for r in keys.itertuples() if r.key not in cache]
    print(f"resolving {len(todo)}/{len(keys)} compound identifiers via PubChem")
    session = requests.Session()  # one connection pool for the whole run
    try:
        for i, row in enumerate(todo, 1):
            resolve_smiles(row.key, row.cas, row.compound, cache, session=session)
            if i % 50 == 0:
                save_cache(cache)
                print(f"  {i}/{len(todo)}")
    finally:
        session.close()
    save_cache(cache)

    smiles_map = {k: v for k, v in cache.items() if v}
    print(f"compounds with SMILES: {len(smiles_map)}")

    results: dict[str, dict] = {}
    for species in keep:
        ds = build_dataset(comp[comp["species"] == species], smiles_map)
        if ds.empty or len(ds) < MIN_DATASET or ds["label"].nunique() < 2:
            print(f"skip {species}: usable rows={len(ds)}")
            continue
        results[species] = evaluate_dataset(ds)
        rf = results[species]["random_forest"]
        print(
            f"{species}: n={results[species]['n']} "
            f"compounds={results[species]['n_compounds']} "
            f"RF AUC={rf['auc_mean']:.3f}±{rf['auc_std']:.3f}"
        )

    pooled = build_dataset(comp[comp["species"].isin(keep)], smiles_map)
    if not pooled.empty and len(pooled) >= MIN_DATASET and pooled["label"].nunique() == 2:
        results["pooled"] = evaluate_dataset(pooled)
        rf = results["pooled"]["random_forest"]
        print(f"pooled: n={results['pooled']['n']} RF AUC={rf['auc_mean']:.3f}")

    pooled_fp = build_dataset(
        comp[comp["species"].isin(keep)], smiles_map, with_fingerprint=True
    )
    if len(pooled_fp) >= MIN_DATASET and pooled_fp["label"].nunique() == 2:
        results["pooled + fingerprint"] = evaluate_dataset(
            pooled_fp, FEATURE_NAMES + FP_NAMES
        )
        rf = results["pooled + fingerprint"]["random_forest"]
        print(
            f"pooled + fingerprint: n={results['pooled + fingerprint']['n']} "
            f"RF AUC={rf['auc_mean']:.3f}"
        )

    out = Path("results")
    out.mkdir(exist_ok=True)
    (out / "metrics.json").write_text(json.dumps(results, indent=2))

    if not pooled.empty and pooled["label"].nunique() == 2:
        importance = feature_importance(pooled)
        importance.to_csv(out / "feature_importance.csv", header=["importance"])
        print("top descriptors:\n" + importance.head(10).to_string())
        plot_importance(importance, out / "feature_importance.png")

        curves = {"descriptors": oof_predictions(pooled)}
        if not pooled_fp.empty and pooled_fp["label"].nunique() == 2:
            curves["+ fingerprint"] = oof_predictions(
                pooled_fp, FEATURE_NAMES + FP_NAMES
            )
        plot_roc(curves, out / "roc.png")
        print("wrote results/roc.png and results/feature_importance.png")

    _write_summary(raw, comp, results, len(smiles_map), out / "summary.md")


def _write_summary(raw, comp, results, coverage, path: Path) -> None:
    lines = [
        "# DrugAge: can chemical structure predict lifespan extension?",
        "",
        f"- Raw records: **{len(raw)}**",
        f"- Compound-species rows: **{len(comp)}**",
        f"- Compounds with SMILES: **{coverage}**",
        "",
        "| group | n | compounds | positives | RF ROC AUC | dummy ROC AUC | RF AP |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for name, r in results.items():
        if "random_forest" not in r:
            continue
        rf, dummy = r["random_forest"], r["dummy"]
        lines.append(
            f"| {name} | {r['n']} | {r['n_compounds']} | {r['positives']} | "
            f"{rf['auc_mean']:.3f} ± {rf['auc_std']:.3f} | "
            f"{dummy['auc_mean']:.3f} | {rf['ap_mean']:.3f} |"
        )
    lines += [
        "",
        "## Limitations",
        "",
        "- Small, heterogeneous, publication-biased dataset.",
        "- 2D descriptors (plus Morgan bits in one row); no target, pathway or",
        "  dose information.",
        "- Grouped CV by compound, but species/strain confounding remains.",
        "- A hypothesis generator, not evidence of efficacy or safety.",
        "",
    ]
    path.write_text("\n".join(lines))


if __name__ == "__main__":
    main()
