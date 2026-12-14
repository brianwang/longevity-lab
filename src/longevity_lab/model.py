"""Train and honestly evaluate a structure -> lifespan-change classifier."""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

from .chem import FEATURE_NAMES, featurize, fingerprint

META = ("key", "compound", "species", "label")


def build_dataset(
    compounds: pd.DataFrame, smiles_map: dict, with_fingerprint: bool = False
) -> pd.DataFrame:
    """One featurised row per (compound, species) with a usable SMILES."""
    rows = []
    for _, r in compounds.iterrows():
        smiles = smiles_map.get(r["key"])
        if not smiles:
            continue
        feats = featurize(smiles)
        if feats is None:
            continue
        if with_fingerprint:
            bits = fingerprint(smiles)
            if bits is None:
                continue
            feats.update(bits)
        rows.append(
            {
                **feats,
                "key": r["key"],
                "compound": r["compound"],
                "species": r["species"],
                "label": int(r["label"]),
            }
        )
    return pd.DataFrame(rows)


def _xy(df: pd.DataFrame, feature_names):
    names = [c for c in feature_names if c in df.columns]
    X = df[names].astype(float)
    X = X.loc[:, X.notna().any(axis=0)]
    return X, df["label"].to_numpy(), df["key"].to_numpy(), list(X.columns)


def _impute(train, test):
    """Median from the training rows only, so test values cannot leak in."""
    med = np.nan_to_num(np.nanmedian(train, axis=0), nan=0.0)
    return (
        np.where(np.isnan(train), med, train),
        np.where(np.isnan(test), med, test),
    )


def _cv_scores(X, y, groups, model, n_splits: int = 5) -> dict:
    X = np.asarray(X)  # positional fold indices, not column labels
    n_splits = max(2, min(n_splits, int(pd.Series(y).value_counts().min())))
    cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=42)
    aucs, aps = [], []
    for train, test in cv.split(X, y, groups):
        if len(np.unique(y[test])) < 2:
            continue
        X_train, X_test = _impute(X[train], X[test])
        fitted = clone(model).fit(X_train, y[train])
        prob = fitted.predict_proba(X_test)[:, 1]
        aucs.append(roc_auc_score(y[test], prob))
        aps.append(average_precision_score(y[test], prob))
    if not aucs:
        return {"auc_mean": float("nan"), "auc_std": float("nan"),
                "ap_mean": float("nan"), "folds": 0}
    return {
        "auc_mean": float(np.mean(aucs)),
        "auc_std": float(np.std(aucs)),
        "ap_mean": float(np.mean(aps)),
        "folds": len(aucs),
    }


def _random_forest() -> RandomForestClassifier:
    return RandomForestClassifier(
        n_estimators=500,
        min_samples_leaf=2,
        class_weight="balanced_subsample",
        n_jobs=-1,
        random_state=42,
    )


def evaluate_dataset(df: pd.DataFrame, feature_names=FEATURE_NAMES) -> dict:
    """Compare a RandomForest against a class-prior dummy, grouped by compound."""
    if df.empty or df["label"].nunique() < 2:
        return {"n": int(len(df)), "error": "need both classes"}
    X, y, groups, used = _xy(df, feature_names)
    rf = _random_forest()
    dummy = DummyClassifier(strategy="stratified", random_state=42)
    return {
        "n": int(len(df)),
        "n_compounds": int(df["key"].nunique()),
        "positives": int(y.sum()),
        "features": len(used),
        "random_forest": _cv_scores(X, y, groups, rf),
        "dummy": _cv_scores(X, y, groups, dummy),
    }


def oof_predictions(df: pd.DataFrame, feature_names=FEATURE_NAMES):
    """Out-of-fold probabilities from the same grouped CV used for scoring."""
    X, y, groups, _ = _xy(df, feature_names)
    X = np.asarray(X)
    n_splits = max(2, min(5, int(pd.Series(y).value_counts().min())))
    cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=42)
    prob = np.full(len(y), np.nan)
    for train, test in cv.split(X, y, groups):
        X_train, X_test = _impute(X[train], X[test])
        fitted = _random_forest().fit(X_train, y[train])
        prob[test] = fitted.predict_proba(X_test)[:, 1]
    return y, prob


def feature_importance(df: pd.DataFrame, feature_names=FEATURE_NAMES) -> pd.Series:
    if df.empty or df["label"].nunique() < 2:
        return pd.Series(dtype=float)
    X, y, _, used = _xy(df, feature_names)
    X = X.fillna(X.median())  # descriptive fit on all rows, not scored
    model = _random_forest().fit(X, y)
    return pd.Series(model.feature_importances_, index=used).sort_values(
        ascending=False
    )
