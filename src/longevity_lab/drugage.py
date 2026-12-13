"""Load and clean the DrugAge database of lifespan-extending interventions.

Canonical source: https://genomics.senescence.info/drugs/
The canonical host was unreachable over TLS when this repo was created, so the
download falls back to a public GitHub mirror. Raw data is never committed.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

MIRRORS = (
    "https://raw.githubusercontent.com/open-genes/open-genes-api/main/scripts/durgage/drugage.csv",
    "https://raw.githubusercontent.com/open-genes/open-genes-api/master/scripts/durgage/drugage.csv",
)
RAW = Path("data/raw/drugage.csv")


def download(path: Path = RAW, timeout: int = 30) -> Path:
    """Download the DrugAge CSV once; return the local path."""
    import requests

    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.stat().st_size > 1000:
        return path
    last: Exception | None = None
    for url in MIRRORS:
        try:
            r = requests.get(url, timeout=timeout)
            r.raise_for_status()
            path.write_bytes(r.content)
            return path
        except Exception as exc:  # noqa: BLE001 - report the last failure
            last = exc
    raise RuntimeError(f"could not download DrugAge: {last}")


def _number(value) -> float:
    if pd.isna(value):
        return float("nan")
    text = str(value).strip().replace("%", "").replace(",", "")
    match = re.search(r"-?\d+(?:\.\d+)?", text)
    return float(match.group()) if match else float("nan")


def load(path: Path = RAW) -> pd.DataFrame:
    """Read DrugAge and normalise the columns used downstream."""
    df = pd.read_csv(path, encoding="utf-8", encoding_errors="replace")
    df.columns = [str(c).strip() for c in df.columns]
    df = df.loc[:, ~df.columns.str.startswith("Unnamed")]

    df["compound"] = df["compound_name"].astype(str).str.strip()
    cas = df["cas_number"].fillna("").astype(str).str.strip()
    df["cas"] = cas.where(~cas.str.lower().isin(("", "nan")))
    df["key"] = df["cas"].fillna(df["compound"].str.lower())

    df["avg_change"] = df["avg_lifespan_change"].map(_number)
    df["max_change"] = df["max_lifespan_change"].map(_number)
    df["species"] = df["species"].astype(str).str.strip()
    df["significant"] = (
        df["significance"].astype(str).str.strip().str.upper().eq("S")
    )
    return df


def compound_level(df: pd.DataFrame, min_studies: int = 1) -> pd.DataFrame:
    """Aggregate records to one row per (compound, species).

    Label is 1 when the median reported average-lifespan change is positive.
    Using the median keeps a single extreme dosage from deciding the label.
    """
    good = df.dropna(subset=["avg_change"])
    out = good.groupby(["key", "species"], dropna=False).agg(
        compound=("compound", "first"),
        cas=("cas", "first"),
        n_studies=("avg_change", "size"),
        median_change=("avg_change", "median"),
        max_change=("avg_change", "max"),
        any_significant=("significant", "any"),
    ).reset_index()
    out["label"] = (out["median_change"] > 0).astype(int)
    return out[out["n_studies"] >= min_studies].reset_index(drop=True)
