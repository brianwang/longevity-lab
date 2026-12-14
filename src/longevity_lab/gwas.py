"""Real two-sample MR inputs from public GWAS Catalog summary statistics.

Both datasets are GRCh37 and need no token:

- exposure: BMI, Yengo et al. 2018 (GCST006900), ~700k Europeans
- outcome:  longevity past the 90th survival percentile, Deelen et al. 2019
  (GCST008598), 11,262 cases / 25,483 controls

The files are large, so they are downloaded once into data/raw/gwas/ and never
committed. Instruments are distance-pruned rather than LD-clumped: this avoids
an LD reference panel but is coarser than PLINK/GCTA clumping.
"""

from __future__ import annotations

import gzip
from bisect import bisect_left, insort
from pathlib import Path

import numpy as np
import pandas as pd
import requests

BMI_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
    "GCST006001-GCST007000/GCST006900/"
    "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz"
)
LONGEVITY_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
    "GCST008001-GCST009000/GCST008598/Results_90th_percentile.txt.gz"
)
GWAS_DIR = Path("data/raw/gwas")
BMI_PATH = GWAS_DIR / "bmi_gcst006900.txt.gz"
LONGEVITY_PATH = GWAS_DIR / "longevity_gcst008598.txt.gz"

P_MAX = 5e-8
WINDOW = 1_000_000  # base pairs; coarser than LD clumping, stated as a limit


def download(url: str, path: Path = None, min_bytes: int = 10_000_000) -> Path:
    """Download once and reuse; summary statistics are hundreds of MB."""
    path = path or (GWAS_DIR / url.rsplit("/", 1)[-1])
    if path.exists() and path.stat().st_size > min_bytes:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {path.name} ...")
    with requests.get(url, stream=True, timeout=(30, 300)) as r:
        r.raise_for_status()
        tmp = path.with_suffix(path.suffix + ".part")
        with tmp.open("wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
        tmp.replace(path)
    print(f"  {path} ({path.stat().st_size / 1e6:.0f} MB)")
    return path


def bmi_instruments(
    path: Path = BMI_PATH, p_max: float = P_MAX, window: int = WINDOW
) -> pd.DataFrame:
    """Genome-wide significant BMI SNPs, greedily pruned by distance."""
    df = pd.read_csv(
        path,
        sep="\t",
        compression="gzip",
        dtype={"CHR": str},
    )
    df = df.rename(
        columns={
            "Freq_Tested_Allele_in_HRS": "eaf",
            "Tested_Allele": "ea",
            "Other_Allele": "oa",
            "BETA": "beta",
            "SE": "se",
            "SNP": "snp",
            "POS": "pos",
            "CHR": "chr",
        }
    )
    df = df.loc[df["P"] < p_max, ["snp", "chr", "pos", "ea", "oa", "eaf", "beta", "se", "P"]]
    df = df.dropna(subset=["beta", "se", "eaf"])

    kept: list[pd.Series] = []
    by_chr: dict[str, list[int]] = {}
    # Source P values are rounded to two significant digits, so ties are
    # common. Break them by stronger z, then position, to make pruning
    # deterministic regardless of pandas' sort implementation.
    df["z2"] = (df["beta"] / df["se"]) ** 2
    df = df.sort_values(
        ["P", "z2", "chr", "pos"], ascending=[True, False, True, True]
    )
    for row in df.itertuples():
        positions = by_chr.setdefault(row.chr, [])
        i = bisect_left(positions, row.pos)
        near = False
        if i < len(positions) and positions[i] - row.pos < window:
            near = True
        if i > 0 and row.pos - positions[i - 1] < window:
            near = True
        if not near:
            kept.append(
                pd.Series(
                    {
                        "snp": row.snp,
                        "chr": row.chr,
                        "pos": int(row.pos),
                        "ea": row.ea,
                        "oa": row.oa,
                        "eaf": float(row.eaf),
                        "beta": float(row.beta),
                        "se": float(row.se),
                    }
                )
            )
            insort(positions, row.pos)
    return pd.DataFrame(kept).reset_index(drop=True)


def longevity_rows(
    keys: set[str], path: Path = LONGEVITY_PATH
) -> pd.DataFrame:
    """Stream the outcome file, keeping SNPs whose CHR:POS is in keys."""
    parts = []
    for chunk in pd.read_csv(
        path, sep="\t", compression="gzip", chunksize=500_000,
        dtype={"Chr": str},
    ):
        key = chunk["Chr"] + ":" + chunk["Position"].astype(str)
        hit = chunk.loc[key.isin(keys)]
        if not hit.empty:
            hit = hit.assign(key=key[key.isin(keys)])
            parts.append(hit)
    if not parts:
        return pd.DataFrame(
            columns=["key", "EA", "NEA", "EAF", "Beta", "SE", "P-value"]
        )
    return pd.concat(parts).drop_duplicates("key").reset_index(drop=True)


def build_mr_inputs(
    bmi_path: Path = BMI_PATH, longevity_path: Path = LONGEVITY_PATH
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Return (exposure, outcome, info) ready for longevity_lab.mr.run_mr."""
    instruments = bmi_instruments(bmi_path)
    instruments["key"] = instruments["chr"] + ":" + instruments["pos"].astype(str)
    outcome = longevity_rows(set(instruments["key"]), longevity_path)
    merged = instruments.merge(outcome, on="key", how="inner")

    exposure = merged[["snp", "beta", "se", "ea", "oa", "eaf"]].copy()
    outcome_df = pd.DataFrame(
        {
            "snp": merged["snp"],
            "beta": merged["Beta"],
            "se": merged["SE"],
            "ea": merged["EA"],
            "oa": merged["NEA"],
            "eaf": merged["EAF"],
        }
    )
    info = {
        "instruments": int(len(instruments)),
        "matched_in_outcome": int(len(merged)),
        "mean_f": float(np.mean(merged["beta"] ** 2 / merged["se"] ** 2)),
        "min_f": float(np.min(merged["beta"] ** 2 / merged["se"] ** 2)),
        "median_f": float(np.median(merged["beta"] ** 2 / merged["se"] ** 2)),
    }
    return exposure, outcome_df, info


def load_real(
    bmi_path: Path = None, longevity_path: Path = None
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Download if needed, then build MR inputs."""
    bmi_path = bmi_path or download(BMI_URL, BMI_PATH)
    longevity_path = longevity_path or download(LONGEVITY_URL, LONGEVITY_PATH)
    return build_mr_inputs(bmi_path, longevity_path)
