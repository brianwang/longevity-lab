import numpy as np
import pandas as pd

from longevity_lab.chem import featurize, fingerprint
from longevity_lab.drugage import compound_level, load
from longevity_lab.model import evaluate_dataset
from longevity_lab.mr import harmonize, ivw

FIXTURE = """compound_name,cas_number,species,strain,dosage,avg_lifespan_change,max_lifespan_change,gender,significance,pubmed_id
Ethanol,64-17-5,Worm,x,2%,10,,F,S,1
Aspirin,50-78-2,Worm,x,1%,-5,,F,NS,2
"""


def test_featurize_ethanol():
    row = featurize("CCO")
    assert row is not None
    assert abs(row["MolWt"] - 46.07) < 0.5
    assert row["HeavyAtomCount"] == 3


def test_fingerprint_shape():
    bits = fingerprint("CCO")
    assert bits is not None
    assert len(bits) == 2048
    assert sum(bits.values()) > 0


def test_drugage_clean(tmp_path):
    path = tmp_path / "drugage.csv"
    path.write_text(FIXTURE)
    df = load(path)
    assert df["avg_change"].tolist() == [10.0, -5.0]
    aggregated = compound_level(df)
    assert set(aggregated["label"]) == {1, 0}


def test_ivw_recovers_effect():
    b_exp = np.array([0.2, 0.3, 0.4, 0.5, 0.25])
    se_exp = np.array([0.02] * 5)
    b_out = 0.3 * b_exp
    se_out = np.array([0.03] * 5)
    result = ivw(b_exp, b_out, se_exp, se_out)
    assert abs(result["estimate"] - 0.3) < 1e-6


def test_harmonize_flips_swapped_alleles():
    exposure = pd.DataFrame(
        {"snp": ["rs1"], "beta": [0.2], "se": [0.02], "ea": ["A"], "oa": ["G"], "eaf": [0.3]}
    )
    outcome = pd.DataFrame(
        {"snp": ["rs1"], "beta": [0.06], "se": [0.03], "ea": ["G"], "oa": ["A"], "eaf": [0.7]}
    )
    merged = harmonize(exposure, outcome)
    assert len(merged) == 1
    assert merged["beta_out"].iloc[0] == -0.06


def test_evaluate_dataset_accepts_dataframe():
    rng = np.random.default_rng(0)
    n = 20
    df = pd.DataFrame(
        {
            "a": rng.normal(size=n),
            "b": rng.normal(size=n),
            "key": [f"c{i // 2}" for i in range(n)],
            "label": [0, 1] * (n // 2),
        }
    )
    result = evaluate_dataset(df, feature_names=["a", "b"])
    assert result["n"] == n
    assert result["random_forest"]["folds"] >= 2
