import numpy as np
import pandas as pd

from longevity_lab.chem import featurize, fingerprint
from longevity_lab.drugage import compound_level, load
from longevity_lab.model import _impute, evaluate_dataset
from longevity_lab.mr import harmonize, ivw, run_mr

FIXTURE = """compound_name,cas_number,species,strain,dosage,avg_lifespan_change,max_lifespan_change,gender,significance,pubmed_id
Ethanol,64-17-5,Worm,x,2%,10,15,F,S,1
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
    ethanol = aggregated[aggregated["compound"] == "Ethanol"].iloc[0]
    assert ethanol["max_change"] == 15.0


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


def test_impute_uses_training_median_only():
    train = np.array([[1.0], [np.nan], [3.0]])
    test = np.array([[np.nan], [100.0]])
    filled_train, filled_test = _impute(train, test)
    assert filled_train[1, 0] == 2.0
    assert filled_test[0, 0] == 2.0
    assert filled_test[1, 0] == 100.0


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


def _mr_frames(b_exp, b_out, se_exp=0.02, se_out=0.03):
    n = len(b_exp)
    cols = {"snp": [f"rs{i}" for i in range(n)], "ea": "A", "oa": "G", "eaf": 0.3}
    exposure = pd.DataFrame({"beta": b_exp, "se": se_exp, **cols})
    outcome = pd.DataFrame({"beta": b_out, "se": se_out, **cols})
    return exposure, outcome


def test_egger_flags_directional_pleiotropy():
    b_exp = np.array([0.2, 0.3, 0.4, 0.5, 0.25, 0.35, 0.45, 0.15, 0.28, 0.33, 0.22, 0.38])
    b_out = 0.3 * b_exp + 0.05  # constant directional pleiotropy
    result = run_mr(*_mr_frames(b_exp, b_out))
    assert result["egger"]["intercept_p"] < 1e-3
    assert abs(result["egger"]["estimate"] - 0.3) < 0.02
    assert result["ivw"]["estimate"] > 0.35  # IVW is inflated by the pleiotropy


def test_weighted_median_resists_one_outlier():
    b_exp = np.full(11, 0.2)
    b_out = np.full(11, 0.06)
    b_out[-1] = 0.6  # 10x ratio on a single SNP
    result = run_mr(*_mr_frames(b_exp, b_out))
    assert abs(result["weighted_median"]["estimate"] - 0.3) < 1e-9
    assert result["ivw"]["estimate"] > 0.35


def test_harmonize_drops_ambiguous_palindromic_snp():
    cols = {"snp": ["rs1"], "beta": [0.2], "se": [0.02], "ea": ["A"], "oa": ["T"]}
    exposure = pd.DataFrame({**cols, "eaf": [0.3]})
    outcome = pd.DataFrame({**cols, "eaf": [0.5]})  # strand cannot be resolved
    assert harmonize(exposure, outcome).empty
