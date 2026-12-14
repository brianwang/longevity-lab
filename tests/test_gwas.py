import gzip

import pandas as pd

from longevity_lab.gwas import bmi_instruments, build_mr_inputs
from longevity_lab.mr import run_mr

BMI = """CHR\tPOS\tSNP\tTested_Allele\tOther_Allele\tFreq_Tested_Allele_in_HRS\tBETA\tSE\tP\tN
1\t100\trs1\tA\tG\t0.3\t0.05\t0.01\t1e-10\t500000
1\t200\trs2\tC\tT\t0.4\t0.04\t0.01\t1e-9\t500000
2\t300\trs3\tG\tA\t0.2\t0.03\t0.01\t1e-8\t500000
2\t2000300\trs4\tT\tC\t0.3\t0.02\t0.01\t2e-8\t500000
3\t400\trs5\tA\tC\t0.6\t0.01\t0.01\t0.5\t500000
"""

OUTCOME = """SNP\tChr\tPosition\tEA\tNEA\tEAF\tBeta\tSE\tP-value\tEffective_N
1:100\t1\t100\ta\tg\t0.30\t0.02\t0.01\t0.05\t30000
1:200\t1\t200\tc\tt\t0.40\t0.01\t0.01\t0.3\t30000
2:300\t2\t300\tg\ta\t0.20\t0.03\t0.01\t0.01\t30000
2:2000300\t2\t2000300\tt\tc\t0.30\t0.01\t0.01\t0.2\t30000
"""


def _gz(path, text):
    with gzip.open(path, "wt") as fh:
        fh.write(text)


def test_build_mr_inputs_prunes_and_matches(tmp_path):
    bmi = tmp_path / "bmi.txt.gz"
    longevity = tmp_path / "longevity.txt.gz"
    _gz(bmi, BMI)
    _gz(longevity, OUTCOME)

    exposure, outcome, info = build_mr_inputs(bmi, longevity)

    assert list(exposure["snp"]) == ["rs1", "rs3", "rs4"]  # rs2 is within 1 Mb of rs1
    assert len(outcome) == 3
    assert info["matched_in_outcome"] == 3
    assert info["mean_f"] > 1
    assert run_mr(exposure, outcome)["n_snps"] == 3


def test_tied_p_values_break_by_strength_not_row_order(tmp_path):
    """Source P values are rounded; the stronger SNP must win in either order."""
    header = "CHR\tPOS\tSNP\tTested_Allele\tOther_Allele\tFreq_Tested_Allele_in_HRS\tBETA\tSE\tP\tN\n"
    weak = "5\t500000\trsWeak\tA\tG\t0.3\t0.02\t0.01\t1e-9\t500000\n"
    strong = "5\t100\trsStrong\tA\tG\t0.3\t0.05\t0.01\t1e-9\t500000\n"
    path = tmp_path / "bmi.txt.gz"
    _gz(path, header + weak + strong)
    assert list(bmi_instruments(path)["snp"]) == ["rsStrong"]

    _gz(path, header + strong + weak)
    assert list(bmi_instruments(path)["snp"]) == ["rsStrong"]
