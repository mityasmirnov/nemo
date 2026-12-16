"""Reproduction of the public test vector (synthetic stops on GENCODE v50 MANE Select transcripts) and a hand-checked example."""
from pathlib import Path

import numpy as np
import pandas as pd

import nemo

TV = pd.read_csv(Path(__file__).parent / "test_vector.tsv", sep="\t")


def test_score_from_filled_numbers_matches_expected():
    m = nemo.load_open()
    X = TV[[f"xfill_{f}" for f in nemo.FEATURES]].to_numpy(float)
    assert np.allclose(m.intercept + X @ np.asarray(m.coef), TV.nmdnemo_score, rtol=0, atol=1e-9)


def test_missing_numbers_use_the_medians():
    m = nemo.load_open()
    X = TV[[f"x_{f}" for f in nemo.FEATURES]].rename(columns=lambda c: c[2:])
    filled = X.fillna(pd.Series(m.medians))[nemo.FEATURES].to_numpy(float)
    assert np.allclose(filled, TV[[f"xfill_{f}" for f in nemo.FEATURES]].to_numpy(float), atol=1e-12)


def test_rules_are_covered_by_the_vector():
    assert TV.x_within_50.sum() > 0 and TV.x_last_exon.sum() > 0 and TV.x_start_prox.sum() > 0 and TV.x_single_exon.sum() > 0


def test_stop_outside_cds_is_none():
    S = nemo.Structure((180, 120, 150, 140, 200, 410), 60, 900)
    assert nemo.nmdnemo(S, 899) is None and nemo.nmdnemo(S, 0) is None
