"""Reproduction of the public test vector (synthetic stops on GENCODE v50 MANE Select transcripts) and a hand-checked example."""
from pathlib import Path

import numpy as np
import pandas as pd

import nemo

TV = pd.read_csv(Path(__file__).parent / "test_vector.tsv", sep="\t")


def test_score_from_filled_numbers_matches_expected():
    m = nemo.load_open("0.2")
    X = TV[[f"xfill_{f}" for f in m.features]].to_numpy(float)
    assert np.allclose(m.intercept + X @ np.asarray(m.coef), TV.nmdnemo_score, rtol=0, atol=1e-9)


def test_missing_numbers_use_the_medians():
    m = nemo.load_open("0.2")
    X = TV[[f"x_{f}" for f in m.features]].rename(columns=lambda c: c[2:])
    filled = X.fillna(pd.Series(m.medians))[m.features].to_numpy(float)
    assert np.allclose(filled, TV[[f"xfill_{f}" for f in m.features]].to_numpy(float), atol=1e-12)


def test_rules_are_covered_by_the_vector():
    assert TV.x_within_50.sum() > 0 and TV.x_last_exon.sum() > 0 and TV.x_start_prox.sum() > 0 and TV.x_single_exon.sum() > 0


def test_stop_outside_cds_is_none():
    S = nemo.Structure((180, 120, 150, 140, 200, 410), 60, 900)
    assert nemo.nmdnemo(S, 899) is None and nemo.nmdnemo(S, 0) is None


def test_v03_is_the_default_and_reproduces_the_vector():
    m = nemo.load_open()
    assert m.version == "nemo-spline-0.3" and nemo.load_open("0.2").version == "nemo-sparse-0.2"
    frame = TV[[f"x_{f}" for f in m.features]].rename(columns=lambda c: c[2:])           # numbers with their gaps: score() fills the v0.3 medians itself
    d = pd.DataFrame({"f_stop_cds_nt": np.exp(frame.log_stop), "f_last_exon": frame.last_exon, "f_within_50nt": frame.within_50, "f_single_exon": frame.single_exon,
                      "f_start_proximal": frame.start_prox, "f_ptc_exon_len": np.exp(frame.log_exon_len), "f_n_junctions_downstream": frame.n_junc_down, "f_frac_cds": frame.frac_cds,
                      "g_loeuf": np.nan, "g_log2tpm": frame.log2tpm, "f_d_last_junction": 0.0})
    assert np.allclose(m.score(d), TV.nmdnemo_score_v03, rtol=0, atol=1e-12)
    full = ~frame.isna().any(axis=1).to_numpy()                                              # rows without a gap: the formula itself
    assert full.sum() > 100 and np.allclose(m.intercept + m.basis(frame[m.features].to_numpy(float)[full]) @ np.asarray(m.coef), TV.nmdnemo_score_v03[full], rtol=0, atol=1e-12)


def test_spline_basis_properties():
    from nemo.model import bspline_basis
    m = nemo.load_open(); t = np.asarray(m.spline["knots"]["log_stop"]); k = m.spline["degree"]; lo, hi = t[k], t[-k - 1]
    x = np.concatenate([np.linspace(lo, hi, 50), [lo - 3, hi + 3]]); B = bspline_basis(x, t, k)
    assert B.shape == (len(x), len(t) - k - 2) and (B >= -1e-15).all() and (B.sum(1) <= 1 + 1e-12).all()
    assert np.allclose(bspline_basis([lo - 3], t, k), bspline_basis([lo], t, k)) and np.allclose(bspline_basis([hi + 3], t, k), bspline_basis([hi], t, k))   # constant extrapolation


def test_v02_unchanged_and_in_the_package():
    S = nemo.Structure((180, 120, 150, 140, 200, 410), 60, 900); m2 = nemo.load_open("0.2")
    assert round(nemo.nmdnemo(S, 400, log2tpm=4.1, model=m2), 3) == 0.59 and round(nemo.nmdnemo(S, 860, log2tpm=4.1, model=m2), 3) == 0.344
