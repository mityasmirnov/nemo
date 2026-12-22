"""Parity fixture for the Rust spline scorer: 200 rows of the nine numbers (random, on the knots, at / around both ends of every range, far outside, NaN)
with the scores of the Python reference (nemo.load_open('0.3') and '0.2'). Deterministic.
  python3 make_v03_fixture.py [OUT.tsv = ../nemo-core/tests/fixtures/v03_parity.tsv]
Columns: the nine numbers in model order (nan = missing), score_v0.3, score_v0.2 (shortest round-trip floats)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import nemo  # noqa: E402

out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "nemo-core/tests/fixtures/v03_parity.tsv"
m3, m2 = nemo.load_open("0.3"), nemo.load_open("0.2"); F = m3.features; assert F == m2.features; sp = m3.spline; k = sp["degree"]
rng = np.random.default_rng(20261222); N = 200
rand = {"log_stop": lambda: rng.uniform(0, 9.8), "log_exon_len": lambda: rng.uniform(2.0, 9.5), "n_junc_down": lambda: float(rng.integers(0, 32)), "frac_cds": lambda: rng.uniform(0, 1), "log2tpm": lambda: rng.uniform(-1, 13)}


def random_row():
    r = {f: rand[f]() for f in sp["continuous"]}; r.update({f: float(rng.integers(0, 2)) for f in sp["binary"]}); return {f: r[f] for f in F}


rows = []
for f in sp["continuous"]:                       # special values of every continuous number, the others random
    t = sp["knots"][f]; lo, hi = t[k], t[-k - 1]
    for v in [lo, hi, lo - 1.0, hi + 1.0, lo - 1e-9, hi + 1e-9, np.nextafter(lo, hi), np.nextafter(hi, lo), -1e3, 1e3] + list(t[k + 1:-k - 1]):
        r = random_row(); r[f] = float(v); rows.append(r)
for f in F:                                      # one missing number at a time, then everything missing
    r = random_row(); r[f] = np.nan; rows.append(r)
rows.append({f: np.nan for f in F})
for f in sp["binary"]:                           # both flag values on the median-ish continuous numbers
    for v in (0.0, 1.0):
        r = {g: m3.medians[g] for g in F}; r[f] = v; rows.append(r)
n_special = len(rows)
while len(rows) < N: rows.append(random_row())
arr = pd.DataFrame(rows[:N], columns=F).to_numpy(float).copy(); arr[rng.choice(np.arange(n_special, N), 20, replace=False), rng.integers(0, len(F), 20)] = np.nan   # 20 random missing cells in the random rows
d = pd.DataFrame(arr, columns=F)


def score(m):                                    # = NemoSpline.score / Nemo.score after nemo.model.design: median fill, then intercept + basis @ coef
    A = d.fillna(m.medians)[m.features].to_numpy(float)
    return m.intercept + (m.basis(A) if hasattr(m, "basis") else A) @ m.coef


d["score_v0.3"] = score(m3); d["score_v0.2"] = score(m2)
out.parent.mkdir(parents=True, exist_ok=True)
with open(out, "w") as fo:
    fo.write("\t".join(d.columns) + "\n")
    for r in d.itertuples(index=False): fo.write("\t".join(repr(float(v)) for v in r) + "\n")
print(f"{len(d)} rows -> {out}; {int(d[F].isna().any(axis=1).sum())} rows with a missing number; score range v0.3 {d['score_v0.3'].min():.4f} .. {d['score_v0.3'].max():.4f}")
