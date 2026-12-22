"""Python side of the speed table: vectorised numpy (features + score per transcript, structures preloaded) and scalar (nemo.nmdnemo per row).
  python3 bench_python.py GTF GENE_INPUTS MODEL IDS K [REPEATS=5]   single thread, OMP_NUM_THREADS=1"""
import gzip, json, re, sys, time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import nemo  # noqa: E402

gtf, genes, model, ids, K = sys.argv[1:6]; K = int(K); REP = int(sys.argv[6]) if len(sys.argv) > 6 else 5
want = {l.strip().split(".")[0] for l in open(ids) if l.strip()}
t0 = time.perf_counter(); S = nemo.load_structures(gtf, want); t_parse = time.perf_counter() - t0
gid = {}
op = gzip.open if gtf.endswith(".gz") else open
with op(gtf, "rt") as fh:
    for line in fh:
        if line[0] == "#" or "\ttranscript\t" not in line: continue
        a = line.split("\t", 8)[8]; t = re.search(r'transcript_id "(ENST[R0-9]+)', a)
        if t and t.group(1) in want: gid[t.group(1)] = re.search(r'gene_id "([^"]+)"', a).group(1)
G = pd.read_csv(genes, sep="\t").set_index("gene_id"); MJ = json.load(open(model)); FE, coef, icpt, med = MJ["features"], MJ["coef"], MJ["intercept"], MJ["medians"]
M = nemo.Nemo.from_dict(MJ); SPLINE = "spline" in MJ   # v0.3 (spline key): NemoSpline, intercept + basis(A) @ coef


def vectorised():
    n_rows = 0
    for t in sorted(S):
        st = S[t]; L = st.cds_len; g = G.loc[gid[t]] if gid.get(t) in G.index else None; lo = float(g.loeuf) if g is not None and "loeuf" in G.columns else np.nan; tp = float(g.log2tpm) if g is not None else np.nan
        p = np.arange(1, L - 2, K); tx = st.cds_start_tx + p - 1; ends = np.cumsum(st.exon_lens); n = len(ends); ex = np.searchsorted(ends, tx); lj = int(ends[-2]) if n > 1 else 0; d = lj - tx
        ok = ex < n; p, tx, ex, d = p[ok], tx[ok], ex[ok], d[ok]
        X = {"log_stop": np.log(p), "last_exon": ((n > 1) & (ex == n - 1)).astype(float), "within_50": ((n > 1) & (ex < n - 1) & (d > 0) & (d <= 50)).astype(float), "single_exon": np.full(len(p), float(n == 1)), "start_prox": (p < 150).astype(float),
             "d_last": np.sign(d) * np.log1p(np.abs(d)), "log_exon_len": np.log(np.asarray(st.exon_lens)[ex]), "n_junc_down": np.minimum(n - 1 - ex, 30).astype(float), "frac_cds": p / L, "loeuf": np.full(len(p), lo), "log2tpm": np.full(len(p), tp)}
        if SPLINE: sc = M.intercept + M.basis(np.column_stack([np.where(np.isfinite(X[f]), X[f], med[f]) for f in FE])) @ M.coef
        else: sc = icpt + sum(coef[i] * np.where(np.isnan(X[f]), med[f], X[f]) for i, f in enumerate(FE))
        n_rows += len(sc)
    return n_rows


times = []
for _ in range(REP):
    t0 = time.perf_counter(); n = vectorised(); times.append(time.perf_counter() - t0)
sc_ids = sorted(S)[:300]; rows = [(t, p) for t in sc_ids for p in range(1, S[t].cds_len - 2, K)][:3000]; m = M; ts = []
for _ in range(3):
    t0 = time.perf_counter(); [nemo.nmdnemo(S[t], p, 0.5, 3.0, m) for t, p in rows]; ts.append(time.perf_counter() - t0)
print(json.dumps({"gtf_parse_s": t_parse, "rows_vectorised": n, "vectorised_median_s": float(np.median(times)), "vectorised_rows_per_s": n / float(np.median(times)), "scalar_rows": len(rows), "scalar_median_s": float(np.median(ts)), "scalar_rows_per_s": len(rows) / float(np.median(ts))}))
