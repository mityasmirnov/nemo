"""Python oracle for the Rust scan: stops at CDS positions 1, 1+K, 1+2K, ... of the listed transcripts, scored with the reference model.
  python3 make_oracle.py GTF.gtf[.gz] GENE_INPUTS.tsv MODEL.json IDS.txt K OUT.tsv
MODEL.json is the model argument: a linear file (v0.1 / v0.2: sum coef x value) or a spline file (v0.3, "spline" key: nemo.model.NemoSpline, scored in chunks of
about 300,000 rows as intercept + basis(A) @ coef). Output columns: transcript_id, stop_cds_nt, score (shortest round-trip float). Uses the Python package `nemo`
(the reference). Timings (parse / features / score / write, rows per second) go to stderr as one JSON line."""
import gzip, json, sys, time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import nemo  # noqa: E402

gtf, genes, model, ids, K, out = sys.argv[1:7]; K = int(K)
want = {l.strip().split(".")[0] for l in open(ids) if l.strip()}
T = dict(parse=0.0, features=0.0, score=0.0, write=0.0); t0 = time.perf_counter()
S = nemo.load_structures(gtf, want); T["parse"] = time.perf_counter() - t0
MJ = json.load(open(model)); FE = MJ["features"]; SPLINE = "spline" in MJ; M = nemo.Nemo.from_dict(MJ) if SPLINE else None; coef = MJ["coef"]; icpt = MJ["intercept"]; med = MJ["medians"]; G = pd.read_csv(genes, sep="\t").set_index("gene_id")
# gene id per transcript from the GTF
gid = {}
op = gzip.open if gtf.endswith(".gz") else open
import re
with op(gtf, "rt") as fh:
    for line in fh:
        if line[0] == "#" or "\ttranscript\t" not in line: continue
        a = line.split("\t", 8)[8]; t = re.search(r'transcript_id "(ENST[R0-9]+)', a)
        if t and t.group(1) in want: gid[t.group(1)] = re.search(r'gene_id "([^"]+)"', a).group(1)
def flush(buf, fo):
    """score the buffered (transcript, positions, A) blocks with the spline model and write them"""
    t0 = time.perf_counter(); A = np.vstack([b[2] for b in buf]); sc = M.intercept + M.basis(A) @ M.coef; T["score"] += time.perf_counter() - t0; t0 = time.perf_counter(); i = 0
    for t, p, _ in buf:
        for a, b in zip(p, sc[i:i + len(p)]): fo.write(f"{t}\t{a}\t{float(b)!r}\n")
        i += len(p)
    T["write"] += time.perf_counter() - t0


n_rows = 0
with open(out, "w") as fo:
    fo.write("transcript_id\tstop_cds_nt\tscore\n"); buf, buf_n = [], 0
    for t in sorted(S):
        t0 = time.perf_counter(); st = S[t]; L = st.cds_len; g = G.loc[gid[t]] if gid.get(t) in G.index else None
        lo = float(g.loeuf) if g is not None and "loeuf" in G.columns else np.nan; tp = float(g.log2tpm) if g is not None else np.nan
        p = np.arange(1, L - 2, K); tx = st.cds_start_tx + p - 1; ends = np.cumsum(st.exon_lens); n = len(ends); ex = np.searchsorted(ends, tx); lj = int(ends[-2]) if n > 1 else 0; d = lj - tx
        ok = ex < n; p, tx, ex, d = p[ok], tx[ok], ex[ok], d[ok]
        X = {"log_stop": np.log(p), "last_exon": ((n > 1) & (ex == n - 1)).astype(float), "within_50": ((n > 1) & (ex < n - 1) & (d > 0) & (d <= 50)).astype(float), "single_exon": np.full(len(p), float(n == 1)),
             "start_prox": (p < 150).astype(float), "d_last": np.sign(d) * np.log1p(np.abs(d)), "log_exon_len": np.log(np.asarray(st.exon_lens)[ex]), "n_junc_down": np.minimum(n - 1 - ex, 30).astype(float), "frac_cds": p / L,
             "loeuf": np.full(len(p), lo), "log2tpm": np.full(len(p), tp)}
        n_rows += len(p)
        if SPLINE:   # as NemoSpline.score after design(): infinite or missing -> median, columns in model order
            buf.append((t, p, np.column_stack([np.where(np.isfinite(X[f]), X[f], med[f]) for f in FE]))); buf_n += len(p); T["features"] += time.perf_counter() - t0
            if buf_n >= 300_000: flush(buf, fo); buf, buf_n = [], 0
        else:
            sc = icpt + sum(coef[i] * np.where(np.isnan(X[f]), med[f], X[f]) for i, f in enumerate(FE)); T["score"] += time.perf_counter() - t0
            for a, b in zip(p, sc): fo.write(f"{t}\t{a}\t{float(b)!r}\n")
    if buf: flush(buf, fo)
print(json.dumps({"model": MJ.get("version"), "kind": "spline" if SPLINE else "linear", "rows": n_rows, **{k + "_s": round(v, 2) for k, v in T.items()}, "features_plus_score_rows_per_s": round(n_rows / (T["features"] + T["score"])) if T["features"] + T["score"] else None,
                  "score_only_rows_per_s": round(n_rows / T["score"]) if SPLINE else None}), file=sys.stderr)
