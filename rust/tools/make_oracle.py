"""Python oracle for the Rust scan: stops at CDS positions 1, 1+K, 1+2K, ... of the listed transcripts, scored with the reference model.
  python3 make_oracle.py GTF.gtf[.gz] GENE_INPUTS.tsv MODEL.json IDS.txt K OUT.tsv
Output columns: transcript_id, stop_cds_nt, score (shortest round-trip float). Uses the Python package `nemo` (the reference)."""
import gzip, json, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import nemo  # noqa: E402

gtf, genes, model, ids, K, out = sys.argv[1:7]; K = int(K)
want = {l.strip().split(".")[0] for l in open(ids) if l.strip()}
S = nemo.load_structures(gtf, want)
MJ = json.load(open(model)); FE = MJ["features"]; M = nemo.Nemo.from_dict(MJ) if FE == nemo.FEATURES else None; coef = MJ["coef"]; icpt = MJ["intercept"]; med = MJ["medians"]; G = pd.read_csv(genes, sep="\t").set_index("gene_id")
# gene id per transcript from the GTF
gid = {}
op = gzip.open if gtf.endswith(".gz") else open
import re
with op(gtf, "rt") as fh:
    for line in fh:
        if line[0] == "#" or "\ttranscript\t" not in line: continue
        a = line.split("\t", 8)[8]; t = re.search(r'transcript_id "(ENST[R0-9]+)', a)
        if t and t.group(1) in want: gid[t.group(1)] = re.search(r'gene_id "([^"]+)"', a).group(1)
with open(out, "w") as fo:
    fo.write("transcript_id\tstop_cds_nt\tscore\n")
    for t in sorted(S):
        st = S[t]; L = st.cds_len; g = G.loc[gid[t]] if gid.get(t) in G.index else None
        lo = float(g.loeuf) if g is not None and "loeuf" in G.columns else np.nan; tp = float(g.log2tpm) if g is not None else np.nan
        p = np.arange(1, L - 2, K); tx = st.cds_start_tx + p - 1; ends = np.cumsum(st.exon_lens); n = len(ends); ex = np.searchsorted(ends, tx); lj = int(ends[-2]) if n > 1 else 0; d = lj - tx
        ok = ex < n; p, tx, ex, d = p[ok], tx[ok], ex[ok], d[ok]
        X = {"log_stop": np.log(p), "last_exon": ((n > 1) & (ex == n - 1)).astype(float), "within_50": ((n > 1) & (ex < n - 1) & (d > 0) & (d <= 50)).astype(float), "single_exon": np.full(len(p), float(n == 1)),
             "start_prox": (p < 150).astype(float), "d_last": np.sign(d) * np.log1p(np.abs(d)), "log_exon_len": np.log(np.asarray(st.exon_lens)[ex]), "n_junc_down": np.minimum(n - 1 - ex, 30).astype(float), "frac_cds": p / L,
             "loeuf": np.full(len(p), lo), "log2tpm": np.full(len(p), tp)}
        sc = icpt + sum(coef[i] * np.where(np.isnan(X[f]), med[f], X[f]) for i, f in enumerate(FE))
        for a, b in zip(p, sc): fo.write(f"{t}\t{a}\t{float(b)!r}\n")
