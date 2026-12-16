"""Parity of the pyo3 library with the Python oracle (rows of tools/make_oracle.py) and speed through the batch call.
  python -m pytest or: python test_parity.py GTF GENE_INPUTS MODEL IDS ORACLE   (K = 7 positions 1, 8, 15 ...)"""
import sys, time

import nemo_rs
import numpy as np
import pandas as pd


def run(gtf, genes, model, ids, oracle, tol=1e-9):
    want = [l.strip() for l in open(ids) if l.strip()]
    t0 = time.perf_counter(); S = nemo_rs.load_gtf_structures(gtf, want); t_parse = time.perf_counter() - t0
    G = pd.read_csv(genes, sep="\t").set_index("gene_id"); m = nemo_rs.Nemo.from_file(model); O = pd.read_csv(oracle, sep="\t")
    got = []; t0 = time.perf_counter(); n = 0
    for tx, gid, name, lens, cs, cl in S:
        g = G.loc[gid] if gid in G.index else None; lo = float(g.loeuf) if g is not None else float("nan"); tp = float(g.log2tpm) if g is not None else float("nan")
        stops = list(range(1, cl - 2, 7)); sc = m.score_stops(lens, cs, cl, stops, lo, tp); n += len(stops)
        got.append(pd.DataFrame({"transcript_id": tx, "stop_cds_nt": stops, "rs": sc}))
    dt = time.perf_counter() - t0; R = pd.concat(got); M = O.merge(R, on=["transcript_id", "stop_cds_nt"], how="outer", indicator=True); both = M[M._merge == "both"]; d = (both.score - both.rs).abs()
    res = {"rows_oracle": len(O), "rows_rs": len(R), "matched": len(both), "one_side": int((M._merge != "both").sum()), "max_abs_diff": float(d.max()), "over_tol": int((d > tol).sum()), "parse_s": t_parse, "score_s": dt, "rows_per_s": n / dt}
    print(res); assert res["one_side"] == 0 and res["over_tol"] == 0
    return res


def test_small():
    import os
    b = os.environ.get("NEMO_PARITY_DIR"); 
    if not b: return
    run(f"{b}/gencode.v50.basic.annotation.gtf", f"{b}/../nemo_stage_2026-12-16/pkg/nemo_gene_inputs.tsv", os.environ["NEMO_MODEL"], f"{b}/mane_ids_small.txt", f"{b}/oracle_small.tsv")


if __name__ == "__main__":
    run(*sys.argv[1:6])
