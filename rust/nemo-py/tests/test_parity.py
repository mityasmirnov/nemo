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
    for tx, gid, name, lens, cs, cl, _q in S:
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


def test_splice_and_stops_parity():
    """after_removal / mutant_stop / stop_status of the Rust library equal the Python reference on random cases."""
    import random, sys
    sys.path.insert(0, __import__("pathlib").Path(__file__).resolve().parents[3].as_posix())
    import nemo
    rng = random.Random(7); m = nemo.load_open(); r = nemo_rs.Nemo.from_json(__import__("json").dumps(m.to_dict()))
    for _ in range(3000):
        lens = tuple(rng.randint(30, 600) for _ in range(rng.randint(1, 8))); tot = sum(lens); c1 = rng.randint(1, max(1, tot // 4)); cl = rng.randint(30, tot - c1) // 3 * 3 + 3
        S = nemo.Structure(lens, c1, cl); a = rng.randint(1, tot); b = min(tot, a + rng.randint(0, 200))
        P = nemo.after_removal(S, a, b); assert nemo_rs.structure_after_removal(list(lens), c1, cl, a, b) == (list(P.exon_lens), P.cds_start_tx, P.cds_len)
        p = rng.randint(1, max(1, P.cds_len)); py = nemo.nmdnemo(P, p, 0.5, 3.0, m); rs = r.score_after_removal(list(lens), c1, cl, a, b, p, float("nan"), 3.0)
        pyv = nemo.nmdnemo(P, p, float("nan"), 3.0, m)
        assert (pyv is None) == (rs is None) and (pyv is None or abs(pyv - rs) < 1e-12)
        cds = "".join(rng.choice("ACGT") for _ in range(cl)); cs = rng.randint(1, cl); ce = min(cl, cs + rng.randint(0, 3)); alt = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 4)))
        assert nemo.mutant_stop(cds, cs, ce, alt) == nemo_rs.new_stop(cds, cs, ce, alt)
        q = nemo.mutant_stop(cds, cs, ce, alt); assert nemo.stop_status(q, cl) == nemo_rs.status_of_stop(q, cl)


def test_both_model_kinds_parity():
    """v0.3 (spline) and v0.2 (linear) score like the Python reference, with and without missing gene numbers; the kind follows the JSON."""
    import json, random, sys
    sys.path.insert(0, __import__("pathlib").Path(__file__).resolve().parents[3].as_posix())
    import nemo
    rng = random.Random(11)
    for ver, kind in (("0.3", "spline"), ("0.2", "linear")):
        m = nemo.load_open(ver); r = nemo_rs.Nemo.from_json(json.dumps(m.to_dict())); assert r.kind == kind and r.version == m.version
        for _ in range(1500):
            lens = tuple(rng.randint(100, 600) for _ in range(rng.randint(1, 8))); tot = sum(lens); c1 = rng.randint(1, max(1, tot // 4)); cl = rng.randint(30, tot - c1) // 3 * 3 + 3
            S = nemo.Structure(lens, c1, cl); p = rng.randint(1, cl); tpm = rng.choice([float("nan"), rng.uniform(-2, 14)])
            py = nemo.nmdnemo(S, p, float("nan"), tpm, m); rs = r.score(list(lens), c1, cl, p, float("nan"), tpm)
            assert (py is None) == (rs is None) and (py is None or abs(py - rs) < 1e-12)
