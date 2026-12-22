"""Compare `nemo scan` output with the Python oracle. python3 compare_scan.py RUST.tsv ORACLE.tsv [tol=1e-9]. Exit 1 on any mismatch or missing / extra key."""
import sys
import pandas as pd

a = pd.read_csv(sys.argv[1], sep="\t", header=None, names=["transcript_id", "stop_cds_nt", "rust"]); b = pd.read_csv(sys.argv[2], sep="\t").rename(columns={"score": "py"}); tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-9
m = a.merge(b, on=["transcript_id", "stop_cds_nt"], how="outer", indicator=True); only = m[m._merge != "both"]; both = m[m._merge == "both"]; d = (both.rust - both.py).abs()
print(f"rows rust {len(a)} oracle {len(b)} matched {len(both)} only-one-side {len(only)} max abs diff {d.max():.3e} rows over tol {(d > tol).sum()} rows with diff > 0: {(d > 0).sum()} mean abs diff {d.mean():.3e}")
if len(both): print("largest difference at", both.loc[d.idxmax()].to_dict())
if len(only) or (d > tol).any():
    print(only.head(3).to_string()); print(both[d > tol].head(3).to_string()); sys.exit(1)
