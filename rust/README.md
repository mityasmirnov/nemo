# nemo (Rust)

Rust core, CLI and Python library (pyo3) for NMDNemo. The Python package in `../nemo` is the reference; this code must reproduce it (tolerance 1e-9; measured about 1e-15). Two model kinds, chosen by the JSON: linear (v0.1 / v0.2) and spline (v0.3, default of the Python package).

Layout: `nemo-core` (std only: model JSON, transcript features, GTF structure loader), `nemo-cli` (`nemo compare | scan | score`), `nemo-py` (pyo3 / abi3 library `nemo_rs`), `tools/` (Python oracle, comparison, benchmark, parity fixture). The VEP plugin is separate.

```
cargo build --release
# 1. features + score against the public test vector (first mismatching column is reported, exit 1 on any mismatch; --score-col nmdnemo_score_v03 for the v0.3 column, default nmdnemo_score = v0.2)
zcat gencode.v50.basic.annotation.gtf.gz | target/release/nemo compare --model ../nemo/data/nemo_open_v0.3.json --gtf - --gene-inputs gene_inputs.tsv --vector ../tests/test_vector.tsv --score-col nmdnemo_score_v03
# 2. every K-th stop of listed transcripts against the Python oracle
python3 tools/make_oracle.py GTF gene_inputs.tsv ../nemo/data/nemo_open_v0.3.json ids.txt 7 oracle.tsv
zcat GTF | target/release/nemo scan --model ../nemo/data/nemo_open_v0.3.json --gtf - --gene-inputs gene_inputs.tsv --ids ids.txt --every 7 > rust.tsv
python3 tools/compare_scan.py rust.tsv oracle.tsv
```
`gene_inputs.tsv` has the columns gene_id (as in the GTF, with version), symbol, log2tpm (a loeuf column is read if present, v0.1 only) (`nemo/data/gene_inputs.tsv.gz`).

## v0.3 (additive spline model)
`Model::from_json_str` picks the kind from the presence of the `spline` key; a v0.2 file (no key) takes the unchanged linear path. `nemo-cli` and `nemo-py` have no embedded default: the model is always an explicit file / JSON (`--model`, `Nemo.from_file`, `Nemo.from_json`), so v0.3 is the default only in the examples and in the Python package; both files stay selectable. `Model.kind()` / `Nemo.kind` return `"linear"` or `"spline"`.

Score = intercept + sum_j coef_j x basis_j(x), `src/spline.rs` = line by line `bspline_basis` / `NemoSpline` of `../nemo/model.py`. For each continuous number (order of `spline.continuous`): cubic B-spline basis (Cox-de Boor) on the stored FULL knot vector t, x clipped to [t[k], t[len-k-1]] (constant extrapolation), the right end belongs to the last interval, the last basis column is dropped (`len(t) - k - 2` columns); then the flags (`spline.binary`) enter linearly; `coef` = continuous blocks first, then flags. A missing number (NaN, also +-inf as in `design()`) is replaced by `medians[feature]` BEFORE the basis. The loader checks degree, knot vectors (sorted, <= 64, non-empty range), feature names and `len(coef)`; `nemo compare` and `nemo scan` need no change.

Exactness (same bar as v0.2, differences are float summation order only: sequential here, BLAS `basis @ coef` in numpy):
- `cargo test`: closed-form basis (interior points, exactly at both ends, below / above the range, partition of unity of the full basis) and `tests/v03_parity.rs`: 200 fixture rows (`tests/fixtures/v03_parity.tsv`, made by `tools/make_v03_fixture.py` with `nemo.load_open('0.3')` and `'0.2'`: random, on every knot, at / next to both range ends, +-1e3, missing numbers) within 1e-12; measured max abs diff 2.2e-16 (v0.3) and 7.1e-15 (v0.2; the linear model is not clipped, so the +-1e3 rows carry large products).
- Public test vector (300 rows, `--score-col nmdnemo_score_v03`): max abs diff 3.6e-15 over the x_ columns and the score (v0.2 identical), 0 mismatches at 1e-9.
- ALL MANE stops (GENCODE v50 basic, 19,229 MANE transcripts, every 7th CDS position = 4,780,598 stops): `tools/make_oracle.py` (NemoSpline, numpy, 300k-row chunks) vs `nemo scan`, `tools/compare_scan.py`: max abs diff 6.7e-16, mean 5.0e-17, 0 rows over 1e-9, no row on one side only (2.0 M rows differ in the last bit or two). The v0.2 scan with the new build is byte-identical (`cmp`) to the 2026-12-16 v0.2 run.
- pyo3: `maturin build --release --offline -j 2` works with the vendored crates; `nemo-py/tests/test_parity.py` (random mis-spliced structures, both kinds, with and without missing gene numbers, 1e-12) passes with the built wheel.

Speed, 4,780,598 stops, one core, busy shared host (load 15-30):
| | rows / s | time |
|---|---|---|
| Rust v0.3 `scan` (GTF parse excluded; features + score + write of the text file) | 1.28 M | 3.7 s |
| Rust v0.2 `scan` (same) | 4.6 M | 1.0 s |
| Python v0.3 numpy (features + `basis @ coef`, 300k-row chunks, no write) | 0.45 M | 10.6 s (score step alone 0.56 M / s) |
| Python v0.3 numpy including the text write | 0.33 M | 14.3 s |

GTF parse of the 19,229 listed transcripts: Rust 8.7 s, Python 7.3 s (3.2 GB file). The spline costs about 3.6x the linear model in Rust (5 bases of 5 columns per stop), about 3x the vectorised numpy scorer (4x when Python also writes the text). The scalar Python path (`nemo.nmdnemo`, one row per call, `bench_python.py`) runs at about 250 rows / s for v0.3 (320 for v0.2). Reproduce: `tools/make_oracle.py` prints its timings as one JSON line to stderr, `tools/bench_python.py` takes any model file.
