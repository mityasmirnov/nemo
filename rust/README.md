# nemo (Rust)

Rust core, CLI and (later) Python library for NMDNemo. The Python package in `../nemo` is the reference; this code must reproduce it (tolerance 1e-9).

Layout: `nemo-core` (std only: model JSON, transcript features, GTF structure loader), `nemo-cli` (`nemo compare | scan | score`), `tools/` (Python oracle + comparison). The pyo3 / abi3 Python library and the VEP plugin are added once crates can be vendored.

```
cargo build --release
# 1. features + score against the public test vector (first mismatching column is reported, exit 1 on any mismatch)
zcat gencode.v50.basic.annotation.gtf.gz | target/release/nemo compare --model ../nemo/data/nemo_open_v0.2.json --gtf - --gene-inputs gene_inputs.tsv --vector ../tests/test_vector.tsv
# 2. every K-th stop of listed transcripts against the Python oracle
python3 tools/make_oracle.py GTF gene_inputs.tsv ../nemo/data/nemo_open_v0.2.json ids.txt 7 oracle.tsv
zcat GTF | target/release/nemo scan --model ../nemo/data/nemo_open_v0.2.json --gtf - --gene-inputs gene_inputs.tsv --ids ids.txt --every 7 > rust.tsv
python3 tools/compare_scan.py rust.tsv oracle.tsv
```
`gene_inputs.tsv` has the columns gene_id (as in the GTF, with version), symbol, log2tpm (a loeuf column is read if present, v0.1 only) (`nemo/data/gene_inputs.tsv.gz`).
