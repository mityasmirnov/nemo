# NEMO

**NEMO** (*Nonsense-mediated decay Escape MOdel*) predicts how much of a premature stop's RNA is decayed. It is a light CPU model: nine numbers per stop (eight from the transcript, one from a public gene table) and an additive spline score (v0.3; the linear v0.2 stays loadable). The output column is **NMDNemo**. Abbreviations: [GLOSSARY.md](GLOSSARY.md).

![NEMO schema](figures/nemo_schema.png)

*Left to right: x = the stop's transcript (exons, junctions), then the nine numbers, then the score and its four flag weights, then AUROC (x) of NEMO and the comparators (y) on 668 in-house fibroblast stop-gains (point = AUROC, bar = 95 % gene-bootstrap CI). The weights are fitted on TCGA and CPTAC only; the in-house fibroblasts only check them.*

> **Version note (2026-12-22, unreleased).** v0.3 = the same nine numbers with a smooth (spline) shape for each continuous number instead of a straight line; it is the default of `nemo.load_open()`. On a single frozen head-to-head on datasets used neither for fitting nor for tuning it was better than NMD-Scanner's random forest and NMDetective-A by a small margin (table below). v0.2 stays loadable (`nemo.load_open("0.2")`). v0.1 was withdrawn on 2026-12-16 (biased tumour target). No release or DOI exists yet for v0.3; the first complete release will carry the DOI.

> **Version note (2026-12-16).** v0.2 supersedes v0.1. v0.1 (eleven numbers incl. LOEUF) was fitted with a biased TCGA target (the copy-number adjustment of the tumour table omitted its intercept, inflating the decayed share by about 0.08 / VAF); it is kept only as `nemo/data/nemo_open_v0.1_superseded.json`. v0.2 is refitted on the corrected target and drops LOEUF and the distance to the last junction (no loss of accuracy, simpler, faster).

## What it does
- Scores a stop-gain or a frameshift's new stop by the expected share of its RNA that is decayed (0 = escapes, 1 = fully decayed), from the transcript structure plus one gene number (fibroblast expression).
- v0.3 vs the comparators (frozen model, datasets never used for fitting or tuning): AUROC for decay 0.833 in-house stop-gains (NMD-Scanner random forest 0.799, NMDetective-A 0.818), 0.801 on Geuvadis + MAGE germline stops (0.788, 0.785), 0.724 on MMRF-TARGET (0.728, 0.710). The gains are small and not significant everywhere (see Benchmarks). One JSON file (29 weights, numpy only); a Rust implementation scores millions of stops per second on one core.
- Open data only: the shipped weights are fitted on TCGA and CPTAC; no in-house data are in them. It is a ranking score, not a calibrated probability.

## Installation
```
pip install .            # Python >= 3.10, numpy >= 1.26, pandas >= 2.1
pip install ".[test]" && pytest
```
Rust (optional, no Python needed): `cd rust && cargo build --release` (std only; tested with rustc 1.100.1); the pyo3 library is built with `maturin build --release` in `rust/nemo-py`. See [rust/README.md](rust/README.md).

## Usage
`nemo.nmdnemo(structure, stop_cds_nt, log2tpm=...)` scores one stop. A transcript is described by its exon lengths (5' to 3', UTRs included), the transcript position of the first coding base, and the coding length including the stop codon. This example is run as a test (`python -m doctest README.md`).

```python
>>> import nemo
>>> S = nemo.Structure(exon_lens=(180, 120, 150, 140, 200, 410), cds_start_tx=60, cds_len=900)
>>> round(nemo.nmdnemo(S, 400, log2tpm=4.1), 3)   # stop in the middle of the gene, upstream of the junctions: decay
0.558
>>> round(nemo.nmdnemo(S, 860, log2tpm=4.1), 3)   # stop in the last exon: escape
0.321
>>> round(nemo.nmdnemo(S, 700, log2tpm=4.1), 3)   # within 50 nt of the last junction: escape
0.286
>>> nemo.nmdnemo(S, 899) is None                  # the last codon is the normal stop
True

```

For many variants use `nemo.load_open().score(frame)` with the columns of `nemo.model.design` (see `tests/test_vector.tsv`: 300 synthetic stops on MANE Select transcripts, each row with the numbers and the expected score). `nemo.load_structures(gtf, transcript_ids)` reads exon / CDS structures from a GENCODE GTF. Command line: `nemo scan | compare | score` (Rust, see `rust/`).

## Inputs and outputs
| item | content |
|---|---|
| input | transcript structure (exon lengths, first coding base, coding length), stop position in the coding sequence (frameshift: the new stop), log2 fibroblast expression of the gene |
| the nine numbers | log stop position; last exon; ≤ 50 nt before the last junction; single exon; stop < 150 nt from the start; log length of the stop's exon; junctions downstream (cap 30); stop position / coding length; log2(TPM + 1) |
| output | `NMDNemo` = intercept + sum(weight × spline basis of the number) (v0.2: intercept + sum(weight × number)); a missing expression uses the median stored in the JSON |
| gene table | `nemo/data/gene_inputs.tsv.gz`: gene id, symbol, log2 expression for 19,299 genes with a MANE Select transcript (GENCODE v50) |

## Data sources
| source | version | licence / access | what this repository redistributes | citation |
|---|---|---|---|---|
| TCGA PanCanAtlas somatic calls | MC3 / PanCanAtlas | open access | fitted weights; binned aggregates of the observed decayed share by stop distance (`data/design1_tcga_bins.csv`); unit counts (`data/nemo_units_summary.csv`) | Ellrott et al. 2018 (below) |
| CPTAC pan-cancer | harmonised release | open access | fitted weights; binned aggregates of the protein / RNA share lost by stop distance (`data/design1_cptac_bins.csv`) | Li et al. 2023 (below) |
| GENCODE | v19 (TCGA), v50 (rest) | open | none (the test vector holds derived feature values for synthetic stops on MANE Select transcripts) | Frankish et al. 2021 (below) |
| GTEx expression (cultured fibroblasts, median TPM) | v10 | open access | gene table column (log2 TPM, `nemo/data/gene_inputs.tsv.gz`) | GTEx Consortium 2020 (below) |
| gnomAD constraint (LOEUF) | v4 | open | only in the superseded v0.1 file | Karczewski et al. 2020; Chen et al. 2024 (below) |
| in-house fibroblast RNA-seq with exomes | local | not public | summarised benchmark results only (AUROC with CIs, event counts, importance tables: `data/*.csv`, `data/importance/`, the benchmark figures); no patient-level data, no sample or person identifiers, no cohort-fitted weights or probability map. Shown by owner decision (2026-12-22: summarised benchmark metrics are allowed in public benchmark docs) | none |
| NMDetective (comparator) | v2 | licence not stated | nothing | Lindeboom et al. 2019 (below) |
| Geuvadis + MAGE germline nonsense variants | Iha et al. 2025, Zenodo 10.5281/zenodo.16666299 | CC BY 4.0 | summarised benchmark results only (AUROC with CIs, counts); no variant table | Iha et al. 2025 (below) |
| NMDEff table, MMRF-TARGET rows | Kim et al. 2024 (code DOI 10.5281/zenodo.13918125) | open on GitHub / Zenodo (CC BY 4.0 archive) | summarised benchmark results only | Kim et al. 2024 (below) |
| NMD-Scanner (comparator) | 1.0.0 | MIT | nothing | Gagneur lab, github.com/gagneurlab/NMD-Scanner |

## Benchmarks
**v0.3 (frozen additive spline model), single head-to-head, 2026-12-22.** The model was frozen before any of these sets was scored; competitors were run as published (NMD-Scanner 1.0.0 random forest, NMDetective-A, GENCODE v50 / GRCh38). AUROC for decay (event = mutant allele share < 0.3 at a DNA fraction of 0.5, i.e. y > 0.57), difference NEMO minus competitor with 95 % gene-bootstrap CI, on the units scored by both:

| held-out set | units | NEMO AUROC | minus NMD-Scanner RF | minus NMDetective-A |
|---|---|---|---|---|
| in-house fibroblast stop-gains (summarised) | 666 | 0.833 | +0.034 (+0.012 to +0.060) | +0.016 (-0.007 to +0.038) |
| Geuvadis + MAGE germline stops (Iha et al. 2025, CC BY 4.0) | 1,566 | 0.801 | +0.013 (+0.001 to +0.027) | +0.018 (+0.001 to +0.034) |
| MMRF-TARGET tumour stops (NMDEff table) | 484 | 0.724 | -0.006 (-0.039 to +0.028) | +0.013 (-0.026 to +0.052) |

A fourth set (cancer cell lines, with frameshifts) and the pooled claim are reported in the private report; the registered definition of "clearly better" (pooled lower bound above 0 against both comparators, no set worse by CI) was met, with a small margin. Caveats: NMDetective-A was trained on a different target (transcript TPM drop); NEMO also uses an expression number the competitors do not; the three tools do not score frameshifts; the start-proximal zone was not evaluated; NMDetective-AI (a language-model predictor) was not run. v0.2 numbers below are the earlier benchmark.

AUROC for RNA decay (mutant-allele share < 0.3) on 668 in-house heterozygous stop-gains (370 with decay), 95 % gene-bootstrap CI; the shipped model was fitted without the genes of the test fold: **0.817 (0.779-0.851)**. NMDetective-A 0.817, NMDetective-B 0.795, transparent rule 0.783, Guideliner class 0.765, VEP NMD call 0.764. Numbers: `data/nemo_primary_auroc.csv`, `data/nemo_extra_auroc.csv`, `data/nemo_export_summary.json`.

![AUROC and weights](figures/nemo_performance.png)

*A: x = AUROC, y = predictor, point = AUROC, bar = 95 % gene-bootstrap CI; grey = comparators, indigo = model classes fitted on all sources, teal = the shipped model. B: x = weight of each of the nine numbers, y = number.*

![Observed targets](figures/nemo_targets.png)

*x = stop distance from the start codon (nt), y = share lost per mutant allele; blue = RNA decayed share (TCGA, corrected target), red-orange = protein share lost (CPTAC); bars = 95 % CI.*

**What carries the score.** Shuffling the last-exon flag takes the in-house AUROC from 0.82 to chance; start-proximal, the 50-nt rule, expression and exon length follow. LOEUF adds nothing once the other numbers are in (removing it changes the AUROC by +0.001, CI -0.001 to +0.002), the gain of the gene numbers comes from expression (removing it: -0.010, CI -0.017 to -0.004). UTR lengths, junctions in the 3'UTR, reinitiation, isoform and transcript-start counts, the uORF count and the gnomAD flagship scores PEPPER / OMELET add nothing measurable. Leaving one cancer type out costs at most 0.019 AUROC. A public-only recalibration does not give a probability that holds in-house, so the score stays a ranking.

![Importance](figures/nemo_importance.png)

*y = the numbers of the 11-number model used for the importance analysis; point = estimate, bar = 95 % gene-bootstrap CI. Left: x = AUROC lost when the number is shuffled. Right: x = AUROC change when the number is removed and the model refitted.*

Tables: `data/importance/`. Not claimed: better than NMDetective within 150 nt of the start (21 in-house events are too few to tell; on 4,778 tumour stop-gains NEMO is equal to NMDetective-A there).

## Citation
Cite the tool as **NEMO** (its output column is called **NMDNemo**). Ready to copy:

> Smirnov D. NEMO: Nonsense-mediated decay Escape MOdel (version 0.3.0, unreleased) [software]. 2026. https://github.com/mityasmirnov/nemo

```bibtex
@software{smirnov_nemo_2026,
  author  = {Smirnov, Dmitrii},
  title   = {{NEMO}: Nonsense-mediated decay Escape {MOdel}},
  year    = {2026},
  version = {0.3.0},
  url     = {https://github.com/mityasmirnov/nemo},
  note    = {Output column NMDNemo}
}
```
A DOI will be added with the first complete release. `CITATION.cff` carries the same information (GitHub's "Cite this repository" reads it). Please also cite the data and methods NEMO builds on (References below).

## References
- Lindeboom RGH, Supek F, Lehner B. The rules and impact of nonsense-mediated mRNA decay in human cancers. Nat Genet 48, 1112-1118 (2016). https://doi.org/10.1038/ng.3664
- Lindeboom RGH, Vermeulen M, Lehner B, Supek F. The impact of nonsense-mediated mRNA decay on genetic disease, gene editing and cancer immunotherapy. Nat Genet 51, 1645-1651 (2019). https://doi.org/10.1038/s41588-019-0517-5
- GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369, 1318-1330 (2020). https://doi.org/10.1126/science.aaz1776
- Frankish A et al. GENCODE 2021. Nucleic Acids Res 49, D916-D923 (2021). https://doi.org/10.1093/nar/gkaa1087
- Iha K et al. Integrative and accurate annotations enhance current nonsense-mediated mRNA decay rules. Nucleic Acids Res (2025). https://doi.org/10.5281/zenodo.16666299 (data)
- Kim et al. (NMDEff table of nonsense-mediated decay efficiency). Communications Biology (2024). https://doi.org/10.1038/s42003-024-07136-y
- Morales J et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research (MANE). Nature 604, 310-315 (2022). https://doi.org/10.1038/s41586-022-04558-8
- Ellrott K et al. Scalable open science approach for mutation calling of tumor exomes using multiple genomic pipelines. Cell Syst 6, 271-281 (2018). https://doi.org/10.1016/j.cels.2018.03.002
- Li Y et al. Proteogenomic data and resources for pan-cancer analysis. Cancer Cell 41, 1397-1406 (2023). https://doi.org/10.1016/j.ccell.2023.06.009
- Karczewski KJ et al. The mutational constraint spectrum quantified from variation in 141,456 humans. Nature 581, 434-443 (2020) and Chen S et al. Nature 625, 92-100 (2024) (LOEUF, superseded v0.1 only). https://doi.org/10.1038/s41586-020-2308-7, https://doi.org/10.1038/s41586-023-06045-0

## Licence
MIT, see `LICENSE`. Contact: open an issue. Dmitrii Smirnov, ORCID 0000-0002-5802-844X.

## Files
`nemo/` Python package (scorer, transcript features, open weights, gene table); `rust/` Rust core, command line and Python library (exact against the Python reference on 4.78 million stops); `tests/`; `figures/make_figures.py` regenerates the benchmark figures from `data/*.csv|json`; `figures/schema_kit.py` is the house-style drawing kit.
