# NEMO

**NEMO** (*Nonsense-mediated decay Escape MOdel*) predicts how much of a premature stop's RNA is decayed. It is a light CPU model: eleven numbers per stop (nine from the transcript, two from public gene tables) and a linear score. The output column is **NMDNemo**. Abbreviations: [GLOSSARY.md](GLOSSARY.md).

![NEMO schema](figures/nemo_schema.png)

*Left to right: x = the stop's transcript (exons, junctions), then the eleven numbers, then the score and its four flag weights, then AUROC (x) of NEMO and the comparators (y) on 668 in-house fibroblast stop-gains (point = AUROC, bar = 95 % gene-bootstrap CI). The weights are fitted on TCGA and CPTAC only; the in-house fibroblasts only check them.*

## What it does
- Scores a stop-gain or a frameshift's new stop by the expected share of its RNA that is decayed (0 = escapes, 1 = fully decayed), from the transcript structure alone plus gene constraint and expression.
- Equal to NMDetective-A on in-house stop-gains (AUROC 0.817 vs 0.817) and above the rule-based calls (0.76-0.78); one JSON file of 11 weights, numpy only, about 3 s per million variants on one core.
- Open data only: the shipped weights are fitted on TCGA and CPTAC; no in-house data are in them.

## Installation
```
pip install .            # Python >= 3.10, numpy >= 1.26, pandas >= 2.1
pip install ".[test]" && pytest
```

## Usage
`nemo.nmdnemo(structure, stop_cds_nt, loeuf, log2tpm)` scores one stop. A transcript is described by its exon lengths (5' to 3', UTRs included), the transcript position of the first coding base, and the coding length including the stop codon. This example is run as a test (`python -m doctest README.md`).

```python
>>> import nemo
>>> S = nemo.Structure(exon_lens=(180, 120, 150, 140, 200, 410), cds_start_tx=60, cds_len=900)
>>> round(nemo.nmdnemo(S, 400, loeuf=0.35, log2tpm=4.1), 3)   # stop in the middle of the gene, upstream of the junctions: decay
0.641
>>> round(nemo.nmdnemo(S, 860, loeuf=0.35, log2tpm=4.1), 3)   # stop in the last exon: escape
0.375
>>> round(nemo.nmdnemo(S, 700, loeuf=0.35, log2tpm=4.1), 3)   # within 50 nt of the last junction: escape
0.323
>>> nemo.nmdnemo(S, 899) is None                              # the last codon is the normal stop
True

```

For many variants use `nemo.load_open().score(frame)` with the columns of `nemo.model.design` (see `tests/test_vector.tsv`: 300 synthetic stops on MANE Select transcripts, each row with the eleven numbers and the expected score). `nemo.load_structures(gtf, transcript_ids)` reads exon / CDS structures from a GENCODE GTF.

## Inputs and outputs
| item | content |
|---|---|
| input | transcript structure (exon lengths, first coding base, coding length), stop position in the coding sequence (frameshift: the new stop), LOEUF, fibroblast expression |
| the eleven numbers | log stop position; last exon; ≤ 50 nt before the last junction; single exon; stop < 150 nt from the start; signed log distance to the last junction; log length of the stop's exon; junctions downstream (cap 30); stop position / coding length; LOEUF; log2(TPM + 1) |
| output | `NMDNemo` = intercept + sum(weight × number); missing numbers use the medians stored in the JSON |
| gene table | `nemo/data/gene_inputs.tsv.gz`: gene id, symbol, LOEUF, log2 expression for 19,299 genes with a MANE Select transcript (GENCODE v50) |

## Data sources
| source | version | licence / access | what this repository redistributes | link |
|---|---|---|---|---|
| TCGA PanCanAtlas somatic calls | MC3 / PanCanAtlas | open access | fitted weights only | https://gdc.cancer.gov/about-data/publications/pancanatlas |
| CPTAC pan-cancer | harmonised release | open access | fitted weights only | https://proteomic.datacommons.cancer.gov |
| GENCODE | v19 (TCGA), v50 (rest) | open | none (the test vector holds derived feature values) | https://www.gencodegenes.org |
| gnomAD constraint (LOEUF) | v4 | open | gene table column | https://gnomad.broadinstitute.org |
| GTEx expression (cultured fibroblasts, median TPM) | v10 | open access | gene table column (log2 TPM) | https://gtexportal.org |
| in-house fibroblast RNA-seq with exomes | local | not public | aggregate benchmark numbers only | none |
| NMDetective (comparator) | v2 | licence not stated | nothing | https://doi.org/10.1038/s41588-019-0517-5 |

## Benchmarks
AUROC for RNA decay (mutant-allele share < 0.3) on 668 in-house heterozygous stop-gains (370 with decay), 95 % gene-bootstrap CI; the shipped model was fitted without the genes of the test fold. Numbers: `data/nemo_primary_auroc.csv`, `data/nemo_extra_auroc.csv`.

![AUROC and weights](figures/nemo_performance.png)

*A: x = AUROC, y = predictor, point = AUROC, bar = 95 % gene-bootstrap CI; grey = comparators, indigo = model classes fitted on all sources, teal = the shipped model. B: x = weight of each of the eleven numbers, y = number.*

![Observed targets](figures/nemo_targets.png)

*x = stop distance from the start codon (nt), y = share lost per mutant allele; blue = RNA decayed share (TCGA), red-orange = protein share lost (CPTAC); bars = 95 % CI.*

**What carries the score.** Shuffling the last-exon flag takes the AUROC from 0.818 to 0.496; start-proximal, the 50-nt rule, expression and exon length follow. LOEUF adds nothing once the other ten numbers are in (share of the score's spread 0.3 %; removing it changes the AUROC by +0.001, CI -0.000 to +0.003); the gain of the gene numbers comes from expression (removing it: -0.018, CI -0.028 to -0.008). UTR lengths, junctions in the 3'UTR, reinitiation, isoform and transcript-start counts and the gnomAD flagship scores PEPPER / OMELET add nothing measurable.

![Importance](figures/nemo_importance.png)

*y = the eleven numbers; point = estimate, bar = 95 % gene-bootstrap CI. Left: x = AUROC lost when the number is shuffled. Right: x = AUROC change when the number is removed and the model refitted.*

Tables: `data/importance/`. The open score is a ranking, not a calibrated probability. Not claimed: better than NMDetective within 150 nt of the start (21 events are too few to tell).

## Citation
See `CITATION.cff`. If you use NMDNemo please also cite the data and methods it builds on:

## References
- Lindeboom RGH, Supek F, Lehner B. The rules and impact of nonsense-mediated mRNA decay in human cancers. Nat Genet 48, 1112-1118 (2016). https://doi.org/10.1038/ng.3664
- Lindeboom RGH, Vermeulen M, Lehner B, Supek F. The impact of nonsense-mediated mRNA decay on genetic disease, gene editing and cancer immunotherapy. Nat Genet 51, 1645-1651 (2019). https://doi.org/10.1038/s41588-019-0517-5
- Karczewski KJ et al. The mutational constraint spectrum quantified from variation in 141,456 humans. Nature 581, 434-443 (2020). https://doi.org/10.1038/s41586-020-2308-7
- Chen S et al. A genomic mutational constraint map using variation in 76,156 human genomes. Nature 625, 92-100 (2024). https://doi.org/10.1038/s41586-023-06045-0
- GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369, 1318-1330 (2020). https://doi.org/10.1126/science.aaz1776
- Frankish A et al. GENCODE 2021. Nucleic Acids Res 49, D916-D923 (2021). https://doi.org/10.1093/nar/gkaa1087
- Morales J et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research (MANE). Nature 604, 310-315 (2022). https://doi.org/10.1038/s41586-022-04558-8
- Ellrott K et al. Scalable open science approach for mutation calling of tumor exomes using multiple genomic pipelines. Cell Syst 6, 271-281 (2018). https://doi.org/10.1016/j.cels.2018.03.002
- Li Y et al. Proteogenomic data and resources for pan-cancer analysis. Cancer Cell 41, 1397-1406 (2023). https://doi.org/10.1016/j.ccell.2023.06.009

## Licence
MIT, see `LICENSE`. Contact: open an issue. Dmitrii Smirnov, ORCID 0000-0002-5802-844X.

## Files
`nemo/` package (scorer, transcript features, open weights, gene table); `tests/`; `figures/make_figures.py` regenerates the three benchmark figures from `data/*.csv|json`; `figures/schema_kit.py` is the house-style drawing kit.
