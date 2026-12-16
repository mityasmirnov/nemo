# NEMO

**NEMO** (*Nonsense-mediated decay Escape MOdel*) predicts how much of a premature stop's RNA is decayed. It is a light CPU model: eleven numbers per stop (nine from the transcript, two from public gene tables) and a linear score. The output column is **NMDNemo**. Abbreviations: [GLOSSARY.md](GLOSSARY.md).

![NEMO schema](figures/nemo_schema.png)

*Left to right: x = the stop's transcript (exons, junctions), then the eleven numbers, then the score and its four flag weights, then AUROC (x) of NEMO and the comparators (y) on 668 in-house fibroblast stop-gains (point = AUROC, bar = 95 % gene-bootstrap CI). The weights are fitted on TCGA and CPTAC only; in-house fibroblasts only check them.*

![AUROC and weights](figures/nemo_performance.png)

*A: x = AUROC for RNA decay (mutant-allele RNA share < 0.3), y = predictor, point = AUROC, bar = 95 % gene-bootstrap CI; grey = comparators, indigo = model classes (all fitted on all sources, gene-grouped folds), teal = the shipped model (TCGA + CPTAC only). The comparators use 667 units, the shipped model 668. B: x = weight of each of the eleven numbers, y = feature; dark = 0/1 flags, light = per unit of a number (sizes not comparable).*

![Observed targets](figures/nemo_targets.png)

*x = stop distance from the start codon (nt), y = share lost per mutant allele; blue = RNA decayed share (TCGA, NMD-competent stop-gains), red-orange = protein share lost (CPTAC, same stops); bars = 95 % CI. The two rows under the axis give the same data as % of the signal left.*

## Status (2026-12-16)
- On in-house stop-gains NEMO equals NMDetective-A (AUROC 0.817); its point estimate is above the rule-based calls (0.764-0.783). Eleven numbers are enough: more flexible models (splines, trees, a neural network) add nothing measurable.
- The pre-registered replacement rule is **not met**: better within 150 nt of the start needs more than the 21 decay events we have. Until then the transparent rule stays the default and NMDNemo is a research column beside it.
- Protein loss is predicted poorly (transcript structure explains RNA decay, not protein loss).
- Privacy: the shipped file carries no cohort data. The optional five-cell probability map is cohort-derived and stays internal. No release before the owner's OK.

## Files
- `figures/make_figures.py` regenerates the three figures from `data/*.csv|json` (aggregates only, no patient-level data): `python3 figures/make_figures.py`. House-style kit: `figures/schema_kit.py`.
- `data/`: `nemo_export_summary.json` (weights, AUROC), `nemo_primary_auroc.csv`, `nemo_extra_auroc.csv`, `nemo_units_summary.csv`, `design1_tcga_bins.csv`, `design1_cptac_bins.csv`.
- The scorer (`nemo_model.py`, numpy only) and the transcript features (`nemo_features.py`) live in the AbProt repository (`abprot/`) and move here when the repository exists.

Dmitrii Smirnov, ORCID 0000-0002-5802-844X.
