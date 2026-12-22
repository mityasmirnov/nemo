# NEMO: abbreviations

## Name and output
| Abbreviation | Meaning |
|---|---|
| **NEMO** | **N**onsense-mediated decay **E**scape **MO**del: a light CPU model of how much of a premature stop's RNA is decayed. |
| **NMDNemo** | Name of the output column (no underscore): the NEMO score of a variant in Guideliner / AbProt tables. |
| score | `intercept + sum(weight × value)` over the numbers of the model (nine in v0.2). About the RNA decayed share: 0 = escapes, 1 = fully decayed. |
| open-data model | The shipped weights: fitted on TCGA + CPTAC only. In-house fibroblasts only check them. |

## Biology
| Abbreviation | Meaning |
|---|---|
| **NMD** | Nonsense-mediated mRNA decay: the cell destroys transcripts that carry a premature stop. |
| **PTC** | Premature termination codon: the new, early stop created by a stop-gain or a frameshift. |
| **PTV** | Protein-truncating variant (here: stop-gain, or frameshift with a new stop). |
| **LoF** | Loss of function. |
| **EJC** | Exon junction complex, deposited at exon-exon junctions; a stop upstream of an EJC triggers NMD. |
| **last junction** | The last exon-exon junction of the transcript. |
| **50-nt rule** | A stop ≤ 50 nt upstream of the last junction escapes NMD. |
| **last exon / single exon** | Stops in the last exon, or in a gene with one exon, escape NMD. |
| **start-proximal** | Stop < 150 nt from the start codon (the zone where NMDetective does not discriminate). |
| **reinitiation** | Translation restarting at the next in-frame AUG after an early stop (used in the larger model arms, not in the shipped numbers). |
| **CDS / UTR** | Coding sequence / untranslated region. `fraction of CDS` = stop position ÷ CDS length. |
| **nt / aa** | Nucleotide / amino acid. |
| **AUG (ATG)** | Start codon. |
| **MTS / SP** | Mitochondrial targeting sequence / signal peptide (lost by an early stop; larger model arms only). |
| **fs, fs\*N** | Frameshift; HGVSp `fs*N` = the new stop lies N codons after the frameshift (gives the new stop position). |
| **HGVSp** | Protein-level variant notation (HGVS). |
| **MANE Select** | The one transcript per gene jointly chosen by NCBI and EBI; used for transcript structure. |

## Data and measurements
| Abbreviation | Meaning |
|---|---|
| **TCGA** | The Cancer Genome Atlas (somatic variants + tumour RNA); 135,311 RNA units in the fit. |
| **CPTAC** | Clinical Proteomic Tumor Analysis Consortium (tumour RNA + protein); 21,027 RNA units in the fit. |
| **GTEx** | Genotype-Tissue Expression project; v10 median expression in cultured fibroblasts is a gene feature. |
| **gnomAD** | Genome Aggregation Database; v4 gives LOEUF. |
| **LOEUF** | LoF observed / expected upper-bound fraction: gene constraint (low = intolerant to LoF). |
| **TPM** | Transcripts per million (expression); the model uses log2 TPM. |
| **MAE** | Mono-allelic expression: the share `a` of RNA reads from the mutant allele at a heterozygous site. Decayed share `e = (1 − 2a) / (1 − a)` (a = 0.5: no decay; a = 0: fully decayed). |
| **decay event** | A unit with mutant-allele RNA share < 0.3 (the binary target for AUROC). |
| **unit** | One stop allele with a measured outcome (one variant in one sample). |
| **VAF** | Variant allele fraction (tumour). Tumour decay is estimated from the copy-number-adjusted RNA change, scaled by VAF. |
| **CN** | Copy number. |
| **OUTRIDER** | Count-based RNA-seq outlier method; its gene fold change is a second RNA source for the in-house germline units. |
| **PROTRIDER** | The protein-outlier counterpart (log2 fold change per allele for protein loss). |
| **FC, % left** | Fold change shown as the percentage of the signal that is left (100 % = no change). |
| **z, padj** | Outlier z-score; adjusted p-value. |

## Methods and metrics
| Abbreviation | Meaning |
|---|---|
| **AUROC** | Area under the ROC curve: chance a random decaying stop scores higher than a random escaping one (0.5 = chance, 1 = perfect). |
| **CI** | Confidence interval. **Gene-bootstrap CI**: genes are resampled with replacement (1,000 times). |
| **CV** | Cross-validation. **Gene-grouped CV**: all units of a gene sit in one fold, so test genes are never seen in training (5-fold × 5 repeats). |
| **Ridge** | Linear regression with an L2 penalty; fits the weights, one intercept per source (averaged out at prediction). |
| **GBM** | Gradient-boosted trees. *monotone GBM d3*: depth 3, each feature may only push the score one way. *heavy GBM*: a larger model, for comparison only. |
| **NN 2×64** | Neural network with two hidden layers of 64 units (comparison). |
| **ρ (Spearman)** | Rank correlation of the prediction with the observed decayed share. |
| **knots / 5-cell map** | Monotone map from score to probability, five score quintiles. Cohort-derived, so it stays internal. |

## Comparators
| Abbreviation | Meaning |
|---|---|
| **NMDetective-A / -B** | The two published NMD-efficiency predictors of Lindeboom et al. 2019. |
| **VEP NMD call** | The NMD annotation of Ensembl VEP (Variant Effect Predictor). |
| **Guideliner v2 class** | The NMD class table of Guideliner (version 2). |
| **transparent rule** | Baseline: stop ≤ 100 nt from the start escapes, 100-150 nt partial, > 150 nt decayed; last exon, ≤ 50 nt and single exon override. |

## The numbers (`FEATURES` in the code lists all known ones; v0.2 uses the nine marked in the last column; `loeuf` and `d_last` belong to the superseded v0.1)
| Name in the JSON | Plain name | Sign of the weight | in v0.2 |
|---|---|---|---|
| `last_exon` | stop in the last exon (0/1) | − (escapes) | yes |
| `within_50` | stop ≤ 50 nt before the last junction (0/1) | − | yes |
| `single_exon` | single-exon gene (0/1) | − | yes |
| `start_prox` | stop < 150 nt from the start codon (0/1) | − | yes |
| `d_last` | sign(d) × log(1 + \|d\|), d = nt from the stop to the last junction | − | no |
| `log_exon_len` | log length of the exon holding the stop | − | yes |
| `log_stop` | log stop position in the CDS (nt) | + (small) | yes |
| `frac_cds` | stop position ÷ CDS length | + | yes |
| `n_junc_down` | exon junctions downstream of the stop (cap 30) | + (small) | yes |
| `loeuf` | LOEUF of the gene (gnomAD v4) | + (small) | no |
| `log2tpm` | log2 expression in cultured fibroblasts (GTEx v10) | + | yes |

## Project names
| Abbreviation | Meaning |
|---|---|
| **AbProt** | Aberrant Protein model: explains omics outliers with variant-level attribution; NEMO is its NMD module. |
| **Guideliner** | Variant annotation / guideline tool whose NMD column NMDNemo is meant to feed. |
