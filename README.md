# var-mech-profiler: data and code to reproduce every table and figure of the SMARCA4 helicase variant study

Authors: Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>

Repository: https://github.com/neshatul/var-mech-profiler

This package reproduces the analysis of 520 missense variants in the helicase module of SWI/SNF-related
matrix-associated actin-dependent regulator of chromatin A4 (SMARCA4). It starts from derived per-variant descriptors
and ends with every table and figure of the manuscript. Each script is self-contained, prints its inputs, outputs,
arguments and limitations with `--help`, and writes into this folder only.

The repository holds the inputs (`data/`) and the code (`scripts/`, `run_*.sh`). One input is not included because
of its size: the reference descriptor table `data/reference_descriptors.tsv.gz` (60,149 variants, 25 MB). It is
available from the authors on request; copy it into `data/` before running `run_analysis.sh`. Every output folder
(`results/`, `tables/`, `figures/`) is created by the run scripts.

Acronyms used here: pathogenic or likely pathogenic (P); variant of uncertain significance (VUS); conflicting
classifications of pathogenicity (CCP); adenosine triphosphate (ATP); Protein Data Bank (PDB); tab-separated values
(TSV); portable document format (PDF); portable network graphics (PNG). 7VDV is the ATP-bound model and 9A0K the apo
model of the SMARCA4 helicase on the nucleosome.

## Quick start

```bash
pip install -r requirements.txt        # Python 3.11; PyMOL 3.1 only for re-rendering Fig. 1 and Supplementary Fig. S1
bash run_all.sh                        # about 15 minutes on 4 cores, 8 GB memory
python scripts/check_results.py        # optional: compares results/ with expected/ (see below)
```

`run_all.sh` runs `run_analysis.sh` (results/) and then `run_tables_figures.sh` (tables/, figures/). One script can be
run alone, for example `cd scripts; python fig05_family_scores_modes.py`, once its inputs exist.

## Folder layout

| Folder | Content |
|---|---|
| `data/` | derived inputs (described below); nothing in this folder is written by the scripts |
| `scripts/` | analysis (`a1`-`a4`), tables (`table1`-`table5`), figures (`fig01`-`fig11`, `figS1`-`figS3`), shared helpers |
| `results/` | analysis outputs, written by `run_analysis.sh` (created by the run) |
| `expected/` | not in the repository: place the published outputs here (Supplementary Data S1-S6 of the article) to compare them with a fresh run; `check_results.py` compares every TSV found in `expected/` |
| `tables/` | Tables 1-5 as TSV, formatted as printed (created by the run) |
| `figures/` | one vector PDF and one 600 dots-per-inch PNG per figure; `figures/pymol/` holds the PyMOL scenes and renders (created by the run) |

## Data

| File | Rows | Content |
|---|---|---|
| `variants.tsv` | 520 | variant, residue (UniProt P51532), wild-type and mutant amino acid, ClinVar class (P 50, VUS 431, CCP 39) |
| `descriptors_7VDV.tsv`, `descriptors_9A0K.tsv` | 520 | the 235 descriptors of every variant in each state; missing value = not computable (for example no alignment column) |
| `descriptor_dictionary.tsv` | 235 | column name, block, block code, mechanism family, plain-language label, form (wild type, mutant, difference) |
| `residue_annotation.tsv` | 628 | residues 731-1358: region, helicase motif, presence in each model, distances to the nucleotide, DNA, histones and the other lobe, and the surface flags |
| `reference_descriptors.tsv.gz` (not in the repository; available from the authors on request) | 60,149 | ClinVar variants of other proteins (41,076 P, 19,073 benign) with the same 235 descriptors; sets the pathogenic direction of each descriptor and the benign scale of the scores |
| `reference_removed_domains.tsv`, `reference_removed_seed_domains.tsv` | 38, 38 | domains removed from the reference set (with the number of variants removed, 397 in all) because their structural cluster holds a domain of a BAF complex subunit; and the seeds used to find those clusters (35 Pfam domains of 11 BAF subunits and three entries for the SMARCA4 helicase module itself) |
| `structures/7VDV_ATP_bound_model.pdb`, `structures/9A0K_apo_model.pdb` | | gap-free models of the two states with DNA, histones and (7VDV) ADP-BeF3-Mg |
| `structures/views.txt` | | the two PyMOL views used in Fig. 1 and Supplementary Fig. S1 |

## Analysis steps

| Step | Script | Output (results/) | Manuscript |
|---|---|---|---|
| Reference direction and benign scale | `a1_reference.py` | `reference.npz`, `reference_descriptor_summary.tsv` | Methods 5.4, 5.9 |
| Descriptor, block, family, surface and state tests | `a2_enrichment.py` | `main_*.tsv` | Results 2.2-2.6; Methods 5.5-5.12 |
| Sensitivity runs (VUS without CCP; leave one motif out) | `a3_sensitivity.py` | `vusref_*.tsv`, `lomo_*_*.tsv`, `sensitivity.tsv` | Methods 5.13 |
| Modes, state dependence, candidates, raw-descriptor tests | `a4_modes.py` | `variant_modes.tsv`, `mode_enrichment.tsv`, `candidates.tsv`, `feature_drilldown.tsv`, `modes_summary.txt` | Results 2.4, 2.6-2.8 |

Random numbers: every random step uses `numpy.random.default_rng(20261112)` in a fixed order, so a rerun gives the
same numbers. The main analysis uses 10,000 permutations; the sensitivity runs use 5,000 (see `a3_sensitivity.py
--help` for the reason). With other numpy, scipy or scikit-learn versions, permutation p values and AUROC can move in
the third decimal.

## Tables and figures

| Item | Script | Output |
|---|---|---|
| Table 1 | `table1_blocks.py` | `tables/table1_blocks.tsv` |
| Table 2 | `table2_block_tests.py` | `tables/table2_block_tests.tsv` |
| Table 3 | `table3_modes.py` | `tables/table3_modes.tsv` |
| Table 4 | `table4_surfaces.py` | `tables/table4_surfaces.tsv` |
| Table 5 | `table5_surface_modes.py` | `tables/table5_surface_modes.tsv` |
| Fig. 1 | `fig01_variant_map.py` | `figures/fig01_variant_map.pdf` |
| Fig. 2 | `fig02_design.py` | `figures/fig02_design.pdf` |
| Fig. 3 | `fig03_block_enrichment.py` | `figures/fig03_block_enrichment.pdf` |
| Fig. 4 | `fig04_descriptor_volcano.py` | `figures/fig04_descriptor_volcano.pdf` |
| Fig. 5 | `fig05_family_scores_modes.py` | `figures/fig05_family_scores_modes.pdf` |
| Fig. 6 | `fig06_group_enrichment.py` | `figures/fig06_group_enrichment.pdf` |
| Fig. 7 | `fig07_group_family_shifts.py` | `figures/fig07_group_family_shifts.pdf` |
| Fig. 8 | `fig08_state_contrast.py` | `figures/fig08_state_contrast.pdf` |
| Fig. 9 | `fig09_P_mode_map.py` | `figures/fig09_P_mode_map.pdf` |
| Fig. 10 | `fig10_sequence_map.py` | `figures/fig10_sequence_map.pdf` |
| Fig. 11 | `fig11_candidates.py` | `figures/fig11_candidates.pdf` |
| Supplementary Fig. S1 | `figS1_state_views.py` | `figures/figS1_state_views.pdf` |
| Supplementary Fig. S2 | `figS2_descriptor_volcano_labeled.py` | `figures/figS2_descriptor_volcano_labeled.pdf` |
| Supplementary Fig. S3 | `figS3_sensitivity.py` | `figures/figS3_sensitivity.pdf` |

Shared helpers: `common.py` (loading, scores, statistics), `figstyle.py` (colors, labels, number formats),
`struct3d.py` (structure figures), `modemap.py` (layout of Figs. 9 and 11).

Number formats in tables and figures: odds ratios, confidence intervals, D, r, Z and the area under the receiver
operating characteristic curve with 2 decimals; U with 3 decimals; p and adjusted p with 3 decimals, "< 0.001" below
that, and a fourth decimal only where rounding would cross 0.05.

## What the package does not include

The descriptors are derived data. Computing them from scratch needs FoldX 5.1 models, a multiple sequence alignment
with a Potts model, Foldseek and UniProt site annotation; the Methods and the Supplementary Text give every parameter.
The package starts from the descriptor tables so that every statistical step can be checked quickly.
