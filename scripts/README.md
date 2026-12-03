# Scripts

The analysis code, grouped by role. Stage numbers are the order in which the
stages are performed; `../workflow/README.md` documents each stage's inputs,
parameters, outputs and quality-control checks.

## `data_processing/`

| Script | Stage |
|---|---|
| `00_record_environment.py` | record the software environment and recover the pan-genome run parameters |
| `01_genome_quality_control.py` | recompute assembly statistics from the sequence files and define the 148-genome dataset |
| `04_build_gene_table.py` | build the 692,602-gene table that every later stage reads |

## `genomics/`

| Script | Stage |
|---|---|
| `02_pangenome_summary.py` | partition composition and the dataset's annotated taxonomy |
| `02b_partition_sensitivity.sh` | re-partition copies of the pan-genome under alternative settings |
| `03_pangenome_openness.py` | rarefaction, Heaps' law and the new-gene decay |
| `05_marker_panel_mapping.py` | build the targeted panel and the five annotation-based presence definitions |
| `06_protein_domain_scan_families.py` | Pfam validation of the families the panel uses |
| `07_protein_domain_scan_proteomes.py` | full proteome domain scan, giving the annotation-independent definition |
| `08_core_genome_alignment.py` | single-copy core locus selection, alignment, trimming and concatenation |
| `08b_core_genome_tree.py` | the maximum-likelihood tree from the variable supermatrix columns |
| `10_genomic_neighbourhood.py` | physical linkage, with assembly fragmentation handled explicitly |
| `20_clustering_threshold_sweep.sh` | rebuild the pan-genome across ten clustering thresholds |
| `21_ani_taxonomy.py` | genome-based species assignment by average nucleotide identity |
| `22_threshold_sweep_analysis.py` | what the thresholds change |

## `statistics/`

| Script | Stage |
|---|---|
| `09_marker_association_tests.py` | prevalence and pairwise association testing under every presence definition |
| `11_accessory_structure.py` | cluster validity, stability, circularity and Jaccard similarity |
| `12_phylogenetic_comparative.py` | phylogenetic signal, Pagel correlated evolution and the contrast test |
| `12_phylogenetic_comparative_reference_implementation.py` | the same tests implemented directly rather than vectorised, as a cross-check; its outputs are kept apart from the reported results |

## `validation/`

Four scripts that re-derive specific reported results independently of the
stage that produced them.

| Script | Checks |
|---|---|
| `V1_model_identifiability.py` | whether the SrfA x SrfC correlated-evolution statistic is identifiable at all |
| `V2_contrast_test_two_sided.py` | the contrast tests recomputed two-sided |
| `V3_cross_analysis_reconciliation.py` | testing denominators, clustering-membership reproducibility, the class C copy count, and ANI assignment against within-dataset clustering |
| `V4_flag_structurally_dependent_pairs.py` | which significant pairs are dependent by construction |

## `visualisation/`

| Script | Stage |
|---|---|
| `16_make_figures.py` | every figure, as 300 dpi PNG and vector SVG and PDF, with a manifest |

## Paths

No script contains an absolute path. `_paths.py` resolves two roots:

- the **repository**, for configuration, results, tables, processed data and
  figures;
- the **working data directory**, for the inputs that are retrieved rather
  than redistributed and the large intermediates derived from them. It
  defaults to `work/` and is overridden with `ECC_DATA_ROOT`.

`_paths.py` also maps a bare result or table file name to its place in the
repository, so a script never needs to know the directory layout. The two
shell scripts take the same environment variable and otherwise resolve their
paths relative to their own location.

## Conventions

- Random seeds are fixed at 42 wherever a result depends on one.
- A quantity that cannot be estimated is reported as not estimable, with the
  reason. No script substitutes a plausible value for a missing one.
- Scripts read their inputs read-only and never modify them.
- Every script prints what it wrote.

## A note on this code

These are the analysis scripts as run, with their paths parameterised for
this repository's layout and their documentation written for publication. No
computation, parameter, threshold or statistical procedure was changed in
preparing them for release. The figure script is the version that produced
the committed figures.
