# Results

Machine-readable analysis output, grouped by stage. These files are the
authority for every number reported in `../docs/` and in the tables: the
documentation quotes them, and `../tests/test_result_consistency.py` checks
that the quotations match.

The JSON files are written by the stage named below. They are produced by
Python, so a few carry `NaN` for a quantity that does not exist; read them
with `json.load` rather than a strict parser.

## `pan_genome/`

| File | Contents |
|---|---|
| `ppanggolin_parameters.json` | the pan-genome run's own recorded parameters - clustering identity and coverage, mode, defragmentation, translation table, partitioning K, beta, ICL margin and seed - plus family, gene, genome and partition counts and the occupancy statistics of each partition |
| `pangenome_partition_summary.json` | family counts re-derived from the exported partitions and from the pan-genome metadata, with each partition described by its observed genome-frequency distribution |
| `heaps_law.json` | the rarefaction fit: gamma and kappa under three fitting methods, analytic and bootstrap intervals, goodness of fit, the small-n sensitivity analysis, and the new-gene decay exponent |
| `threshold_sweep.json` | what changes across ten clustering-threshold settings, and the 80/80 re-run compared with the primary run |

## `taxonomy/`

| File | Contents |
|---|---|
| `ani_taxonomy.json` | ANI assignment of all 148 genomes, how many exceed the 95% threshold, the margin to the second-best reference, and the species-level clustering of the genomes against one another |
| `dataset_reconciliation.json` | the candidate pool, the quality-control pass, the assembly-status screen and the final 148, with the reason each genome was dropped |

## `phylogeny/`

| File | Contents |
|---|---|
| `core_tree.nwk` | the core-genome maximum-likelihood tree: 148 tips, SH-like local support, branch lengths per variable site |
| `core_tree_halfloci.nwk` | the same inference from a random half of the loci, for topological robustness |
| `phylogeny_build.json` | locus selection, alignment and trimming statistics, supermatrix dimensions, tree statistics and support distribution, the Robinson-Foulds comparisons, and the record of the full-supermatrix attempt that did not complete |

## `marker_distribution/`

| File | Contents |
|---|---|
| `gene_table_build.json` | how the 692,602-gene table was built, and the result of the GFF3 cross-check |
| `panel_mapping_summary.json` | for every target: the families it maps onto, their member annotations, whether the single-cluster matrix was reproduced exactly, and the disposition of each target in the panel |
| `domain_validation.json` | Pfam profile retrieval, the family-level domain scan and the CdiA landmark search, with every profile that could not be retrieved or matched nothing reported as such |
| `domain_presence.json` | the full proteome scan: per-target domain presence across all 148 genomes, copy numbers, and the E-value thresholds used |

## `marker_associations/`

| File | Contents |
|---|---|
| `statistics.json` | prevalence with Wilson intervals, and pairwise associations with conditional-MLE odds ratios and exact intervals, under every calling scheme, with the testing family and denominator named for each correction |
| `phylogenetic_association.json` | phylogenetic signal of every character, Pagel correlated-evolution fits with chi-square and parametric-bootstrap p-values, and the contrast tests including the half-loci re-tests |
| `clustering_jaccard.json` | cluster validity across K and across metrics, stability under reinitialisation and resampling, the circularity quantification, and Jaccard similarity on three feature sets |
| `srfA_srfC_pagel_diagnostics.json` | why the SrfA x SrfC likelihood ratio is not interpretable: unobserved joint states and fitted rates on the optimiser boundary |
| `contrast_pvalues.json` | every contrast p-value recomputed two-sided, with Benjamini-Hochberg reapplied |
| `structural_pairs.json` | pairs whose definitions overlap or nest by construction, which stay in the denominators but are not findings |

## `genomic_neighbourhood/`

| File | Contents |
|---|---|
| `neighbourhood_analysis.json` | for each gene pair in each genome: contig, distance, intervening coding sequences, and classification as clustered, distant, different-contig or unresolved, plus the mobile-element screen of the flanking regions |

## `ampc/`

| File | Contents |
|---|---|
| `copy_number_resolution.json` | the chromosomal class C beta-lactamase copy count resolved at contig level, the multiple-testing denominators per scheme, the clustering-membership comparison between MMseqs2 builds, and the ANI reconciliation |
