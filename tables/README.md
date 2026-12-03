# Tables

39 result tables as CSV: 6 main and 33 supporting. Every value is produced by
a script in `../scripts/`, and the stage that produced each one is named
below.

## Main tables

| File | Contents | Produced by |
|---|---|---|
| `main/marker_panel_composition.csv` | every target with the families it maps onto, how many were kept or excluded and why, and its disposition in the panel | stage 5 |
| `main/marker_prevalence_by_scheme.csv` | prevalence of every target with Wilson 95% intervals, under every calling scheme | stage 9 |
| `main/marker_associations_scheme_A.csv` | all 136 pairwise associations under the single-cluster call, with conditional-MLE odds ratios, exact intervals, Fisher p-values and both Bonferroni denominators | stage 9 |
| `main/priority_associations_all_schemes.csv` | the associations of interest repeated under every scheme, with the reason for every combination that is not estimable | stage 9 |
| `main/phylogenetic_comparative_results.csv` | Pagel fits and contrast tests for every pair tested, with log-likelihoods, likelihood ratios, chi-square and bootstrap p-values, and contrast counts | stage 12 |
| `main/genomic_neighbourhoods.csv` | every gene pair in every genome carrying both, with contigs, intergenic distance, intervening coding sequences and classification | stage 10 |

## Supporting tables

| File | Contents | Produced by |
|---|---|---|
| `S1_genome_quality_control.csv` | recomputed assembly statistics for all candidate genomes, with the pass or fail at each selection stage | stage 1 |
| `S2_dataset_taxonomy.csv` | NCBI organism, strain, taxon id and annotation provenance for all 148 genomes | stage 2 |
| `S3_target_family_mapping.csv` | every target-to-gene-family assignment with the family's annotation profile | stage 5 |
| `S4_candidate_screening.csv` | the additional virulence-gene candidate screens and their outcome | stage 5 |
| `S5_prevalence_by_calling_scheme.csv` | per-target presence counts side by side under all six definitions | stage 5 |
| `S6_domain_validation_families.csv` | Pfam domain hits against the representative protein of every panel family | stage 6 |
| `S7_focus_family_domain_profiles.csv` | per-member domain architecture of the families that decide the panel | stage 6 |
| `S8_proteome_scan_coverage.csv` | proteome scan coverage per genome | stage 7 |
| `S9_domain_copy_number_by_genome.csv` | domain copy number per genome per target | stage 7 |
| `S10_pairwise_associations_all_schemes.csv` | every pairwise test under every scheme | stage 9 |
| `S10_pairwise_associations_all_schemes_flagged.csv` | the same table annotated with structural dependence and the reason for it | check 4 |
| `S11_cdi_sensitivity_simulation.csv` | what true odds ratio the CDI question could have detected at the observed margins | stage 9 |
| `S12_baseline_estimator_comparison.csv` | the baseline unconditional Fisher estimates against the conditional-MLE odds ratios with exact intervals, on identical contingency tables | stage 9 |
| `S13_neighbourhood_gene_loci.csv` | the coordinates of every gene used in the neighbourhood analysis | stage 10 |
| `S14_mobile_element_context.csv` | the mobile-element screen of the flanking regions | stage 10 |
| `S15_cluster_validation.csv` | cluster validity and stability across K and across distance metrics | stage 11 |
| `S16_jaccard_summary.csv` | Jaccard similarity on the full panel, the variable panel genes, and the whole pan-genome | stage 11 |
| `S17_cluster_chisquare.csv` | each gene tested across clusters, corrected as its own family | stage 11 |
| `S18_phylogenetic_signal.csv` | Fitch changes against the permutation null, and the D statistic, for every character | stage 12 |
| `S21_software_versions.csv` | the recorded software environment | stage 0 |
| `S24_cdi_locus_architecture.csv` | candidate CDI locus architecture per genome | stage 10 |
| `S25_deduplication_sensitivity.csv` | the associations recomputed after removing near-duplicate genomes | stage 9 |
| `S26_ani_reference_assignment.csv` | per-genome ANI assignment with the margin to the second-best reference | stage 21 |
| `S27_ani_reference_matrix.csv` | the full genome x reference ANI matrix | stage 21 |
| `S28_ani_reference_genomes.csv` | the reference panel with accessions and retrieval status | stage 21 |
| `S29_threshold_sweep_pangenome.csv` | pan-genome size and partition shares at every clustering threshold | stage 22 |
| `S30_threshold_sweep_targets.csv` | the fate of every panel target at every clustering threshold | stage 22 |
| `S31_functional_target_families.csv` | the families each target reaches under function-level closure | stage 5 |
| `S32_target_definition_overlap.csv` | which target definitions share genes or families, and how many | stage 5 |
| `S33_contrast_pvalues_one_vs_two_sided.csv` | every contrast p-value, one-sided as implemented and recomputed two-sided | check 2 |
| `S34_multiple_testing_denominators.csv` | targets, possible pairs, estimable pairs and the Bonferroni denominator per scheme | check 3 |
| `S35_ani_assignment_vs_clustering.csv` | reference-based assignment against within-dataset clustering | check 3 |
| `CDI_family_validation.csv` | every member of every CDI- or haemagglutinin-related family with its length, annotation and domain evidence | stage 6 |

## Conventions

- A quantity that cannot be estimated carries an explicit reason in a
  `reason` or `note` column, never a substituted number.
- An odds ratio that is unbounded above is reported as such with a one-sided
  bound; a Haldane-Anscombe value appears only in a column labelled as a
  sensitivity estimate.
- Both Bonferroni denominators are given: over all pairs within a scheme, and
  restricted to estimable pairs.
- Missing values are empty fields, never sentinels.
