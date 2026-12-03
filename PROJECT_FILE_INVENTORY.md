# Project file inventory

Every file in this repository, what it is for, and why it is here - together with every file that was deliberately left out and the reason.

**Included:** 179 files, 8.8 MB.  
**Excluded and documented below:** 13 large inputs or intermediates and 7 categories of non-analysis material.

The machine-readable form of this inventory, including the exclusions, is `PROJECT_FILE_INVENTORY.csv` in the directory above this repository.

## Included files

### repository root

| File | Type | Size | Purpose |
|---|---|---|---|
| `.gitattributes` | configuration | 665 B | line endings and diff behaviour |
| `.gitignore` | configuration | 2.8 KB | excludes manuscripts, credentials, working data and large intermediates |
| `CHANGELOG.md` | documentation | 7.0 KB | what each release of this repository contains |
| `CITATION.cff` | citation metadata | 2.7 KB | machine-readable citation with the confirmed author list and affiliations |
| `LICENSE` | licence | 1.1 KB | MIT licence for the repository contents |
| `NOTICE.md` | file | 1.4 KB | repository file |
| `PROJECT_FILE_INVENTORY.md` | documentation | 22.0 KB | this inventory: every file, its purpose and the decision taken |
| `README.md` | documentation | 27.7 KB | entry point: question, methods, findings, limitations |
| `checksums.sha256.tsv` | integrity manifest | 19.4 KB | SHA-256 of every tracked file |
| `environment.yml` | configuration | 1.1 KB | conda environment including the non-Python tools |
| `requirements-dev.txt` | file | 526 B | repository file |
| `requirements.txt` | configuration | 780 B | pinned Python dependencies |

### `config/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `analysis_parameters.yaml` | configuration manifest | 9.0 KB | records the parameters, accessions and software versions the analysis used |
| `genome_accessions.tsv` | configuration manifest | 29.3 KB | records the parameters, accessions and software versions the analysis used |
| `project_config.yaml` | configuration manifest | 4.3 KB | records the parameters, accessions and software versions the analysis used |
| `software_versions.tsv` | configuration manifest | 2.0 KB | records the parameters, accessions and software versions the analysis used |

### `data/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | documentation | 5.7 KB | what this directory contains |

### `data/metadata/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `genome_metadata.tsv` | genome metadata | 29.3 KB | identifies and describes every analysed genome |
| `sample_manifest.tsv` | genome metadata | 24.7 KB | identifies and describes every analysed genome |

### `data/processed/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | processed data | 2.7 KB | direct input to the statistical and figure stages |
| `core_loci_used.csv` | processed data | 113.5 KB | direct input to the statistical and figure stages |
| `family_frequency.csv` | processed data | 978.4 KB | direct input to the statistical and figure stages |
| `pangenome_rarefaction.csv` | processed data | 11.1 KB | direct input to the statistical and figure stages |
| `presence_matrix_scheme_A.csv` | processed data | 9.3 KB | direct input to the statistical and figure stages |
| `presence_matrix_scheme_B.csv` | processed data | 10.5 KB | direct input to the statistical and figure stages |
| `presence_matrix_scheme_C.csv` | processed data | 10.5 KB | direct input to the statistical and figure stages |
| `presence_matrix_scheme_D.csv` | processed data | 10.5 KB | direct input to the statistical and figure stages |
| `presence_matrix_scheme_D_pure.csv` | processed data | 10.5 KB | direct input to the statistical and figure stages |
| `presence_matrix_scheme_E.csv` | processed data | 7.2 KB | direct input to the statistical and figure stages |

### `data/reference/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | reference manifest | 1.9 KB | identifies the ANI reference panel |
| `ani_reference_genomes.tsv` | reference manifest | 3.8 KB | identifies the ANI reference panel |

### `docs/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | documentation | 1.4 KB | background, methods, results, interpretation and limitations |
| `biological_interpretation.md` | documentation | 10.9 KB | background, methods, results, interpretation and limitations |
| `data_description.md` | documentation | 5.4 KB | background, methods, results, interpretation and limitations |
| `glossary.md` | documentation | 9.8 KB | background, methods, results, interpretation and limitations |
| `limitations.md` | documentation | 9.3 KB | background, methods, results, interpretation and limitations |
| `methods.md` | documentation | 13.2 KB | background, methods, results, interpretation and limitations |
| `reproducibility.md` | documentation | 8.0 KB | background, methods, results, interpretation and limitations |
| `research_objectives.md` | documentation | 4.9 KB | background, methods, results, interpretation and limitations |
| `research_overview.md` | documentation | 6.6 KB | background, methods, results, interpretation and limitations |
| `results.md` | documentation | 17.2 KB | background, methods, results, interpretation and limitations |
| `scientific_background.md` | documentation | 7.5 KB | background, methods, results, interpretation and limitations |
| `statistical_analysis.md` | documentation | 9.2 KB | background, methods, results, interpretation and limitations |

### `figures/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | figure manifest | 3.4 KB | caption and source files for each figure |
| `figure_manifest.csv` | figure manifest | 8.5 KB | caption and source files for each figure |

### `figures/main/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `cdi_locus_characterisation.pdf` | figure | 31.5 KB | main figure |
| `cdi_locus_characterisation.png` | figure | 273.0 KB | main figure |
| `cdi_locus_characterisation.svg` | figure | 138.5 KB | main figure |
| `core_genome_phylogeny.pdf` | figure | 31.0 KB | main figure |
| `core_genome_phylogeny.png` | figure | 119.8 KB | main figure |
| `core_genome_phylogeny.svg` | figure | 187.3 KB | main figure |
| `genomic_neighbourhood_analysis.pdf` | figure | 31.3 KB | main figure |
| `genomic_neighbourhood_analysis.png` | figure | 182.1 KB | main figure |
| `genomic_neighbourhood_analysis.svg` | figure | 149.3 KB | main figure |
| `marker_association_forest.pdf` | figure | 34.8 KB | main figure |
| `marker_association_forest.png` | figure | 312.5 KB | main figure |
| `marker_association_forest.svg` | figure | 160.2 KB | main figure |
| `marker_distribution.pdf` | figure | 27.8 KB | main figure |
| `marker_distribution.png` | figure | 166.8 KB | main figure |
| `marker_distribution.svg` | figure | 87.8 KB | main figure |
| `pan_genome_accumulation.pdf` | figure | 37.9 KB | main figure |
| `pan_genome_accumulation.png` | figure | 225.2 KB | main figure |
| `pan_genome_accumulation.svg` | figure | 111.8 KB | main figure |
| `pan_genome_composition.pdf` | figure | 27.8 KB | main figure |
| `pan_genome_composition.png` | figure | 154.2 KB | main figure |
| `pan_genome_composition.svg` | figure | 118.1 KB | main figure |

### `figures/supplementary/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `accessory_genome_structure.pdf` | figure | 28.1 KB | supporting figure |
| `accessory_genome_structure.png` | figure | 180.5 KB | supporting figure |
| `accessory_genome_structure.svg` | figure | 93.4 KB | supporting figure |
| `clustering_threshold_sensitivity.pdf` | figure | 27.6 KB | supporting figure |
| `clustering_threshold_sensitivity.png` | figure | 198.2 KB | supporting figure |
| `clustering_threshold_sensitivity.svg` | figure | 93.7 KB | supporting figure |
| `marker_panel_construction.pdf` | figure | 31.4 KB | supporting figure |
| `marker_panel_construction.png` | figure | 150.7 KB | supporting figure |
| `marker_panel_construction.svg` | figure | 79.1 KB | supporting figure |

### `results/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | documentation | 4.6 KB | what this directory contains |

### `results/ampc/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `copy_number_resolution.json` | result | 6.0 KB | class C beta-lactamase resolution |

### `results/genomic_neighbourhood/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `neighbourhood_analysis.json` | result | 12.9 KB | physical linkage |

### `results/marker_associations/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `clustering_jaccard.json` | result | 17.9 KB | association and comparative statistics |
| `contrast_pvalues.json` | result | 617 B | association and comparative statistics |
| `phylogenetic_association.json` | result | 56.6 KB | association and comparative statistics |
| `srfA_srfC_pagel_diagnostics.json` | result | 4.3 KB | association and comparative statistics |
| `statistics.json` | result | 38.7 KB | association and comparative statistics |
| `structural_pairs.json` | result | 3.8 KB | association and comparative statistics |

### `results/marker_distribution/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `domain_presence.json` | result | 5.6 KB | panel mapping and domain evidence |
| `domain_validation.json` | result | 34.6 KB | panel mapping and domain evidence |
| `gene_table_build.json` | result | 798 B | panel mapping and domain evidence |
| `panel_mapping_summary.json` | result | 56.5 KB | panel mapping and domain evidence |

### `results/pan_genome/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `heaps_law.json` | result | 5.2 KB | pan-genome composition and openness |
| `pangenome_partition_summary.json` | result | 1.8 KB | pan-genome composition and openness |
| `ppanggolin_parameters.json` | result | 1.9 KB | pan-genome composition and openness |
| `threshold_sweep.json` | result | 35.7 KB | pan-genome composition and openness |

### `results/phylogeny/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `core_tree.nwk` | result | 7.3 KB | core-genome tree and build record |
| `core_tree_halfloci.nwk` | result | 7.3 KB | core-genome tree and build record |
| `phylogeny_build.json` | result | 2.3 KB | core-genome tree and build record |

### `results/taxonomy/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `ani_taxonomy.json` | result | 4.5 KB | genome-based taxonomy and dataset reconciliation |
| `dataset_reconciliation.json` | result | 927 B | genome-based taxonomy and dataset reconciliation |

### `scripts/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | documentation | 4.3 KB | what this directory contains |
| `_paths.py` | file | 3.7 KB | repository file |

### `scripts/data_processing/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `00_record_environment.py` | analysis script | 5.3 KB | dataset construction |
| `01_genome_quality_control.py` | analysis script | 9.1 KB | dataset construction |
| `04_build_gene_table.py` | analysis script | 10.0 KB | dataset construction |

### `scripts/genomics/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `02_pangenome_summary.py` | analysis script | 7.9 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `02b_partition_sensitivity.sh` | analysis script | 2.6 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `03_pangenome_openness.py` | analysis script | 9.3 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `05_marker_panel_mapping.py` | analysis script | 28.5 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `06_protein_domain_scan_families.py` | analysis script | 16.5 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `07_protein_domain_scan_proteomes.py` | analysis script | 8.7 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `08_core_genome_alignment.py` | analysis script | 13.7 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `08b_core_genome_tree.py` | analysis script | 11.1 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `10_genomic_neighbourhood.py` | analysis script | 18.1 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `20_clustering_threshold_sweep.sh` | analysis script | 4.6 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `21_ani_taxonomy.py` | analysis script | 13.0 KB | pan-genome, taxonomy, domains, phylogeny, organisation |
| `22_threshold_sweep_analysis.py` | analysis script | 10.8 KB | pan-genome, taxonomy, domains, phylogeny, organisation |

### `scripts/statistics/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `09_marker_association_tests.py` | analysis script | 24.3 KB | association and comparative statistics |
| `11_accessory_structure.py` | analysis script | 14.0 KB | association and comparative statistics |
| `12_phylogenetic_comparative.py` | analysis script | 30.3 KB | association and comparative statistics |
| `12_phylogenetic_comparative_reference_implementation.py` | analysis script | 23.7 KB | association and comparative statistics |

### `scripts/validation/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `V1_model_identifiability.py` | validation script | 7.6 KB | independent check of a reported result |
| `V2_contrast_test_two_sided.py` | validation script | 5.3 KB | independent check of a reported result |
| `V3_cross_analysis_reconciliation.py` | validation script | 14.9 KB | independent check of a reported result |
| `V4_flag_structurally_dependent_pairs.py` | validation script | 5.3 KB | independent check of a reported result |

### `scripts/visualisation/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `16_make_figures.py` | analysis script | 53.0 KB | figure generation |

### `tables/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | documentation | 5.7 KB | what this directory contains |

### `tables/main/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `genomic_neighbourhoods.csv` | result table | 302.5 KB | main table |
| `marker_associations_scheme_A.csv` | result table | 30.3 KB | main table |
| `marker_panel_composition.csv` | result table | 2.8 KB | main table |
| `marker_prevalence_by_scheme.csv` | result table | 8.4 KB | main table |
| `phylogenetic_comparative_results.csv` | result table | 5.5 KB | main table |
| `priority_associations_all_schemes.csv` | result table | 6.4 KB | main table |

### `tables/supplementary/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `CDI_family_validation.csv` | result table | 36.7 KB | supporting table |
| `S10_pairwise_associations_all_schemes.csv` | result table | 235.0 KB | supporting table |
| `S10_pairwise_associations_all_schemes_flagged.csv` | result table | 256.7 KB | supporting table |
| `S11_cdi_sensitivity_simulation.csv` | result table | 552 B | supporting table |
| `S12_baseline_estimator_comparison.csv` | result table | 10.5 KB | supporting table |
| `S13_neighbourhood_gene_loci.csv` | result table | 235.3 KB | supporting table |
| `S14_mobile_element_context.csv` | result table | 134.8 KB | supporting table |
| `S15_cluster_validation.csv` | result table | 2.0 KB | supporting table |
| `S16_jaccard_summary.csv` | result table | 785 B | supporting table |
| `S17_cluster_chisquare.csv` | result table | 1.4 KB | supporting table |
| `S18_phylogenetic_signal.csv` | result table | 9.6 KB | supporting table |
| `S1_genome_quality_control.csv` | result table | 36.5 KB | supporting table |
| `S21_software_versions.csv` | result table | 932 B | supporting table |
| `S24_cdi_locus_architecture.csv` | result table | 11.3 KB | supporting table |
| `S25_deduplication_sensitivity.csv` | result table | 2.2 KB | supporting table |
| `S26_ani_reference_assignment.csv` | result table | 23.1 KB | supporting table |
| `S27_ani_reference_matrix.csv` | result table | 22.4 KB | supporting table |
| `S28_ani_reference_genomes.csv` | result table | 2.8 KB | supporting table |
| `S29_threshold_sweep_pangenome.csv` | result table | 1.1 KB | supporting table |
| `S2_dataset_taxonomy.csv` | result table | 30.5 KB | supporting table |
| `S30_threshold_sweep_targets.csv` | result table | 5.9 KB | supporting table |
| `S31_functional_target_families.csv` | result table | 13.4 KB | supporting table |
| `S32_target_definition_overlap.csv` | result table | 16.6 KB | supporting table |
| `S33_contrast_pvalues_one_vs_two_sided.csv` | result table | 2.4 KB | supporting table |
| `S34_multiple_testing_denominators.csv` | result table | 514 B | supporting table |
| `S35_ani_assignment_vs_clustering.csv` | result table | 444 B | supporting table |
| `S3_target_family_mapping.csv` | result table | 136.5 KB | supporting table |
| `S4_candidate_screening.csv` | result table | 5.6 KB | supporting table |
| `S5_prevalence_by_calling_scheme.csv` | result table | 1.7 KB | supporting table |
| `S6_domain_validation_families.csv` | result table | 1.6 MB | supporting table |
| `S7_focus_family_domain_profiles.csv` | result table | 7.1 KB | supporting table |
| `S8_proteome_scan_coverage.csv` | result table | 13.4 KB | supporting table |
| `S9_domain_copy_number_by_genome.csv` | result table | 7.0 KB | supporting table |

### `tests/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `README.md` | test | 2.0 KB | integrity and consistency check |
| `test_audit_corrections.py` | test | 13.7 KB | integrity and consistency check |
| `test_data_integrity.py` | test | 13.7 KB | integrity and consistency check |
| `test_input_files.py` | test | 12.5 KB | integrity and consistency check |
| `test_result_consistency.py` | test | 17.8 KB | integrity and consistency check |

### `workflow/`

| File | Type | Size | Purpose |
|---|---|---|---|
| `01_genome_acquisition_and_quality_control.md` | workflow documentation | 3.6 KB | per-stage inputs, parameters, outputs and quality control |
| `02_pangenome_construction.md` | workflow documentation | 4.7 KB | per-stage inputs, parameters, outputs and quality control |
| `03_pangenome_openness.md` | workflow documentation | 2.7 KB | per-stage inputs, parameters, outputs and quality control |
| `04_taxonomic_assignment.md` | workflow documentation | 3.9 KB | per-stage inputs, parameters, outputs and quality control |
| `05_gene_table.md` | workflow documentation | 2.3 KB | per-stage inputs, parameters, outputs and quality control |
| `06_marker_panel_definition.md` | workflow documentation | 6.6 KB | per-stage inputs, parameters, outputs and quality control |
| `07_protein_domain_evidence.md` | workflow documentation | 5.3 KB | per-stage inputs, parameters, outputs and quality control |
| `08_core_genome_phylogeny.md` | workflow documentation | 4.3 KB | per-stage inputs, parameters, outputs and quality control |
| `09_association_statistics.md` | workflow documentation | 6.4 KB | per-stage inputs, parameters, outputs and quality control |
| `10_comparative_and_organisation.md` | workflow documentation | 10.9 KB | per-stage inputs, parameters, outputs and quality control |
| `README.md` | workflow documentation | 5.9 KB | per-stage inputs, parameters, outputs and quality control |

## Excluded: large inputs and intermediates

These are needed to re-run the workflow but are retrieved from a public archive or regenerated by the stage that produces them. None is a reported result.

| File | Size | What it is | Why it is not here |
|---|---|---|---|
| `*.fna (148 assemblies)` | 1.9 GB total | genome assemblies | retrieved by accession from NCBI RefSeq |
| `*.gff3 (215 files)` | 93 MB total | genome annotations | retrieved by accession from NCBI RefSeq |
| `pangenome.h5` | 148.7 MB | partitioned pan-genome in PPanGGOLiN HDF5 format | regenerated by stage 2 from the retrieved annotations |
| `pangenomeGraph.gexf` | 86.4 MB | pan-genome graph export | regenerated by stage 2; not used by any downstream stage |
| `core_supermatrix.faa` | 68.9 MB | concatenated core-genome alignment | regenerated by stage 8 |
| `gene_table.csv.gz` | 24.2 MB | per-gene table of all 692,602 coding sequences | regenerated by stage 5 |
| `gene_families.tsv` | 20.0 MB | gene-to-family assignment | regenerated by stage 2 |
| `core_variable_sites.faa` | 9.2 MB | variable columns used for tree inference | regenerated by stage 8b |
| `family_representatives.faa` | 6.6 MB | representative protein per gene family | regenerated by stage 6 |
| `gene_presence_absence.Rtab (x10)` | 6-11 MB each | presence/absence matrices from the clustering-threshold sweep | regenerated by stage 2's sweep |
| `protein_domain_hits.csv.gz` | large | every protein-domain hit in all 148 proteomes | regenerated by stage 7 |
| `jaccard_pangenome.csv.gz` | large | whole-pan-genome Jaccard distance matrix | regenerated by stage 9's accessory-structure analysis |
| `ani_within_dataset.csv.gz` | large | all-pairs ANI among the 148 study genomes | regenerated by stage 4 |

## Excluded: material that is not analysis content

| Category | Why it is not here |
|---|---|
| manuscript drafts and submission documents | this repository holds the data, the code and the results; manuscripts are kept elsewhere and are excluded by .gitignore |
| cover letters and journal compliance material | not scientific content |
| bibliographic verification outputs | reference checking for a manuscript, not an analysis result |
| literature-comparison tables | curated comparison with other publications, not an output of this analysis |
| manuscript-generation and document-build scripts | produce documents, not results |
| local environment probes | no scientific content |
| comparison against a stored reference presence matrix | superseded by the estimator comparison in tables/supplementary/S12_baseline_estimator_comparison.csv, which is included |

## Checks applied before publication

| Check | Result |
|---|---|
| recursive search for manuscript, draft, cover-letter and submission material | none present |
| recursive search for credentials, tokens, API keys and secrets | none present |
| recursive search for absolute paths from the working environment | none present |
| recursive search for personal identifiers, usernames, email addresses and contact details | none present |
| every result file parses and every table has the expected shape | `tests/` - 192 checks |
| headline numbers in the documentation match the result files they quote | `tests/test_result_consistency.py` |
| SHA-256 recorded for every tracked file | `checksums.sha256.tsv` |
