# Workflow

Ten stages, in the order they are performed. Each has its own page giving its
purpose, inputs, software and versions, parameters, the exact commands,
outputs, the quality-control checks applied, and how its result should be
read.

| Stage | What it does | Page |
|---|---|---|
| 1 | Genome acquisition, quality control and dataset definition | [01](01_genome_acquisition_and_quality_control.md) |
| 2 | Pan-genome construction, partitioning and threshold sensitivity | [02](02_pangenome_construction.md) |
| 3 | Pan-genome openness: rarefaction, Heaps' law, new-gene decay | [03](03_pangenome_openness.md) |
| 4 | Genome-based taxonomic assignment by average nucleotide identity | [04](04_taxonomic_assignment.md) |
| 5 | The gene-level table every later stage reads | [05](05_gene_table.md) |
| 6 | Marker panel definition and five annotation-based presence calls | [06](06_marker_panel_definition.md) |
| 7 | Protein-domain evidence and the annotation-independent presence call | [07](07_protein_domain_evidence.md) |
| 8 | Core-genome phylogeny | [08](08_core_genome_phylogeny.md) |
| 9 | Prevalence, association statistics and accessory-genome structure | [09](09_association_statistics.md) |
| 10 | Phylogenetic comparative analysis, genomic organisation and class C beta-lactamases | [10](10_comparative_and_organisation.md) |

## Dependency order

```mermaid
flowchart TD
    S1[1 - dataset definition] --> S2[2 - pan-genome]
    S1 --> S4[4 - ANI taxonomy]
    S2 --> S3[3 - openness]
    S2 --> S5[5 - gene table]
    S5 --> S6[6 - marker panel]
    S5 --> S7[7 - domain evidence]
    S5 --> S8[8 - core phylogeny]
    S6 --> S9[9 - statistics]
    S7 --> S9
    S8 --> S10[10 - comparative and organisation]
    S9 --> S10
    S5 --> S10
    S3 --> I[integrated interpretation]
    S4 --> I
    S10 --> I
```

Stage 2's threshold sweep and stage 7's proteome scan are the two expensive
steps; everything downstream of stage 6 runs in minutes from committed files.

## Execution status

This matters for anyone intending to re-run the work, so it is stated plainly
rather than implied.

| Stage | Runs from the repository alone? |
|---|---|
| 1 | **No** - needs the 148 assemblies and their annotations (~2 GB from NCBI) |
| 2 | **No** - needs the assemblies, PPanGGOLiN and MMseqs2 on Linux or WSL; the threshold sweep rebuilds the pan-genome ten times |
| 3 | **No** - needs the pan-genome's presence/absence export |
| 4 | **No** - needs the assemblies, sourmash, and network access to NCBI |
| 5 | **No** - needs the stored pan-genome (`pangenome.h5`, 1.4 GB) |
| 6 | **No** - needs the gene table from stage 5 |
| 7 | **No** - needs the proteomes and network access to InterPro for the Pfam profiles |
| 8 | **No** - needs the pan-genome and substantial compute |
| 9 | **Partly** - the prevalence and association tests read the committed presence matrices, but the script also reads the baseline pairwise Fisher table and the whole-pan-genome Jaccard matrix from the working data directory, and exits if they are absent |
| 10 | **Mostly** - the comparative tests, the neighbourhood analysis and checks 1, 2 and 4 run from committed files; check 3 needs the gene table, the threshold sweep and the ANI matrix from the working data directory |

Checks 1, 2 and 4 in `../scripts/validation/` were run from committed files
alone and completed. Check 3 was run the same way and exits: its
denominator reconciliation reads the committed matrices, but its other three
parts need the gene table, the threshold-sweep output and the within-dataset
ANI matrix, none of which is redistributed.

### What was actually run, and what it produced

These were executed from a copy of the repository with the working data
directory pointed at an empty folder, so that only committed files were
reachable:

| Script | Outcome |
|---|---|
| `12_phylogenetic_comparative.py` | ran; reproduced the three priority pairs exactly - LR 17.2422 / 12.7897 / 20.9811, the same chi-square p-values, and contrast counts 33:13, 8:0 and 2:0. The full run, with the parametric bootstrap over all pairs, exceeded a ten-minute probe budget and was not carried to completion |
| `16_make_figures.py` | ran; wrote all ten figures. Two independent renders were byte-identical to each other, and eight of the ten were byte-identical to the committed PNGs |
| `V1_model_identifiability.py` | ran |
| `V2_contrast_test_two_sided.py` | ran |
| `V4_flag_structurally_dependent_pairs.py` | ran |
| `V3_cross_analysis_reconciliation.py` | exited: three of its four parts need working data |
| `09_marker_association_tests.py` | exited: needs the baseline pairwise Fisher table |

The two figures that did not match byte-for-byte differ only in their
third panel. `pan_genome_composition` panel C reads the partition-sensitivity
runs from the working data directory and renders empty without them.
`accessory_genome_structure` panel 3 selects Jaccard rows by label, and the
committed image was rendered before that label was harmonised, so the
regenerated figure includes a row the committed one omits. Neither
difference is non-determinism: the script is deterministic, as the two
identical renders show.

The recomputation of every reported number from the stored results is what
`../tests/` exercises, and all 192 of those checks pass with no external
data.

## Conventions that hold across all stages

- **Seeds.** Fixed at 42 wherever a result depends on one: rarefaction genome
  orders, bootstrap resampling, K-means initialisation, permutation nulls,
  parametric bootstrap, and multi-start optimisation.
- **Read-only inputs.** No stage modifies its input. The pan-genome is never
  written to, including by the partition-sensitivity analysis, which works on
  copies.
- **Not estimable is a result.** Where a quantity cannot be estimated, the
  reason is recorded and no value is substituted.
- **Assembly limits are not biology.** Where assembly fragmentation prevents
  a determination, it is reported as unresolved rather than resolved in either
  direction.
