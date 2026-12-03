# Processed data

Small derived files that are the direct input to the statistical, comparative
and figure stages. They are committed so that every reported number can be
recomputed without rebuilding the pan-genome.

## Presence/absence matrices

One file per presence-calling definition. Rows are genomes (148), columns are
panel targets, values are 0 or 1.

| File | Definition | Columns |
|---|---|---|
| `presence_matrix_scheme_A.csv` | **A, single cluster** - a member of any keyword-matched gene family, cross-target-ambiguous families removed | 17 |
| `presence_matrix_scheme_B.csv` | **B, curated single family** - the one family whose members predominantly (>= 80%) carry the annotation | 21 |
| `presence_matrix_scheme_C.csv` | **C, gene annotation** - a gene in this genome is itself annotated with the target product | 21 |
| `presence_matrix_scheme_D.csv` | **D, function level with family closure** - a member of any family in which some gene anywhere in the pan-genome carries the annotation | 21 |
| `presence_matrix_scheme_D_pure.csv` | **D-pure** - the same closure restricted to families in which at least half the members carry the annotation | 21 |
| `presence_matrix_scheme_E.csv` | **E, protein domain** - any protein of the genome carries the target Pfam domain; uses no annotation text | 10 |

The column sets differ by design, which is why the multiple-testing
denominators differ between schemes; the reconciliation is in
`../../tables/supplementary/S34_multiple_testing_denominators.csv`.

Scheme E covers only the 10 targets for which a usable Pfam profile exists.
Two profiles matched nothing (SrfA, and PF18451 for the CdiA C-terminal
domain) and no profile exists for SrfC. Those limits are reported rather than
filled in.

## Other files

| File | Contents |
|---|---|
| `family_frequency.csv` | every one of the 23,657 gene families with the number of genomes carrying it and its persistent / shell / cloud assignment |
| `pangenome_rarefaction.csv` | cumulative and new gene families at every sample size from 1 to 148, over 500 random genome orders sampled without replacement, seed 42 |
| `core_loci_used.csv` | the 1,595 single-copy core loci used for the supermatrix, with trimmed lengths |

## Regenerating these files

| File | Produced by |
|---|---|
| `presence_matrix_scheme_{A,B,C,D,D_pure}.csv` | `scripts/genomics/05_marker_panel_mapping.py` |
| `presence_matrix_scheme_E.csv` | `scripts/genomics/07_protein_domain_scan_proteomes.py` |
| `family_frequency.csv` | `scripts/genomics/02_pangenome_summary.py` |
| `pangenome_rarefaction.csv` | `scripts/genomics/03_pangenome_openness.py` |
| `core_loci_used.csv` | `scripts/genomics/08_core_genome_alignment.py` |

Each needs the pan-genome and the per-gene table; see
[`../README.md`](../README.md).
