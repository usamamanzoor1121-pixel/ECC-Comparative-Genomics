# Data description

## The collection

| Property | Value |
|---|---|
| Genomes analysed | 148 |
| Source | NCBI RefSeq |
| Selection | assemblies carrying the species label *Enterobacter cloacae* |
| Candidate pool | 219 with both sequence and annotation available |
| Passed recomputed quality control | 215 |
| Current (non-suppressed) archive records among those | 148 |
| Coding sequences | 692,602 |
| Distinct annotation releases | 148 |

Every accession, with assembly statistics, organism label, strain, taxon id,
annotation release and date, and NCBI status, is in
[`../config/genome_accessions.tsv`](../config/genome_accessions.tsv) and
[`../data/metadata/genome_metadata.tsv`](../data/metadata/genome_metadata.tsv).
[`../data/metadata/sample_manifest.tsv`](../data/metadata/sample_manifest.tsv)
adds a ready-made retrieval command for each.

## Assembly quality

Statistics were **recomputed from the nucleotide FASTA files**, not read from a
stored summary. The recomputed verdicts were then compared with the stored
quality-control table: 0 disagreements.

| Property | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Genome size (Mb) | 4.48 | 5.02 | 5.57 |
| Contigs | 1 | 52 | 436 |
| Contig N50 (bp) | 27,871 | 279,176 | 5,464,191 |
| Coding sequences | 4,044 | 4,654 | 5,360 |

| Count | Value |
|---|---|
| Closed (single-contig) assemblies | 10 |
| Assemblies over 100 contigs | 39 |
| Duplicate accessions | none |

Thresholds applied: contig N50 at least 10,000 bp, at most 500 contigs, genome
size between 4.0 and 7.0 Mb.

## How the 148 were selected

| Screen | Surviving |
|---|---|
| sequence and annotation available | 219 |
| recomputed assembly quality | 215 (4 failed) |
| NCBI assembly status current | 148 (67 suppressed) |
| GFF3 annotation present | 148 of 148 |

The second-largest exclusion - 67 suppressed records - is on **archive status
alone**. A suppressed RefSeq record may have been withdrawn for contamination,
for misidentification, or because it was superseded; the status does not say
which. Excluding them is conservative and is why the dataset is 148 rather
than 215.

58 of the candidates carry an NCBI "unverified source organism" anomaly flag.
That is one reason the species labels are not taken at face value, and why
genome-based assignment is a stage of this workflow.

## Taxonomic composition

Assignment is by average nucleotide identity, not by deposited label; see
[`../workflow/04_taxonomic_assignment.md`](../workflow/04_taxonomic_assignment.md).

| Result | Value |
|---|---|
| Within 95% ANI of at least one *Enterobacter* reference | 138 of 148 |
| Below 95% to every reference | 10, at 92.9-94.7% to their closest |
| Nearest reference for those 10 | *E. asburiae* (8), *E. quasihormaechei* (2) |
| Median margin, best to second-best reference | 0.07 percentage points |
| Within one percentage point of a second species | 112 of 148 |
| Species-level clusters among the 148 genomes | 8: sizes 130, 6, 5, 2, 2, 1, 1, 1 |

The 130-genome within-dataset cluster corresponds exactly to the genomes
assigned to *E. cloacae* and its subspecies by reference comparison. The
clustering uses no labels, so the agreement is a genuine cross-check.

**Species-level assignment within the complex is not resolvable at this
precision.** No result in this repository is stratified by species.

## Reference genomes

18 genomes form the ANI reference panel: 16 *Enterobacter* reference or
type-strain genomes - one per named species of the complex and its close
relatives, 12 of the 16 being type strains - plus *Klebsiella pneumoniae*
HS11286 and *Escherichia coli* K-12 MG1655 as outgroups, both of which are
also type strains. 14 of the 18 are type strains in total; the four
*Enterobacter* entries that are not are *E. cloacae*, *E. cloacae* subsp.
*cloacae*, *E. cloacae* subsp. *dissolvens* and *E. bugandensis*. Accessions and roles are in
[`../data/reference/ani_reference_genomes.tsv`](../data/reference/ani_reference_genomes.tsv).

One genome per named species is the minimum that makes assignment possible,
and it is also the main limitation of the taxonomic result: the ten unassigned
genomes are most economically explained by the absence of a sufficiently close
representative in the panel, not by their lying outside the complex.

## Derived data in this repository

| File | Contents |
|---|---|
| `../data/processed/presence_matrix_scheme_*.csv` | one 148 x target presence/absence matrix per presence definition |
| `../data/processed/family_frequency.csv` | all 23,657 gene families with genome count and partition |
| `../data/processed/pangenome_rarefaction.csv` | the rarefaction curve over 500 random genome orders |
| `../data/processed/core_loci_used.csv` | the 1,595 single-copy core loci with trimmed lengths |

## What is not in this repository

Genome sequences, annotations, the stored pan-genome and the large
intermediates are retrieved or regenerated rather than redistributed.
[`../data/README.md`](../data/README.md) gives the expected directory layout
and the retrieval commands.

## Provenance and terms

All sequence data are public NCBI RefSeq records, subject to
[NCBI's data usage policies](https://www.ncbi.nlm.nih.gov/home/about/policies/).
Pfam profile HMMs are subject to the
[InterPro/Pfam terms](https://www.ebi.ac.uk/interpro/). **No sequencing was
performed for this study**, and no new sequence data were generated. The
derived tables, matrices and figures are original work under the repository
licence.
