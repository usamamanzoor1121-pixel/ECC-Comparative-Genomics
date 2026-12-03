# Stage 4 - genome-based taxonomic assignment

## Purpose

Assign each genome to a species by sequence identity rather than by its
deposited label, because within the *Enterobacter cloacae* complex the labels
are known to be unreliable - and 58 of the candidate assemblies carry an NCBI
"unverified source organism" flag.

## Inputs

| Input | Source |
|---|---|
| Nucleotide FASTA of the 148 genomes | stage 1 |
| 18 reference genomes | NCBI, retrieved by accession; listed in `../data/reference/ani_reference_genomes.tsv` |

The reference panel is 16 *Enterobacter* reference or type-strain genomes - one
per named species of the complex and its close relatives, 12 of the 16 being
type strains - plus *Klebsiella pneumoniae* HS11286 and *Escherichia coli* K-12
MG1655 as outgroups, both also type strains. 14 of the 18 are type strains
in total.

## Software

| Tool | Version | Role |
|---|---|---|
| sourmash | 4.9.4 | FracMinHash sketching and containment |
| NCBI Datasets | API v2alpha | reference retrieval |

## Parameters

| Parameter | Value |
|---|---|
| k-mer size | 31 |
| scaled | 1000 |
| ANI estimator | from average containment |
| species threshold | 95.0% |

## Commands

```bash
python scripts/genomics/21_ani_taxonomy.py
```

Network access to the NCBI Datasets API and genomes FTP is required on first
run; references are cached and fetched once.

## Outputs

| Output | Contents |
|---|---|
| `results/taxonomy/ani_taxonomy.json` | assignment counts, threshold crossings, margins and the within-dataset clustering |
| `tables/supplementary/S26_ani_reference_assignment.csv` | per-genome assignment with the margin to the second-best reference |
| `tables/supplementary/S27_ani_reference_matrix.csv` | the full genome x reference matrix |
| `tables/supplementary/S28_ani_reference_genomes.csv` | the reference panel with accessions and retrieval status |
| `tables/supplementary/S35_ani_assignment_vs_clustering.csv` | reference-based assignment against within-dataset clustering |

## Quality control

| Quantity | Value |
|---|---|
| genomes within 95% ANI of at least one reference | 138 of 148 |
| genomes below 95% to every reference | 10 (92.9-94.7% to their closest) |
| nearest reference for those 10 | *E. asburiae* (8), *E. quasihormaechei* (2) |
| median margin, best to second-best reference | 0.07 percentage points |
| genomes within one percentage point of a second species | 112 of 148 |
| species-level clusters among the 148 genomes | 8, of sizes 130, 6, 5, 2, 2, 1, 1, 1 |

Two independent views are reconciled: the 130-genome within-dataset cluster
corresponds **exactly** to the genomes assigned to *E. cloacae* and its
subspecies by reference comparison. The clustering is computed without
reference to any label, so the agreement is a genuine cross-check.

FracMinHash ANI is an estimator. It agrees closely with alignment-based ANI
above about 90% identity, which is the range that matters for the 95%
boundary, but it is an estimate and is reported as such.

## Interpretation

The dataset is confirmed to be an ECC collection: all 148 genomes sit nearest
to a named member of the complex. The ten unassigned genomes are **unassigned
at the threshold, not demonstrably outside the complex**; their nearest
relatives are *E. asburiae* and *E. quasihormaechei*, both ECC members, and
the most economical explanation is that the reference panel contains no
sufficiently close representative.

Species-level assignment within the complex is **not resolvable at this
precision**. A median margin of 0.07 percentage points between the best and
second-best species means that assignment is decided by a difference far
smaller than the estimator's own uncertainty. This is why no result in this
repository is stratified by species, and why the collection is treated
throughout as one complex-level sample. A study that needs species-resolved
conclusions would need multi-locus or whole-genome alignment-based assignment
against a denser reference panel.
