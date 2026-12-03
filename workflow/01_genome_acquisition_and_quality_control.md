# Stage 1 - genome acquisition, quality control and dataset definition

## Purpose

Define the set of genomes the study analyses, and characterise the assembly
quality of each, so that every later result can be attributed to a known
collection with known limitations.

## Inputs

| Input | Source |
|---|---|
| 219 candidate assemblies, nucleotide FASTA | NCBI RefSeq, retrieved by accession |
| Protein FASTA for the same assemblies | NCBI RefSeq |
| GFF3 annotations | NCBI RefSeq |
| NCBI assembly-status screen | NCBI Datasets, recorded in `suppressed_check.log` |

Candidates are the assemblies carrying the NCBI species label *Enterobacter
cloacae* that were available with both sequence and annotation. All accessions
are in `../config/genome_accessions.tsv`; retrieval commands are in
`../data/metadata/sample_manifest.tsv`.

## Software

| Tool | Version | Role |
|---|---|---|
| NCBI Datasets | API v2alpha | retrieval |
| Python | 3.14.7 | quality-control statistics |
| pandas | 3.1.1 | tabulation |

## Parameters

Assembly statistics are **recomputed from the nucleotide FASTA**, not read
from a stored summary. The quality thresholds are:

| Threshold | Value |
|---|---|
| minimum contig N50 | 10,000 bp |
| maximum contigs | 500 |
| minimum genome size | 4.0 Mb |
| maximum genome size | 7.0 Mb |

## Commands

```bash
python scripts/data_processing/00_record_environment.py
python scripts/data_processing/01_genome_quality_control.py
```

## Outputs

| Output | Contents |
|---|---|
| `tables/supplementary/S1_genome_quality_control.csv` | every candidate with its recomputed statistics and its pass or fail at each selection stage |
| `results/taxonomy/dataset_reconciliation.json` | the counts at each stage and the reason for every exclusion |
| `config/software_versions.tsv` | the recorded software environment |
| `results/pan_genome/ppanggolin_parameters.json` | the pan-genome run's own recorded parameters |

## Quality control

Three successive screens, with the count surviving each:

| Screen | Result |
|---|---|
| sequence available | 219 candidates |
| recomputed assembly quality | 215 pass, 4 fail |
| NCBI assembly status current | 148 current, 67 suppressed |
| annotation available | 148 of 148 |

The recomputed verdicts were compared against the stored quality-control
table: **0 disagreements**, so the recomputation confirms rather than replaces
it. 58 of the candidates carry an NCBI "unverified source organism" anomaly
flag, which is one reason the species labels are not taken at face value and
genome-based assignment is done in stage 4.

The 148 analysed genomes:

| Property | Value |
|---|---|
| genome size | 4.48-5.57 Mb, median 5.02 |
| contigs | 1-436, median 52 |
| contig N50 | 27,871-5,464,191 bp, median 279,176 |
| closed (single-contig) assemblies | 10 |
| assemblies over 100 contigs | 39 |
| coding sequences per genome | 4,044-5,360, median 4,654 |
| coding sequences in total | 692,602 |
| duplicate accessions | none |

## Interpretation

This is a convenience sample of one public archive, selected by species label
and filtered on assembly quality and archive status. It is not a sample of the
*Enterobacter cloacae* complex as it occurs in nature, and no result here
should be read as a population estimate.

The 39 fragmented assemblies matter downstream: they are the reason the
genomic-neighbourhood analysis in stage 10 has to report some gene pairs as
unresolved rather than separated. The 67 suppressed records matter too -
excluding them is why the dataset is 148 rather than 215, and the exclusion is
on archive status alone, not on anything about the sequences.
