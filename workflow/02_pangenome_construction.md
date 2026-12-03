# Stage 2 - pan-genome construction, partitioning and threshold sensitivity

## Purpose

Group the 692,602 coding sequences of the 148 genomes into gene families,
partition those families by how widely they are distributed, and establish how
much of the result depends on the clustering thresholds chosen.

## Inputs

| Input | Source |
|---|---|
| GFF3 annotations of the 148 genomes | stage 1 |
| Nucleotide FASTA of the same genomes | stage 1 |

## Software

| Tool | Version | Role |
|---|---|---|
| PPanGGOLiN | 2.3.2 | pan-genome construction and partitioning |
| MMseqs2 | **build not recorded** for the primary run; `8cc5ce367b5638c4306c2d7cfc652dd099a4643f` for the sweep | protein clustering |
| Python | 3.14.7 | summary and sensitivity analysis |

## Parameters

Recorded inside the pan-genome itself and reproduced in
`../config/analysis_parameters.yaml`:

| Parameter | Value |
|---|---|
| clustering identity | 0.80 |
| clustering coverage | 0.80 |
| clustering mode | 1 |
| defragmentation | on |
| translation table | 11 |
| pseudogenes | not used |
| partitions (K) | 3 |
| beta (graph smoothing) | 0.0 |
| free dispersion | off |
| maximum degree smoothing | 10 |
| ICL margin | 0.05 |
| K search range | 3-20 |
| seed | 42 |

## Commands

```bash
# summary of the partition and the dataset's annotated taxonomy
python scripts/genomics/02_pangenome_summary.py

# partition sensitivity: re-partition copies under alternative settings
bash scripts/genomics/02b_partition_sensitivity.sh        # Linux or WSL

# clustering-threshold sweep: rebuild the pan-genome ten times
bash scripts/genomics/20_clustering_threshold_sweep.sh    # Linux or WSL
python scripts/genomics/22_threshold_sweep_analysis.py
```

## Outputs

| Output | Contents |
|---|---|
| `results/pan_genome/pangenome_partition_summary.json` | family counts re-derived from the exports and the metadata, with each partition's occupancy distribution |
| `results/pan_genome/threshold_sweep.json` | what changes across the ten threshold settings |
| `data/processed/family_frequency.csv` | every family with its genome count and partition |
| `tables/supplementary/S2_dataset_taxonomy.csv` | NCBI organism, strain, taxon id and annotation provenance per genome |
| `tables/supplementary/S29_threshold_sweep_pangenome.csv` | pan-genome size and partition shares at each threshold |
| `tables/supplementary/S30_threshold_sweep_targets.csv` | the fate of every panel target at each threshold |

## Quality control

The family counts are derived twice - from the exported partition files and
from the pan-genome's own metadata - and the two agree:

| Quantity | Value |
|---|---|
| gene families | 23,657 |
| persistent | 3,958 (16.7%) |
| shell | 1,738 (7.3%) |
| cloud | 17,961 (75.9%) |
| graph edges | 35,279 |
| families in a single genome | 8,821 |
| families in two genomes or fewer | 12,294 |
| families in every genome | 1,994 |

Each partition is described by its **observed** genome-frequency distribution
rather than assumed to correspond to an occupancy threshold: the persistent
partition spans 0.72-1.00 of genomes (mean 0.97), shell 0.10-0.71 (mean 0.25)
and cloud 0.01-0.09 (mean 0.02). "Persistent" is therefore a model assignment,
not a 97% occupancy rule, and the two are not interchangeable.

Partition sensitivity: re-partitioning copies of the pan-genome under K from 2
to 6, with graph smoothing off and on, and under automatic model selection,
returns **K = 3**.

## The threshold sensitivity, and why it is reported first

Across the ten clustering settings the pan-genome ranges from **18,068 to
38,213 families**, and the cloud share from 70.1% to 87.9%. The 80/80 run
repeated under a recorded MMseqs2 build recovers the primary family count to
within a few families.

## Interpretation

Two things follow, and both constrain how every later number should be read.

First, **no absolute pan-genome size is interpretable without its thresholds**.
A count of 23,657 families is a property of this collection *at 80% identity
and 80% coverage*, not a property of the complex. What survives the sweep is
the qualitative finding: the pan-genome is cloud-dominated at every setting
tested.

Second, the clustering threshold is not only a scaling parameter. It decides
which sequences are the same gene, so it decides what a named determinant
*is*. Relaxing identity to 0.70 merges the flagellin families into one; that
is the mechanism behind the presence-definition dependence that stages 6 and 7
quantify, observed from the clustering side rather than the annotation side.

The sweep varied one dimension at a time. Interactions between identity and
coverage, the clustering mode, the defragmentation step and the partitioning
parameters are untested, and the association tests were not re-run within each
sweep run.
