# Stage 5 - the gene-level table

## Purpose

Build the single table that every later stage reads, so that gene coordinates,
annotations and family membership all come from one place and cannot diverge
between analyses.

## Inputs

| Input | Source |
|---|---|
| `pangenome.h5` | stage 2 |
| exported partition lists | stage 2 |
| GFF3 annotations | stage 1, for the verification sample only |

## Software

| Tool | Version | Role |
|---|---|---|
| Python | 3.14.7 | table construction |
| PyTables | 3.11.1 | HDF5 access |
| pandas | 3.1.1 | tabulation |

## Parameters

No analytical parameters. One decision matters: the source is the **stored
pan-genome itself**, not a re-parse of the GFF3 files. The pan-genome holds
exactly the annotation and the clustering the analysis used, so reading from
it removes any possibility of the gene table and the family assignment
disagreeing.

## Commands

```bash
python scripts/data_processing/04_build_gene_table.py
```

## Outputs

| Output | Contents |
|---|---|
| `$ECC_DATA_ROOT/intermediate/gene_table.csv.gz` | all 692,602 coding sequences with gene id, genome, contig, contig length, start, stop, strand, position, product, protein name, gene type, fragment flag and family id |
| `$ECC_DATA_ROOT/intermediate/family_annotation.csv.gz` | one row per gene family with its partition, size, genome prevalence and the distinct NCBI product strings its members carry |
| `results/marker_distribution/gene_table_build.json` | the build record and the cross-check result |

Both tables are large and are regenerated rather than committed.

## Quality control

A random sample of genes is cross-checked against the GFF3 files for
coordinate and product agreement, and the result is recorded in the build
JSON. The per-genome gene counts are checked against the partition exports.

## Interpretation

The family annotation table is the one that decides what follows. It shows, for
each gene family, every distinct product string its members carry - and that is
what makes it possible to ask whether an annotation keyword picks out one
orthologous family or many, which is the question stage 6 is built around.

A keyword match on a single member is enough to label a whole family. Whether
that is reasonable depends entirely on how homogeneous the family is, and this
table is where that can be seen rather than assumed.
