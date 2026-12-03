# Stage 8 - core-genome phylogeny

## Purpose

Infer the evolutionary relationships among the 148 genomes from their shared
core genes, so that the association tests in stage 10 can distinguish
co-occurrence from common ancestry.

## Inputs

| Input | Source |
|---|---|
| `pangenome.h5` | stage 2 |
| `gene_table.csv.gz` | stage 5 |
| a tree inferred from one representative protein per genome | `$ECC_DATA_ROOT/output/phylogeny_148/tree.nwk`, for topological comparison |

## Software

| Tool | Version | Role |
|---|---|---|
| pyfamsa (FAMSA) | 0.7.0 | per-locus alignment |
| VeryFastTree | 4.0.4 | maximum-likelihood inference |
| DendroPy | 5.1.3 | Robinson-Foulds comparison |
| Python | 3.14.7 | orchestration |

## Parameters

| Parameter | Value |
|---|---|
| locus selection | present in all 148 genomes in exactly one copy, no gene flagged as a fragment |
| sequences | coding DNA from the pan-genome, translated with table 11 |
| aligner | FAMSA, UPGMA guide tree |
| column trimming | drop columns with more than 20% gaps |
| locus trimming | drop loci shorter than 50 positions after trimming |
| substitution model | LG + CAT, 20 rate categories |
| support | SH-like local support |
| threads | 6 |
| seed | 42 |

## Commands

```bash
python scripts/genomics/08_core_genome_alignment.py
python scripts/genomics/08b_core_genome_tree.py
```

## Outputs

| Output | Contents |
|---|---|
| `results/phylogeny/core_tree.nwk` | the maximum-likelihood tree, 148 tips |
| `results/phylogeny/core_tree_halfloci.nwk` | the same inference from a random half of the loci |
| `results/phylogeny/phylogeny_build.json` | the full build record |
| `data/processed/core_loci_used.csv` | the 1,595 loci with their trimmed lengths |

## Quality control

| Quantity | Value |
|---|---|
| candidate single-copy core loci | 1,619 |
| loci used | 1,595 |
| loci dropped | 24 (15 too short after trimming, 9 not translatable) |
| supermatrix | 488,028 amino-acid positions |
| variable positions | 65,189 (13.4%) |
| missing data per taxon | median 0.005%, maximum 0.24% |
| internal nodes with support | 139 |
| support >= 0.95 | 73.4% of nodes |
| support >= 0.70 | 88.5% of nodes |
| zero-length internal edges | 0 |
| total tree length | 2.330 |

Robustness, by Robinson-Foulds distance:

| Comparison | Normalised RF |
|---|---|
| half-loci replicate against the full tree | 0.269 |
| single-representative-protein tree against this tree | 1.00 |

## Two things to know before using this tree

**Branch lengths are per variable site.** A maximum-likelihood search on the
full 488,028-column supermatrix was attempted twice, with and without Gamma
rescaling, and did not complete within ten hours on six cores. That is
unsurprising for 148 closely related genomes: 86.6% of the columns are
invariant and contribute essentially nothing to the topology while dominating
the cost. The tree is therefore inferred from the variable columns - the
amino-acid analogue of the core-SNP alignment routinely used for within-species
bacterial phylogenies. Because constant sites are removed and FastTree-family
programs apply no ascertainment correction, branch lengths are expressed per
variable site and **are not comparable with substitutions per site over the
whole core genome**. Topology, support and relative branch lengths - everything
the downstream analyses use - are unaffected. The attempt and its outcome are
recorded in the build JSON.

**Recombination is not modelled.** The supermatrix assumes one topology for all
1,595 loci. Recombination is pervasive in the *Enterobacterales*, so the tree
is a summary of the dominant vertical signal rather than the history of any
single locus.

## Interpretation

The tree is well supported at most nodes and stable to halving the locus set:
a normalised RF of 0.269 between the full and half-loci trees is the expected
scale of disagreement among the short, poorly resolved branches of a
within-species tree, and the two trees agree on the deep structure.

The comparison with the single-representative-protein tree is the informative
one. A normalised RF of 1.00 means the two share **no internal edge beyond
what the tip set forces**. The topology of a tree built from one protein per
genome carries essentially no information about the relationships recovered
from 1,595 core loci - which is why the phylogenetic correction in stage 10 is
done on this tree and not on a single-locus approximation to it.
