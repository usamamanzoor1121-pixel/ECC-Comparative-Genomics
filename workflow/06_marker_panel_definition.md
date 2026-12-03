# Stage 6 - marker panel definition and presence calling

## Purpose

Map 17 named determinants onto pan-genome gene families, and then build
alternative mappings, so that the dependence of every later prevalence and
association on the mapping can be measured instead of assumed.

## Why this stage exists

A named determinant cannot be counted until it has been mapped onto gene
families, and that mapping requires two decisions: which sequence clusters
constitute the determinant, and how annotation text selects them. Both bite
hardest exactly where the biology is most interesting. Hypervariable surface
genes fragment across clusters at a fixed identity threshold, so one gene looks
like several; multidomain proteins that share a conserved module coalesce into
one cluster, so several genes look like one.

Rather than choose a mapping and hope, this stage builds five and stage 7 adds
a sixth that uses no annotation text at all.

## Inputs

| Input | Source |
|---|---|
| `gene_table.csv.gz` and `family_annotation.csv.gz` | stage 5 |
| `gene_presence_absence.Rtab` | stage 2 |
| keyword-to-family mapping that defines the panel | `$ECC_DATA_ROOT/output/marker_gene_family_mapping.tsv` |
| stored single-cluster presence matrix | `$ECC_DATA_ROOT/output/matrix_final_148.csv` |
| two candidate virulence-gene screens | `$ECC_DATA_ROOT/output/additional_virulence_genes_*.tsv` |

## Software

| Tool | Version |
|---|---|
| Python | 3.14.7 |
| pandas | 3.1.1 |

## Parameters

| Parameter | Value |
|---|---|
| broad-domain rule: a target matching more than this many families is excluded | 10 families |
| scheme B: minimum fraction of a family's members carrying the annotation | 0.80 |
| scheme D-pure: minimum fraction of a family's members carrying the annotation | 0.50 |

## The six definitions of presence

| Scheme | Rule | Independent of annotation text? |
|---|---|---|
| **A** single cluster | a member of any keyword-matched gene family, cross-target-ambiguous families removed | no |
| **B** curated single family | a member of the one family whose members predominantly (>= 80%) carry the annotation | no |
| **C** gene annotation | a gene in *this genome* is itself annotated with the target product | no |
| **D** function level with family closure | a member of any family in which some gene anywhere in the pan-genome carries the annotation | no |
| **D-pure** | the same closure restricted to families where at least half the members carry it | no |
| **E** protein domain (stage 7) | any protein of the genome carries the target Pfam domain | **yes** |

These six are **alternative analytical definitions, not statistically
independent measurements.** Five of the six read the same NCBI product
annotations, four of those traverse the same MMseqs2 gene families, and all
six are computed on the same 148 genomes, so their results are strongly
correlated by construction. What varying them measures is *sensitivity* -
how much a prevalence or an association depends on annotation text, on
gene-family assignment, and on domain-based classification. Agreement across
them is therefore evidence that a finding does not rest on one mapping
decision; it is not independent replication, and the p-values from different
schemes must not be combined or treated as repeated trials.

Scheme C is the most exposed to annotation drift: the 148 genomes carry 148
different RefSeq annotation releases, so a gene can be "absent" under C purely
because its genome was annotated in a different year. Scheme D is the call a
capability claim - adhesion, motility, competition - actually requires, and it
is robust both to annotation-version drift and to family splitting. But it is
not annotation-free: the families a target reaches are still selected by
matching annotation text somewhere in the pan-genome.

## Commands

```bash
python scripts/genomics/05_marker_panel_mapping.py
```

## Outputs

| Output | Contents |
|---|---|
| `data/processed/presence_matrix_scheme_{A,B,C,D,D_pure}.csv` | one presence/absence matrix per definition |
| `tables/main/marker_panel_composition.csv` | every target with its families, exclusions and disposition |
| `tables/supplementary/S3_target_family_mapping.csv` | every target-to-family assignment with the family's annotation profile |
| `tables/supplementary/S4_candidate_screening.csv` | the candidate screens and their outcome |
| `tables/supplementary/S5_prevalence_by_calling_scheme.csv` | per-target counts side by side under all six definitions |
| `tables/supplementary/S31_functional_target_families.csv` | the families each target reaches under closure |
| `tables/supplementary/S32_target_definition_overlap.csv` | which definitions share genes or families |
| `results/marker_distribution/panel_mapping_summary.json` | the full mapping record |

## Quality control

The single-cluster call is reassembled from the keyword rules and checked
against the stored matrix; the reproduction is recorded in the output JSON.
For every family a target maps onto, the distinct product strings of its
members are tabulated, so that a presence call can be judged rather than
trusted.

Panel construction from the keyword definitions: four broad categories matched
more than ten families each and were excluded as broad domains, and one
further exclusion - an integrase-matching rule reaching 8 families - leaves
eleven targets from the keyword rules, which with the hand-picked single-family
targets makes the 17-target panel.

`S32` records the definition overlaps, which matter because two targets that
share gene families cannot have an independent association: that is a property
of the definitions, not of the biology, and stage 10's check 4 flags every
such pair.

## Quantified definition dependence

Four of six variable targets change prevalence by more than 25 percentage
points between definitions:

| Target | A single cluster | D function level | E protein domain |
|---|---:|---:|---:|
| Structural flagellin | 68.9% | 100% | 100% |
| SrfB | 0% | 97.3% | 97.3% |
| Haemagglutinin/TPS | 61.5% | 85.1% | 81.1% |
| T6SS TssG | 94.6% | 95.9% | 96.0% |

## Interpretation

The spread between definitions is not noise to be averaged away; it is the
measurement. A target whose prevalence moves from 0% to 97.3% depending on the
definition has not been measured at all until the definition is stated, and
SrfB is exactly that case: no single cluster carries the annotation, yet almost
every genome carries a member of a family that does somewhere.

The practical consequence is that **every prevalence and every association in
this study is reported per definition**, and a finding is only treated as a
property of the organisms if it survives definitions that disagree about what
the gene is.
