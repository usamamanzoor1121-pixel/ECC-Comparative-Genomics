# Research objectives

Eight objectives, each with the stage that addresses it and the evidence that
answers it.

## 1. Characterise the architecture of the ECC pan-genome

Family counts, the persistent / shell / cloud partition, and the stability of
both.

Addressed by [stage 2](../workflow/02_pangenome_construction.md). The
partition is derived twice - from the exported partition files and from the
pan-genome's own metadata - and described by each partition's **observed**
genome-frequency distribution rather than assumed to correspond to an
occupancy threshold. Re-partitioning copies of the pan-genome under K from 2
to 6, with graph smoothing off and on and under automatic model selection,
returns K = 3.

The objective is met with one essential qualification: the absolute family
count is a property of the clustering thresholds. The threshold sweep
quantifies that, and it is reported before any absolute count.

## 2. Investigate genomic and taxonomic diversity

Assign each genome to a species by sequence identity rather than by its
deposited label.

Addressed by [stage 4](../workflow/04_taxonomic_assignment.md). ANI against 16
*Enterobacter* reference and type-strain genomes plus two outgroups, and
pairwise ANI among all 148 study genomes so that the number of species-level
clusters can be counted without reference to any label.

The objective is met at complex level and **not met at species level**: the
median margin between the best and second-best matching species is 0.07
percentage points, which is far smaller than the estimator's own uncertainty.
That is reported as a finding about the resolvability of the question, not as
an assignment.

## 3. Examine core-genome evolutionary relationships

A phylogeny adequate to support phylogenetic correction of the association
tests.

Addressed by [stage 8](../workflow/08_core_genome_phylogeny.md). 1,595
single-copy core loci, aligned per locus, trimmed, concatenated into a
488,028-position supermatrix, with maximum-likelihood inference under LG+CAT
and SH-like support. Robustness is assessed against an independent tree from a
random half of the loci.

## 4. Characterise selected virulence-associated and functional markers

A 17-target panel spanning interbacterial competition, motility, adhesion,
iron acquisition and beta-lactam resistance.

Addressed by [stage 6](../workflow/06_marker_panel_definition.md). The panel
is built explicitly from annotation-keyword rules, every target-to-family
assignment is tabulated with the family's annotation profile, and the panel's
composition - including every exclusion and its reason - is reported.

## 5. Assess marker associations using complementary frameworks

Addressed by [stage 9](../workflow/09_association_statistics.md). Exact tests
with conditional maximum-likelihood odds ratios and exact intervals, repeated
under all six presence definitions, with named testing families corrected
separately and both Bonferroni denominators reported.

The design decision that makes this objective answerable is that the six
definitions are **not** averaged or reconciled. A result that holds across
definitions that disagree about what the gene is can be attributed to the
organisms; a result that moves with the definition is a statement about
annotation and clustering.

## 6. Evaluate the influence of phylogenetic relationships

Addressed by [stage 10](../workflow/10_comparative_and_organisation.md).
Phylogenetic signal of every character by Fitch parsimony against a
permutation null and by the D statistic; Pagel's four-state correlated
evolution model with a parametric bootstrap; and the non-parametric
pairwise-comparison test of Brynildsrud et al.

Identifiability is checked before any likelihood ratio is interpreted. For
SrfA x SrfC it fails - two of four joint states are unobserved and fitted
rates sit on the optimiser boundary - and the statistic is reported as not
interpretable rather than as a result.

## 7. Investigate genomic neighbourhoods

Whether statistically associated determinants are physically close.

Addressed by [stage 10](../workflow/10_comparative_and_organisation.md). Real
intergenic distances and intervening coding sequences, with assembly
fragmentation handled explicitly: a pair on different contigs whose ends are
close enough that a short separation remains possible is reported as
**unresolved**, never as separated.

## 8. Characterise intrinsic and acquired AmpC determinants

Allele diversity, prevalence and mobile-element context.

Addressed by [stage 10](../workflow/10_comparative_and_organisation.md),
including the contig-level resolution of a 149th chromosomal copy in 148
genomes, which proved to be a duplicated contig pair in one assembly.

## What no objective covers

None of these objectives is phenotypic. The study characterises gene content
and its distribution. It does not measure expression, motility, adhesion,
interbacterial killing or antimicrobial susceptibility, and no association
reported here has been experimentally validated.
