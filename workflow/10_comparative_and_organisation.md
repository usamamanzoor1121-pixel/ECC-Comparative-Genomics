# Stage 10 - phylogenetic comparative analysis, genomic organisation and class C beta-lactamases

## Purpose

Establish whether the detected co-occurrences survive correction for shared
ancestry, whether the co-occurring determinants are physically linked, and how
the intrinsic and acquired class C beta-lactamases are distributed.

## Inputs

| Input | Source |
|---|---|
| `core_tree.nwk` and `core_tree_halfloci.nwk` | stage 8 |
| the presence matrices | stages 6 and 7 |
| `gene_table.csv.gz` and the domain hit table | stages 5 and 7 |
| the all-pairs association table | stage 9 |

## Software

| Tool | Version | Role |
|---|---|---|
| Python | 3.14.7 | model fitting |
| numpy | 2.5.3 | likelihood evaluation |
| scipy | 1.18.1 | optimisation, exact binomial test |
| statsmodels | 0.15.0 | Benjamini-Hochberg |
| DendroPy | 5.1.3 | tree handling |

## Parameters

| Parameter | Value |
|---|---|
| Fitch parsimony permutations | 1,000 |
| D-statistic simulations | 500 |
| Pagel parametric bootstrap replicates | 100 |
| minimum branch length | 1e-6 |
| contrast test | exact binomial, **two-sided** |
| neighbourhood clustered threshold | 20,000 bp |
| contig-edge distance | 5,000 bp |
| candidate CDI locus distance | 10,000 bp |
| flanking coding sequences screened | 10 |
| seed | 42 |

## Commands

```bash
python scripts/statistics/12_phylogenetic_comparative.py
python scripts/genomics/10_genomic_neighbourhood.py

# independent checks
python scripts/validation/V1_model_identifiability.py
python scripts/validation/V2_contrast_test_two_sided.py
python scripts/validation/V3_cross_analysis_reconciliation.py
python scripts/validation/V4_flag_structurally_dependent_pairs.py
```

## Outputs

| Output | Contents |
|---|---|
| `tables/main/phylogenetic_comparative_results.csv` | Pagel fits and contrast tests for every pair |
| `tables/main/genomic_neighbourhoods.csv` | every gene pair in every genome, with distance and classification |
| `tables/supplementary/S18_phylogenetic_signal.csv` | Fitch changes against the permutation null, and the D statistic |
| `tables/supplementary/S13_neighbourhood_gene_loci.csv`, `S14_mobile_element_context.csv`, `S24_cdi_locus_architecture.csv` | coordinates, mobile-element context and CDI locus architecture |
| `tables/supplementary/S33`, `S34`, `S35`, `S10_..._flagged.csv` | the four independent checks |
| `results/marker_associations/phylogenetic_association.json`, `srfA_srfC_pagel_diagnostics.json`, `contrast_pvalues.json`, `structural_pairs.json` | the full records |
| `results/genomic_neighbourhood/neighbourhood_analysis.json` | the linkage record |
| `results/ampc/copy_number_resolution.json` | the class C resolution and the three reconciliations |

## Three tests, deliberately not interchangeable

**Phylogenetic signal** of each character, by Fitch parsimony against a null
from 1,000 tip-state permutations, and by the D statistic of Fritz and Purvis
(2010). This establishes whether a character tracks lineage at all, which
decides whether correction is needed.

**Pagel's (1994) correlated evolution test**: a four-state continuous-time
Markov chain on (00, 01, 10, 11), fitted by maximum likelihood with
Felsenstein's pruning algorithm under an independent model (4 rates) and a
dependent model (8 rates), compared by likelihood ratio. The chi-square(4)
p-value is reported alongside a parametric-bootstrap p-value, because the
asymptotic approximation is unreliable at this sample size.

**The pairwise-comparison method of Brynildsrud et al. (2016)**: the maximum
number of non-overlapping contrasting tip pairs supporting versus opposing the
association, tested with an exact binomial test. This makes no model
assumptions at all.

## Results

| Association | Pagel | Contrast test | Status |
|---|---|---|---|
| Haemagglutinin/TPS x flagellin | LR 17.24, Bonferroni *P* = 0.017 | 33 : 13, two-sided *P* = 0.0045 | **supported** under the definitions in which flagellin is variable |
| T6SS TssG x flagellin | not significant after correction (Bonferroni *P* = 0.12) | 8 : 0, *P* = 0.0078 | **mixed support; suggestive** |
| SrfA x SrfC | **not interpretable** | not significant | explained by physical linkage |

The haemagglutinin-flagellin association also survives re-fitting on the
independent half-loci tree (LR 18.82, Bonferroni chi-square *P* = 0.0034).

The parametric bootstrap has a resolution floor: with 100 replicates and 10
fitted hypotheses the Bonferroni-corrected bootstrap *P* cannot fall below
0.099, and all three pairs sit at exactly that value. It therefore shows only
that each observed likelihood ratio exceeded all 100 null replicates, and the
chi-square Bonferroni values carry the significance statements.

## Identifiability is checked before a likelihood ratio is believed

The SrfA x SrfC likelihood ratio is significant and is **not reported as
evidence of correlated evolution**, because the model that produced it is not
identifiable: only two genomes lack the genes, so **two of the four joint
states are never observed**, and two of the eight fitted rate parameters come
to rest on the optimiser's boundary on both trees. The diagnostics are in
`srfA_srfC_pagel_diagnostics.json`. The non-parametric contrast test on the
same data is not significant, and the physical arrangement below explains the
co-occurrence without any correlated-evolution model.

## The contrast test is two-sided

As implemented, the contrast procedure chooses the direction of its test from
the data and then applies a one-sided exact binomial test in that direction.
A one-sided test whose direction is selected after seeing the data is
anti-conservative. Every contrast p-value is therefore recomputed two-sided
from the stored contrast counts, with Benjamini-Hochberg reapplied within the
same family; both are tabulated in `S33`. **No conclusion changes**, but the
two-sided values are the ones reported.

## Genomic organisation

Determinants that co-occur statistically are not physically associated;
the *srfABC* genes are adjacent in every genome carrying them:

| Gene pair | Carrying both | Resolvable | Unresolved | Median separation | Within 20 kb |
|---|---:|---:|---:|---:|---:|
| Haemagglutinin/TPS x flagellin | 78 | 68 | 10 (12.8%) | 2.19 Mb | 0 of 68 |
| Flagellin x TssG | 102 | 97 | 5 (4.9%) | 0.19 Mb | 0 of 97 |
| Haemagglutinin/TPS x TssG | 89 | 81 | 8 (9.0%) | 1.99 Mb | 0 of 81 |
| *srfA* x *srfB* | 144 | 144 | 0 | **5 bp** | 144 of 144 |
| *srfB* x *srfC* | 144 | 144 | 0 | **0 bp** | 144 of 144 |
| *srfA* x *srfC* | 146 | 146 | 0 | **2,983 bp** | 146 of 146 |

**What the three rows mean, and what they do not.** 146 genomes carry both
*srfA* and *srfC*; 144 of those also carry an intact *srfB* coding sequence.
The two exceptions - `GCF_004801595.1` and `GCF_018595775.1` - are not
missing the gene: each carries a RefSeq-annotated **pseudogene** at the
*srfB* position, `E7729_RS10190` (frameshifted) and `KKQ43_RS07360`
(internal stop), both with the product *virulence factor SrfB*. Pseudogenes
were excluded from the pan-genome because PPanGGOLiN was run with
`use_pseudo: false`, so those two genomes carry no *srfB* **call** while the
locus position is occupied. In both, no other coding sequence lies between
*srfA* and *srfC*.

So the locus is structurally present in all 146 carriers, and
**a complete three-gene arrangement of intact coding sequences is present in
144.** Nothing here should be read as 146 genomes carrying a complete
contiguous *srfABC* locus.

**How the distances were measured.** Each value is the edge-to-edge gap
between the closest pair of instances on the same contig - `max(start₂ −
stop₁, start₁ − stop₂, 0)` - so it is clamped at zero where two genes abut or
overlap. The *srfA*–*srfC* gap therefore spans *srfB* and the two short
intergenic gaps either side of it, which is why it is 2,983 bp rather than a
few base pairs; the median number of intervening coding sequences for that
pair is one. All three medians were re-derived independently from the
coordinates in `S13_neighbourhood_gene_loci.csv`.

A pair is **unresolved** when the two genes lie on different contigs whose ends
are close enough that a separation below 20 kb remains possible. Unresolved
pairs are never counted as evidence of physical separation, which is why the
resolvable count is reported alongside the total in every row.

## Class C beta-lactamases

An intrinsic chromosomal class C cephalosporinase is present in **every**
genome as a single locus, annotated across 26 product strings spanning CMH-3 to
CMH-24 alongside ACT-type alleles. A 149th copy in 148 genomes was resolved at
contig level: `GCF_014323445.1` carries a duplicated contig pair with an
identical 78-protein set in reverse order, so the extra copy is an assembly
artefact, not a second locus.

Acquired plasmid-mediated class C determinants occur in **6 of 148 genomes
(4.1%, 95% CI 1.9-8.6%)**: DHA-1 in four, CMY-4 and CMY-6 in one each. All six
carry mobile-element annotation within ten flanking coding sequences, and the
DHA-1 copies sit on contigs with a median length of 7,597 bp. These are class C
enzymes, not extended-spectrum beta-lactamases, which belong to Ambler class A.
The intrinsic/acquired distinction holds at clustering identity >= 0.80 and
collapses at <= 0.70, so it depends partly on the classification framework.

## Structural dependence

Of the 33 pairs reaching Bonferroni significance somewhere in the all-pairs
table, **12 are dependent by construction** - one target nested inside
another, or two targets sharing gene families under closure. They remain in
the table and in the denominators, which is the conservative choice, but none
of them is a finding. `S10_pairwise_associations_all_schemes_flagged.csv`
annotates every one with the reason.

## Interpretation

Phylogenetic correction is evidence **against clonal confounding**. It is not
evidence of functional interaction, co-regulation or shared acquisition, and no
result here is presented as such.

The haemagglutinin-flagellin association is robust in the specific sense that
it survives Bonferroni correction, two phylogenetic tests with different
assumptions, re-fitting on an independent tree, replication under a second
presence definition using a different column, and genome deduplication. Since
flagellin is detected in every genome, what covaries is not the presence of
flagellin but the sequence-cluster class it belongs to - so the association
describes covariation between allele classes, not between a gene and its
absence. The genes are 2.19 Mb apart in the median carrier and never within
20 kb in any resolvable genome, so whatever links them is not a shared locus.

*srfABC* is the opposite case: 5 bp and 0 bp spacing between neighbouring genes in all 144 genomes carrying three intact coding sequences is
conserved locus organisation, and it explains the statistical association
completely. Co-transcription has not been tested, and is not claimed.

Nothing in this stage establishes expression, motility, adhesion, interbacterial
killing or antimicrobial susceptibility. No determinant association has been
experimentally validated.
