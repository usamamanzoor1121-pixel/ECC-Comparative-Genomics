# Results

Every number below is a quotation from a file in [`../results/`](../results/)
or [`../tables/`](../tables/), named in the right-hand column or in the text.
Those files are the authority;
[`../tests/test_result_consistency.py`](../tests/test_result_consistency.py)
checks that these quotations still match them.

## 1. Pan-genome architecture

| Quantity | Value | Source |
|---|---|---|
| Gene families | 23,657 | `pan_genome/pangenome_partition_summary.json` |
| Genes clustered | 692,602 | same |
| Persistent | 3,958 (16.7%) | same |
| Shell | 1,738 (7.3%) | same |
| Cloud | 17,961 (75.9%) | same |
| Pan-genome graph edges | 35,279 | `pan_genome/ppanggolin_parameters.json` |
| Families in a single genome | 8,821 | `pan_genome/pangenome_partition_summary.json` |
| Families in two genomes or fewer | 12,294 | same |
| Families in every genome | 1,994 | same |

The counts were derived twice - from the exported partition files and from the
pan-genome's own metadata - and agree.

Each partition is described by its **observed** genome-frequency
distribution rather than assumed to correspond to an occupancy rule:

| Partition | Genome-frequency range | Mean |
|---|---|---|
| Persistent | 0.72-1.00 | 0.97 |
| Shell | 0.10-0.71 | 0.25 |
| Cloud | 0.01-0.09 | 0.02 |

"Persistent" is a model assignment, not a 97% occupancy threshold. Automatic
model selection, and re-partitioning copies of the pan-genome under K from 2 to
6 with graph smoothing off and on, return **K = 3**.

## 2. Openness

| Quantity | Value | Source |
|---|---|---|
| Heaps' exponent gamma | 0.386 (bootstrap 95% CI 0.384-0.388) | `pan_genome/heaps_law.json` |
| gamma on the log-log scale | 0.370 | same |
| New-gene decay exponent alpha | 0.540 (95% CI 0.533-0.547) | same |
| Mean new families from the 148th genome | 60 | same |

Both curves agree that the pan-genome is open. Two caveats belong with gamma
wherever it is quoted: the confidence interval reflects uncertainty from the
order in which these 148 genomes are added, **not** uncertainty about which
genomes were sampled; and gamma is method-dependent, so comparisons with
published values are only meaningful when the fitting method matches.

## 3. Threshold dependence

| Quantity | Range across ten settings | Source |
|---|---|---|
| Gene families | 18,068-38,213 | `pan_genome/threshold_sweep.json` |
| Cloud share | 70.1-87.9% | same |

The 80/80 run repeated under a recorded MMseqs2 build recovers the primary
family count to within a few families. **No absolute pan-genome size is
interpretable without its thresholds.** What survives the sweep is the
qualitative finding: the pan-genome is cloud-dominated at every setting tested.

## 4. Genome-based taxonomy

| Quantity | Value | Source |
|---|---|---|
| Within 95% ANI of at least one reference | 138 of 148 | `taxonomy/ani_taxonomy.json` |
| Below 95% to every reference | 10, at 92.9-94.7% | same |
| Nearest reference for those 10 | *E. asburiae* (8), *E. quasihormaechei* (2) | `S26_ani_reference_assignment.csv` |
| Median margin, best to second-best | 0.07 percentage points | `taxonomy/ani_taxonomy.json` |
| Within one percentage point of a second species | 112 of 148 | same |
| Species-level clusters among the 148 | 8: 130, 6, 5, 2, 2, 1, 1, 1 | same |

The 130-genome within-dataset cluster corresponds **exactly** to the genomes
assigned to *E. cloacae* and its subspecies by reference comparison
(`S35_ani_assignment_vs_clustering.csv`). The clustering uses no labels, so
the agreement is an independent check.

The ten unassigned genomes are **unassigned at the threshold, not
demonstrably outside the complex**: their nearest relatives are named ECC
members.

## 5. Dataset definition

| Screen | Surviving | Source |
|---|---|---|
| sequence and annotation available | 219 | `taxonomy/dataset_reconciliation.json` |
| recomputed assembly quality | 215 | same |
| NCBI assembly status current | 148 | same |
| GFF3 annotation present | 148 of 148 | same |

| Property | Min | Median | Max |
|---|---:|---:|---:|
| Genome size (Mb) | 4.48 | 5.02 | 5.57 |
| Contigs | 1 | 52 | 436 |
| Contig N50 (bp) | 27,871 | 279,176 | 5,464,191 |
| Coding sequences | 4,044 | 4,654 | 5,360 |

Closed assemblies: 10. Assemblies over 100 contigs: 39. Recomputed
quality-control verdicts disagreed with the stored table in 0 cases.

## 6. Presence calling depends on the definition

Four of six variable targets move by more than 25 percentage points
(`S5_prevalence_by_calling_scheme.csv`):

| Target | A single cluster | B curated family | C gene annotation | D closure | D-pure | E domain |
|---|---:|---:|---:|---:|---:|---:|
| Structural flagellin | 68.9% | 68.9% | 100% | 100% | 100% | 100% |
| SrfB | 0% | - | - | 97.3% | 97.3% | 97.3% |
| Haemagglutinin/TPS | 61.5% | - | - | 85.1% | - | 81.1% |
| T6SS TssG | 94.6% | - | - | 95.9% | - | 96.0% |
| FlhC flagellar regulator | 99.3% | 99.3% | 99.3% | 99.3% | 99.3% | - |

A dash marks a target that definition does not resolve to a comparable
column; the full matrix is in the table.

## 7. Flagellin is universal, not variable

| Quantity | Value | Source |
|---|---|---|
| Genomes with a flagellin-domain protein | 148 of 148 (100%) | `marker_distribution/domain_presence.json` |
| Flagellin-domain proteins detected | 717 | same |
| Gene families carrying them | 40 | same |
| Median copies per genome | 6 | same |
| Pfam profiles used | PF00669, PF00700 | same |

The commonest products are flagellar hook-associated protein FlgL (220),
flagellin N-terminal helical domain-containing protein (195) and flagellin
FliC (70).

**The single-cluster call's 68.9% is therefore the distribution of alleles
across sequence clusters, not the presence or absence of the gene.** Relaxing
the clustering identity threshold to 0.70 merges those families, confirming the
mechanism from the clustering side independently of the annotation side.

Marker association analyses involving flagellin evaluate variation in
sequence-cluster or allele classes, not binary gene presence.

## 8. Associations

Under the single-cluster call (`tables/main/marker_associations_scheme_A.csv`):

| Association | OR (95% CI) | Fisher *P* | Bonferroni *P* |
|---|---|---|---|
| Haemagglutinin/TPS x flagellin | 8.11 (3.52-19.73) | 4.5e-8 | 6.2e-6 |
| T6SS TssG x flagellin | unbounded (>= 4.3) | 5.5e-5 | - |
| SrfA x SrfC | unbounded (>= 20.6) | 9.2e-5 | - |

Phylogenetic correction (`marker_associations/phylogenetic_association.json`,
`tables/main/phylogenetic_comparative_results.csv`):

| Association | Pagel LR | Pagel Bonferroni *P* | Contrasts | Two-sided *P* |
|---|---|---|---|---|
| Haemagglutinin/TPS x flagellin | 17.24 | 0.017 | 33 : 13 | 0.0045 |
| T6SS TssG x flagellin | - | 0.12 (not significant) | 8 : 0 | 0.0078 |
| SrfA x SrfC | **not interpretable** | - | - | not significant |

Robustness of the haemagglutinin-flagellin association
(`S25_deduplication_sensitivity.csv`):

| Check | Result |
|---|---|
| Bonferroni correction over 136 pairs | survives |
| Pagel's test | significant after correction |
| Contrast test, two-sided | significant |
| Re-fitting on the independent half-loci tree | survives |
| Replication under scheme B, different column | survives |
| Removing near-duplicate genomes | OR 9.21 at n = 139; OR 8.12 at n = 131 |

Both flagellin associations become **inestimable** under the four definitions
in which flagellin is universal. That is the correct consequence of a variable
becoming constant, not a failure of the test.

The haemagglutinin-flagellin association also survives re-fitting on the
independent half-loci tree (LR 18.82, Bonferroni chi-square *P* = 0.0034).

The parametric bootstrap carries a resolution floor and is reported with
one: at 100 replicates and 10 fitted hypotheses the corrected bootstrap
*P* cannot fall below 0.099, and all three pairs sit at exactly that value.
The bootstrap therefore shows only that each observed likelihood ratio
exceeded all 100 null replicates; the significance statements rest on the
chi-square Bonferroni values. See [`statistical_analysis.md`](statistical_analysis.md).

From `marker_associations/srfA_srfC_pagel_diagnostics.json`: only two genomes
lack the genes, so **two of the four joint states are never observed**, and
two of the eight fitted rate parameters come to rest on the optimiser's
boundary on both the full and the half-loci tree. The non-parametric contrast
test on the same data is not significant, and the physical arrangement
(section 10) explains the co-occurrence without any correlated-evolution model.

### The CDI question as a power statement

With the observed margins the smallest two-sided Fisher *P* attainable for the
CDI association is **0.021** - above the Bonferroni-corrected threshold for
any true effect size whatsoever (`S11_cdi_sensitivity_simulation.csv`). The
test could not have produced a corrected significant result however strong the
real effect.

### Multiple-testing denominators

From `S34_multiple_testing_denominators.csv`:

| Scheme | Targets | Possible pairs | Estimable pairs |
|---|---:|---:|---:|
| A single cluster | 17 | 136 | 36 |
| Functional schemes (B, C, D, D-pure) | 21 | 210 | varies |
| E protein domain | 10 | 45 | varies |

The denominators differ because the schemes resolve the targets differently
by design - the functional schemes split the single CDI target into four
distinct quantities, rename the two AmpC targets and add a T6SS core target.
Both the all-pairs and the estimable-pairs denominators are reported for every
test.

Of the 33 pairs reaching Bonferroni significance anywhere in the all-pairs
table, **12 are dependent by construction** and are flagged with the reason in
`S10_pairwise_associations_all_schemes_flagged.csv`. None is a finding.

## 9. Contact-dependent inhibition

CDI-associated annotation is common, but it resolves into several distinct and
non-equivalent quantities (`S5_prevalence_by_calling_scheme.csv`,
`marker_distribution/domain_validation.json`,
`genomic_neighbourhood/neighbourhood_analysis.json`):

| Quantity | Prevalence |
|---|---|
| Protein annotated as a named CdiA toxin | 0.68% (1 genome) |
| CDI toxin, single-cluster call | 2.70% (4 genomes) |
| CDI immunity proteins | 50.7-70.3% |
| Any CDI-related annotation | 50.7-89.2% |
| CDI effector candidates | 0.68-79.1% |
| Genomes with a CDI immunity gene | 102 |
| Immunity gene within 10 kb of a TPS- or CDI-annotated gene | 52 genomes (35.1%), median spacing 5 bp |
| **CdiB/TpsB transporter domain** | **0 families matched** |
| **Complete functional CDI system** | **not estimable** |

Domain evidence: the families annotated as CDI immunity proteins are small and
carry no TPS domain. The single family annotated as a CdiA toxin, and the
ambiguous family carrying mixed CDI and haemagglutinin annotation, are large
TPS-domain proteins. CdiA toxins and filamentous haemagglutinins share an
N-terminal two-partner secretion module, so at standard clustering thresholds
they group together and product annotation cannot separate them.

A two-partner secretion domain (PF05860) was detected in 119 genomes (80.4%),
194 proteins across 6 families, median 2 copies per carrier.

**No figure in this repository is the prevalence of functional CDI systems.**
Establishing that would require CdiA C-terminal domain typing and
transporter-level evidence.

## 10. Genomic organisation

From `tables/main/genomic_neighbourhoods.csv` and
`genomic_neighbourhood/neighbourhood_analysis.json`:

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
pairs are never counted as evidence of physical separation.

The ambiguous two-partner-secretion family - the family carrying mixed CDI and
haemagglutinin annotation - behaves the same way:

| Gene pair | Carrying both | Resolvable | Unresolved | Median separation | Within 20 kb |
|---|---:|---:|---:|---:|---:|
| TPS ambiguous family x flagellin | 91 | 89 | 2 | 1.16 Mb | 0 of 89 |
| TPS ambiguous family x TssG | 110 | 103 | 7 | 1.35 Mb | 0 of 103 |

The class C beta-lactamases are never adjacent either, which is consistent
with the acquired determinants being carried on mobile elements rather than
inserted beside the chromosomal locus:

| Gene pair | Carrying both | Resolvable | Unresolved | Within 20 kb |
|---|---:|---:|---:|---:|
| Chromosomal class C x acquired CMY | 2 | 2 | 0 | 0 of 2 |
| Chromosomal class C x acquired DHA-1 | 4 | 2 | 2 | 0 of 2 |

The determinants that co-occur statistically are **not** physically
associated. The *srfABC* genes are adjacent wherever they occur, which explains their statistical
association completely; co-transcription was not tested and is not claimed.

## 11. Class C beta-lactamases

From `ampc/copy_number_resolution.json` and `S14_mobile_element_context.csv`:

| Quantity | Value |
|---|---|
| Genomes with an intrinsic chromosomal class C cephalosporinase | 148 of 148, single locus each |
| Distinct product strings for it | 26, spanning CMH-3 to CMH-24 alongside ACT-type alleles |
| Genomes with an acquired plasmid-mediated class C determinant | 6 of 148 (4.1%, 95% CI 1.9-8.6%) |
| Acquired alleles | DHA-1 (4), CMY-4 (1), CMY-6 (1) |
| Acquired copies with mobile-element annotation within 10 flanking CDS | 6 of 6 |
| Median contig length carrying DHA-1 | 7,597 bp |

A 149th chromosomal copy across 148 genomes was resolved at contig level:
`GCF_014323445.1` carries a duplicated contig pair with an identical
78-protein set in reverse order, so the extra copy is an assembly artefact,
not a second locus.

These are **class C enzymes, not extended-spectrum beta-lactamases**, which
belong to Ambler class A. The intrinsic/acquired distinction holds at
clustering identity >= 0.80 and collapses at <= 0.70, so it depends partly on
the classification framework.

## 12. Core-genome phylogeny

From `phylogeny/phylogeny_build.json`:

| Quantity | Value |
|---|---|
| Candidate single-copy core loci | 1,619 |
| Loci used | 1,595 |
| Supermatrix positions | 488,028 |
| Variable positions | 65,189 (13.4%) |
| Maximum missing data per taxon | 0.24% |
| Internal nodes with support | 139 |
| Support >= 0.95 | 73.4% |
| Support >= 0.70 | 88.5% |
| Zero-length internal edges | 0 |
| Total tree length | 2.330 |
| Normalised RF, half-loci replicate vs full tree | 0.269 |
| Normalised RF, single-representative-protein tree vs this tree | 1.00 |

Branch lengths are **substitutions per variable site** and are not comparable
with substitutions per site over the whole core genome; see
[`methods.md`](methods.md).

The single-representative-protein tree shares **no internal edge** with this
tree beyond what the tip set forces, which is why phylogenetic correction is
done on the supermatrix tree.

## 13. Accessory-genome structure

From `marker_associations/clustering_jaccard.json` and
`S15_cluster_validation.csv`, `S16_jaccard_summary.csv`:

A three-cluster classification of these genomes is largely a **re-encoding of
three variable genes**. Clusters cross-tabulate against the haemagglutinin /
flagellin / TssG profile, and re-clustering with those genes removed changes
membership. A chi-square test of those genes across the clusters therefore
cannot be independent confirmation of their pairwise associations.

Jaccard similarity depends entirely on the feature set it is computed over: a
mean of 0.9127 across the 17-target panel (10,878 genome pairs, 29.7% of pairs
identical) measures something quite different from the same statistic over the
whole 23,657-family pan-genome. All three feature sets are reported.
