# Stage 9 - prevalence, association statistics and accessory structure

## Purpose

Estimate how common each determinant is, test which pairs co-occur more often
than chance, and establish whether the accessory gene content of the collection
has reproducible structure.

## Inputs

| Input | Source |
|---|---|
| the six presence matrices | stages 6 and 7 |
| `gene_presence_absence.Rtab` | stage 2 |
| baseline pairwise Fisher table and K-means assignment | `$ECC_DATA_ROOT/output/`, for estimator and method comparison |

## Software

| Tool | Version | Role |
|---|---|---|
| scipy | 1.18.1 | Fisher exact test, conditional MLE odds ratios, exact intervals |
| statsmodels | 0.15.0 | multiple-testing correction, Wilson intervals |
| scikit-learn | 1.9.1 | K-means, silhouette, adjusted Rand index |
| Python | 3.14.7 | orchestration |

## Parameters and statistical conventions

| Convention | Choice |
|---|---|
| association test | Fisher exact, two-sided |
| odds ratio | conditional maximum likelihood |
| interval | exact Cornfield 95% |
| unbounded estimates | reported as unbounded with a one-sided bound; a Haldane-Anscombe value appears only as a labelled sensitivity estimate |
| prevalence interval | Wilson score 95% |
| confirmatory correction | Bonferroni over all unordered pairs within one scheme |
| also reported | Bonferroni restricted to estimable pairs |
| exploratory correction | Benjamini-Hochberg within the same family |
| alpha | 0.05 |
| seed | 42 |

Testing families are **named and corrected separately, never pooled**. The 136
panel pairs, the 9 cluster chi-square tests, the 12 within-cluster re-tests and
the scheme comparisons are four distinct families. Because the schemes have
different column sets by design, their denominators differ - 136 pairs for the
17-target single-cluster panel, 210 for the 21-column functional schemes, 45
for the 10-target domain scheme - and
`../tables/supplementary/S34_multiple_testing_denominators.csv` reconciles
them.

## Commands

```bash
python scripts/statistics/09_marker_association_tests.py
python scripts/statistics/11_accessory_structure.py
```

Both run from committed files.

## Outputs

| Output | Contents |
|---|---|
| `tables/main/marker_prevalence_by_scheme.csv` | prevalence with Wilson intervals under every scheme |
| `tables/main/marker_associations_scheme_A.csv` | all 136 single-cluster pairs |
| `tables/main/priority_associations_all_schemes.csv` | the associations of interest under every scheme, with a reason for every non-estimable combination |
| `tables/supplementary/S10_pairwise_associations_all_schemes.csv` | every pair under every scheme |
| `tables/supplementary/S11_cdi_sensitivity_simulation.csv` | the CDI power analysis |
| `tables/supplementary/S12_baseline_estimator_comparison.csv` | unconditional against conditional-MLE estimates on identical tables |
| `tables/supplementary/S25_deduplication_sensitivity.csv` | associations after removing near-duplicate genomes |
| `tables/supplementary/S15_cluster_validation.csv`, `S16_jaccard_summary.csv`, `S17_cluster_chisquare.csv` | accessory structure |
| `results/marker_associations/statistics.json`, `clustering_jaccard.json` | the full records |

## Headline associations

| Association | Estimate under the single-cluster call |
|---|---|
| Haemagglutinin/TPS x flagellin | OR 8.11 (95% CI 3.52-19.73), *P* = 4.5e-8, Bonferroni *P* = 6.2e-6 |
| T6SS TssG x flagellin | OR unbounded (>= 4.3), *P* = 5.5e-5 |
| SrfA x SrfC | OR unbounded (>= 20.6), *P* = 9.2e-5 |

Removing near-duplicate genomes leaves the first intact: OR 9.21 at 139
genomes and 8.12 at 131. Both flagellin associations become **inestimable**
under the four definitions in which flagellin is universal - which is not a
failure of the test but the correct consequence of a variable becoming
constant.

## The CDI question, answered as a power statement

Rather than appeal to low power, the attainable precision is computed. With the
observed margins, the smallest two-sided Fisher *P* reachable for the CDI
association is **0.021** - above the Bonferroni-corrected threshold for any
true effect size whatsoever. The test could not have produced a corrected
significant result no matter how strong the real effect, and
`S11_cdi_sensitivity_simulation.csv` gives the simulated detection rates
across true odds ratios from 0.01 to 50.

## Accessory structure, and why it is reported negatively

Three things decide whether a clustering of accessory gene content means
anything, and all three were tested.

**Metric.** K-means minimises Euclidean distance, which is not what binary
presence/absence data call for. It is computed for comparability and then
compared with hierarchical clustering on Jaccard and Hamming distances across
K from 2 to 6, with silhouette scores computed on the matching metric.

**Stability.** Membership is tested against 50 random initialisations and 200
genome bootstrap replicates, with agreement measured by adjusted Rand index.

**Circularity.** The same genes generate the clusters and are then tested for
differing between them. Clusters were cross-tabulated against the
haemagglutinin / flagellin / TssG profile, and the clustering was repeated with
those three genes removed.

Jaccard similarity was recomputed on three feature sets - the full panel, the
variable panel genes only, and the whole 23,657-family pan-genome - because a
mean similarity of 0.91 computed over 17 mostly invariant genes measures
something quite different from the same statistic computed over the pan-genome.

## Interpretation

The haemagglutinin-flagellin association is the one result that survives
everything asked of it: Bonferroni correction, replication under a second
presence definition using a different column, removal of near-duplicate
genomes, and - in stage 10 - two phylogenetic tests and re-fitting on an
independent tree.

The accessory-genome clustering does not. A three-cluster classification of
these genomes is largely a re-encoding of three variable genes, so a
chi-square test of those genes across the clusters cannot be independent
confirmation of their pairwise associations. Reporting that plainly is more
useful than reporting the clusters.

Two cautions apply to every association here. The odds ratios are
**unadjusted**: no covariate, no population structure and no sampling design
is modelled at this stage, which is what stage 10 is for. And an association
between two targets whose definitions share gene families is true by
construction; check 4 in stage 10 flags every such pair.
