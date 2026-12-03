# Statistical analysis

The conventions below are applied throughout, and each is stated with the
reason it was chosen. Every parameter is in
[`../config/analysis_parameters.yaml`](../config/analysis_parameters.yaml).

## Association testing

**Two-sided Fisher exact tests.** The contingency tables are small and
several have zero cells, so exact tests rather than chi-square. Two-sided
because no directional hypothesis was prespecified for any pair.

**Conditional maximum-likelihood odds ratios with exact Cornfield
intervals.** The sample odds ratio is biased in small tables and undefined
when a cell is zero. The conditional MLE is the estimator that matches the
exact test.

**Unbounded estimates are reported as unbounded.** Where a cell is zero the
odds ratio is unbounded above. Such a pair is reported with a one-sided bound
- for example "unbounded, >= 4.3" - and a Haldane-Anscombe continuity-corrected
value appears only in a column explicitly labelled as a sensitivity estimate.
It is never presented as the point estimate, because a continuity correction
invents the information that is missing.

**Every estimate carries an interval.** Odds ratios get exact 95% intervals;
prevalences get Wilson score intervals, which behave correctly near 0 and 1
where the normal approximation does not - and several prevalences here are at
0% or 100%.

## Multiple testing

The testing family and the number of hypotheses are **named for every
correction**, and the families are corrected separately rather than pooled:

| Family | Hypotheses | Correction |
|---|---|---|
| all unordered pairs of panel targets within one scheme | 136 (A), 210 (functional), 45 (E) | Bonferroni |
| the same restricted to estimable pairs | 36 (A), varies | Bonferroni, also reported |
| cluster chi-square tests | 9 | Benjamini-Hochberg |
| within-cluster re-tests | 12 | Benjamini-Hochberg |
| scheme comparisons | varies | Benjamini-Hochberg |

Two Bonferroni denominators are reported for every pairwise test, and both
are defensible for different reasons. **All pairs** is conservative and
assumption-free, but it includes pairs in which one variable is constant and
no association can exist, which makes the correction arbitrarily strict as
invariant targets are added. **Estimable pairs only** corrects over the tests
that could have produced a result, which is the family a reader is actually
scanning. Reporting both lets the reader choose; reporting one would be a
hidden choice.

`../tables/supplementary/S34_multiple_testing_denominators.csv` reconciles the
denominators across schemes and explains why they differ: the schemes resolve
the targets differently by design, so they genuinely have different numbers of
hypotheses.

## Structural dependence

Some pairs are dependent **by construction** - one target nested inside
another, or two targets sharing gene families under closure. An association
between them is true by definition and measures nothing.

These pairs are kept in the tables and in the denominators, which is the
conservative choice, and every one is flagged with its reason in
`../tables/supplementary/S10_pairwise_associations_all_schemes_flagged.csv`.
Of the 33 pairs reaching Bonferroni significance somewhere in the all-pairs
table, 12 are dependent by construction and none is reported as a finding.

## Not estimable is a result

Where an association cannot be estimated - because one variable is constant
under that definition, or because the two definitions share gene families -
the output records **the reason**, and no p-value or point estimate is
produced. Both flagellin associations become inestimable under the four
definitions in which flagellin is universal; that is the correct consequence
of a variable becoming constant.

## Power, stated rather than invoked

"Underpowered" is not an explanation unless the attainable precision is
computed. For the CDI association, the smallest two-sided Fisher *P*
obtainable **with the observed margins** is 0.021, which is above the
Bonferroni-corrected threshold for any true effect size whatsoever. A
simulation over true odds ratios from 0.01 to 50, with 20,000 replicates each,
gives the detection rate at every effect size
(`../tables/supplementary/S11_cdi_sensitivity_simulation.csv`).

## Phylogenetic correction

Co-occurrence between two genes can arise because the genes interact or
because the genomes carrying them share an ancestor. Three tests address this,
chosen deliberately to have different assumptions:

**Phylogenetic signal** (Fitch parsimony against 1,000 tip-state
permutations, and the D statistic of Fritz and Purvis with 500 simulations)
establishes whether a character tracks lineage at all. If it does not, no
correction is needed.

**Pagel's (1994) four-state model** is the parametric test. It fits the full
transition structure and so can distinguish correlated gain from correlated
loss, but it assumes a time-homogeneous Markov process and a flat root prior,
and its asymptotic chi-square approximation is unreliable at this sample size
- which is why a parametric-bootstrap p-value over 100 replicates is reported
alongside it.

**The pairwise-comparison test of Brynildsrud et al. (2016)** makes no model
assumptions at all: it counts non-overlapping contrasting tip pairs supporting
versus opposing the association and applies an exact binomial test. It is
insensitive to model misspecification and much less powerful.

A result supported by both the parametric and the non-parametric test is
better supported than one resting on either.

### A resolution limit in the parametric bootstrap

The parametric bootstrap uses 100 replicates, so the smallest p-value it can
return is 1/101 = 0.0099, and the Bonferroni-corrected value over the 10
fitted hypotheses cannot fall below **0.099**. All three priority pairs sit
at exactly that floor: an uncorrected bootstrap p of 0.0099 and a corrected
0.099.

This means the corrected bootstrap p-value **could not have reached 0.05 for
any pair, however strong the signal.** It is a resolution limit of the
chosen replicate count, not evidence against the associations, and the
bootstrap should be read only as "the observed likelihood ratio exceeded
every one of 100 null replicates" — which it did for all three. The
chi-square Bonferroni values, which carry no such floor, are the ones on
which the significance statements rest.

### Identifiability is checked before a likelihood ratio is believed

A significant likelihood ratio from a non-identifiable model is not evidence.
Before interpreting any Pagel result, the number of **observed joint states**
and the number of **fitted rates on the optimiser boundary** are recorded.

For SrfA x SrfC the check fails: only two genomes lack the genes, so two of
the four joint states are never observed and two of the eight rates sit on the
boundary on both trees. The likelihood ratio is significant and is **reported
as not interpretable**.

### The contrast test is two-sided

As implemented, the contrast procedure chooses the direction of its test from
the data (`positive = supporting >= opposing`) and then applies a one-sided
exact binomial test in that direction. A one-sided test whose direction is
selected after seeing the data is anti-conservative: it is not a prespecified
directional hypothesis.

Every contrast p-value was therefore recomputed two-sided from the stored
contrast counts, with Benjamini-Hochberg reapplied within the same family.
Both values are tabulated in
`../tables/supplementary/S33_contrast_pvalues_one_vs_two_sided.csv`. **No
conclusion changes**, and the two-sided values are the ones reported.

## Robustness

| Check | Applied to |
|---|---|
| repetition under all six presence definitions | every prevalence and every association |
| genome deduplication | the associations of interest |
| re-fitting on an independent half-loci tree | the associations that reached corrected significance |
| replication under a second definition using a different column | the haemagglutinin-flagellin association |
| clustering-threshold sweep | pan-genome size, partition shares, and the fate of every target |
| cluster stability and circularity | the accessory-genome classification |

## Estimator comparison

`../tables/supplementary/S12_baseline_estimator_comparison.csv` places the
baseline unconditional Fisher estimates beside the conditional-MLE odds ratios
with exact intervals, on identical contingency tables, so that the effect of
the estimator choice can be seen separately from the effect of the data.

## Determinism

Seed 42 wherever a result depends on one: rarefaction genome orders, bootstrap
resampling, K-means initialisation, permutation nulls, the parametric
bootstrap, and multi-start optimisation in the correlated-evolution model.
Re-running any statistical stage on the committed inputs reproduces the
reported values exactly.

## What the statistics cannot do

No model here adjusts for covariates, sampling design or population
structure beyond the phylogenetic correction. Phylogenetic correction is
evidence **against clonal confounding** - it is not evidence of functional
interaction, co-regulation or shared acquisition. And no statistical procedure
can repair a presence definition that does not correspond to the biological
entity named, which is why six definitions are reported rather than one.
