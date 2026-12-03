# Glossary

## Pan-genome terms

**Pan-genome** - the union of all gene families found across a set of genomes.

**Gene family** - a cluster of protein sequences grouped as the same gene.
Here, produced by MMseqs2 at 80% identity and 80% coverage. The thresholds are
part of the definition: at a different threshold the families are different
objects.

**Persistent / shell / cloud** - PPanGGOLiN's partition of gene families by
how widely they are distributed, fitted as a Bernoulli mixture on the
pan-genome graph. **Not** occupancy thresholds: in this dataset the persistent
partition spans 0.72-1.00 of genomes and the shell 0.10-0.71.

**Core genome** - families present in every genome. Distinct from
"persistent": 1,994 families are in all 148 genomes, while 3,958 are
persistent.

**Single-copy core** - families present in every genome in exactly one copy
with no fragment flag. 1,595 such loci were used for the phylogeny.

**Accessory genome** - everything that is not core; here, shell plus cloud.

**Open pan-genome** - one whose gene-family count has not saturated with the
genomes sampled.

**Heaps' law** - pan(n) = kappa * n^gamma, the power law fitted to cumulative
family count against genomes sampled. Gamma below 1 indicates an open
pan-genome. Gamma is method-dependent and its usual confidence interval
measures sampling order, not genome sampling.

**Rarefaction curve** - cumulative gene families against number of genomes
sampled, averaged over random genome orders.

**Defragmentation** - PPanGGOLiN's step that merges gene fragments into the
family of the complete gene they belong to.

## Taxonomy

**ECC** - *Enterobacter cloacae* complex: a group of closely related
genomospecies that single markers do not reliably separate.

**ANI** - average nucleotide identity. 95% is the conventional species
boundary for prokaryotes.

**FracMinHash** - the sketching method used by sourmash; ANI is estimated from
average containment between sketches. Alignment-free and fast; an estimator,
accurate above about 90% identity.

**Type strain** - the reference specimen that defines a named species.

**Margin (ANI)** - the difference between the best-matching and
second-best-matching reference. Here the median is 0.07 percentage points,
which is why species-level assignment within the complex is not resolvable.

## Presence calling

**Presence definition / calling scheme** - the rule that decides whether a
genome carries a target. Six are used; a prevalence is meaningless without
stating which.

| Scheme | Rule |
|---|---|
| **A** single cluster | a member of any keyword-matched family, ambiguous families removed |
| **B** curated single family | a member of the one family whose members predominantly (>= 80%) carry the annotation |
| **C** gene annotation | a gene in this genome is itself annotated with the target product |
| **D** function level with family closure | a member of any family in which some gene anywhere in the pan-genome carries the annotation |
| **D-pure** | the same closure restricted to families where at least 50% of members carry it |
| **E** protein domain | any protein of the genome carries the target Pfam domain; uses no annotation text |

**Family closure** - counting a genome as positive if it carries a member of
*any* family in which the annotation appears anywhere in the pan-genome. Robust
to annotation drift and family splitting; still selects families by annotation
text.

**Cross-target ambiguous family** - a family matching more than one target's
keywords, removed from the single-cluster call.

**Broad domain** - a target matching more than ten families, treated as too
diffuse to be a specific determinant and excluded.

**Structural dependence** - two targets whose definitions share or nest gene
families. An association between them is true by construction and is not a
finding.

**Not estimable** - an association that cannot be computed, usually because
one variable is constant under that definition. Reported with its reason; no
value is substituted.

## Determinants

**TPS, two-partner secretion** - a system in which a large exoprotein
(TpsA) is exported by a dedicated outer-membrane transporter (TpsB). The
shared N-terminal TPS domain is why CdiA toxins and filamentous
haemagglutinins cluster together.

**CDI, contact-dependent growth inhibition** - a TPS system in which CdiA,
exported by CdiB, delivers a C-terminal toxin domain into a neighbouring cell,
which survives only with the matching CdiI immunity protein.

**CdiA-CT** - the variable C-terminal toxin domain of CdiA, which determines
toxin activity and immunity specificity. Its Pfam profile (PF18451) matched
nothing here.

**CdiB / TpsB** - the outer-membrane transporter a CDI system requires. **No
such domain was detected in any gene family in this dataset**, which is why
functional CDI prevalence is not estimable.

**T6SS, type VI secretion system** - a contractile injection machine that
delivers effectors into adjacent cells. **TssG** is a baseplate component used
here as a core marker.

**Haemagglutinin** - filamentous haemagglutinin-family adhesin, exported by
TPS.

**Flagellin** - the structural subunit of the flagellar filament, among the
most variable proteins in the genome. Detected in all 148 genomes here, across
40 gene families.

**srfABC locus:** A three-gene locus comprising srfA, srfB and srfC,
structurally present in 146 genomes. All three genes are annotated as intact
coding sequences in 144 genomes; in the remaining two, srfB is annotated as
a pseudogene (one frameshifted and one containing an internal stop codon).
The pseudogenised copies occupy the expected srfB position between srfA and
srfC.

**AmpC / class C beta-lactamase** - a cephalosporinase. Intrinsic and
chromosomal in all ECC members; also found as acquired plasmid-mediated
enzymes such as DHA-1, CMY-4 and CMY-6. **Class C, not ESBL.**

**ESBL, extended-spectrum beta-lactamase** - Ambler **class A**. Distinct from
class C enzymes; no result here concerns ESBLs.

**MGE, mobile genetic element** - transposons, insertion sequences,
integrases, plasmids.

## Methods

**Pfam / profile HMM** - a profile hidden Markov model of a protein domain
family. Searching with one is independent of product annotation text.

**E-value** - expected number of chance hits at least as good as the one
observed. Thresholds here: 1e-5 full-sequence and 1e-5 best-domain.

**Supermatrix** - concatenated per-locus alignments analysed as one
alignment.

**LG + CAT** - an amino-acid substitution matrix (LG) with a
rate-category model of among-site rate variation.

**SH-like local support** - a fast approximate branch-support measure.

**Robinson-Foulds distance** - the number of splits present in one tree and
not the other. Normalised by the maximum possible. 1.00 means no shared
internal split beyond what the tip set forces.

**Fitch parsimony** - the minimum number of character-state changes a tree
requires.

**D statistic (Fritz & Purvis 2010)** - phylogenetic signal in a binary
character, calibrated so that D near 0 is a Brownian threshold model and D
near 1 is random association. Negative values indicate clumping stronger than
Brownian.

**Pagel's (1994) test** - correlated evolution between two binary characters,
comparing a four-state Markov model with independent (4-rate) and dependent
(8-rate) transition structures by likelihood ratio.

**Identifiability** - whether the data can distinguish the parameters of a
fitted model. A significant likelihood ratio from a non-identifiable model is
not evidence.

**Phylogenetic contrast test (Brynildsrud et al. 2016)** - counts
non-overlapping contrasting tip pairs supporting versus opposing an
association and applies an exact binomial test. Model-free; low power.

## Statistics

**Conditional MLE odds ratio** - the odds-ratio estimator matching Fisher's
exact test, appropriate for small or sparse tables.

**Exact (Cornfield) interval** - a confidence interval for the conditional
odds ratio, valid in small samples.

**Unbounded odds ratio** - what you have when a cell is zero. Reported with a
one-sided bound, never replaced by a continuity-corrected point estimate.

**Haldane-Anscombe correction** - adding 0.5 to every cell to force a finite
odds ratio. Used here only as a labelled sensitivity value.

**Wilson score interval** - a binomial confidence interval that behaves
correctly near 0 and 1, where the normal approximation does not.

**Bonferroni correction** - multiply p-values by the number of hypotheses.
Conservative; two denominators are reported here, over all pairs and over
estimable pairs only.

**Benjamini-Hochberg** - controls the false discovery rate; used for
exploratory families.

**Testing family** - the set of hypotheses a correction is applied over.
Named explicitly for every correction here, and never pooled across families.

**Adjusted Rand index** - agreement between two clusterings, corrected for
chance.

**Silhouette score** - how well each point sits in its cluster relative to
the nearest other cluster; must be computed on the same metric as the
clustering.

**Jaccard similarity** - intersection over union of two presence sets. Its
value depends entirely on the feature set it is computed over.

## This repository

**Working data directory** - where retrieved genomes, the pan-genome, cached
profiles and the large intermediates live. Defaults to `work/`; set with
`ECC_DATA_ROOT`. Never committed.

**Unresolved (neighbourhood analysis)** - two genes on different contigs whose
ends are close enough that a separation below 20 kb remains possible. Never
counted as evidence of physical separation.

**Primary run** - the pan-genome clustering and partitioning whose outputs the
reported results rest on, built at 80% identity and 80% coverage under an
unrecorded MMseqs2 build.

**Baseline (sweep)** - the 80/80 setting within the clustering-threshold
sweep, rebuilt under a recorded MMseqs2 build so that the sweep is internally
controlled.
