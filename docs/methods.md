# Methods

Every parameter is listed in
[`../config/analysis_parameters.yaml`](../config/analysis_parameters.yaml) and
every software version in
[`../config/software_versions.tsv`](../config/software_versions.tsv). The
per-stage pages in [`../workflow/`](../workflow/) give the commands.

## Dataset definition

219 candidate assemblies carrying the NCBI species label *Enterobacter
cloacae*, with both sequence and annotation available, were screened on
assembly statistics **recomputed from the nucleotide FASTA**: contig N50 at
least 10,000 bp, at most 500 contigs, genome size 4.0-7.0 Mb. 215 passed. Of
those, 148 were current (non-suppressed) RefSeq records and all 148 had GFF3
annotation. Recomputed verdicts agreed with the stored quality-control table in
every case.

## Pan-genome construction

PPanGGOLiN 2.3.2 was run on the RefSeq annotations of the 148 genomes.
Proteins were clustered with MMseqs2 at 80% identity and 80% coverage in mode
1 with defragmentation enabled and translation table 11. Families were
partitioned into persistent, shell and cloud by the Bernoulli mixture model on
the pan-genome graph, with the number of partitions fixed at 3, beta 0, free
dispersion off, maximum degree smoothing 10, ICL margin 0.05 and seed 42.

**The MMseqs2 build used for this clustering was not recorded** and cannot be
recovered. Its consequence is bounded in
[`reproducibility.md`](reproducibility.md).

Partition sensitivity was assessed by re-partitioning **copies** of the
pan-genome under K from 2 to 6, with graph smoothing off (beta 0) and on
(beta 2.5), and under automatic model selection over K 2-20. The stored
pan-genome was never written to.

Clustering sensitivity was assessed by rebuilding the pan-genome at six
identity values (0.50-0.95 at coverage 0.80) and five coverage values
(0.50-0.90 at identity 0.80), one dimension varied at a time, with every other
parameter held constant and every run - the 80/80 baseline included - built
under a single recorded MMseqs2 build
(`8cc5ce367b5638c4306c2d7cfc652dd099a4643f`). This is an internally controlled
comparison, not a reproduction of the primary clustering.

## Pan-genome openness

The rarefaction curve was recomputed by sampling genomes **without
replacement** at every sample size from 1 to 148, with 500 permutations per
sample size and seed 42. Heaps' law, pan(n) = kappa * n^gamma, was fitted three
ways: non-linear least squares on the per-permutation observations, ordinary
least squares on the log-log transform, and non-linear least squares on the
per-sample-size means. Gamma is reported with an analytic 95% interval and a
non-parametric bootstrap interval over permutation replicates, together with
goodness of fit, residual structure, and a sensitivity analysis excluding the
small-n region in which the power law behaves badly. The new-gene decay curve,
new(n) = A * n^(-alpha), was fitted as an independent check of openness.

## Taxonomic assignment

FracMinHash sketches (k = 31, scaled = 1000) were built with sourmash 4.9.4 for
every study genome and every reference, and ANI was estimated from average
containment. Each genome was assigned to the reference with the highest ANI
and the conventional 95% species threshold applied; the margin to the
second-best reference is reported alongside, because it decides whether an
assignment is meaningful. Pairwise ANI among all 148 study genomes was computed
so that species-level clusters could be counted without reference to any label.

FracMinHash ANI is an estimator. It agrees closely with alignment-based ANI
above about 90% identity, which is the range that matters for the 95%
boundary, and is reported as an estimate.

## The gene-level table

All downstream analyses read one table joining, for each of the 692,602 coding
sequences, its gene id, genome, contig, contig length, start, stop, strand,
position, product, protein name, gene type, fragment flag and gene family. It
was built from the **stored pan-genome itself** - exactly the annotation and
clustering the analysis used - rather than from a re-parse of the GFF3 files,
and a random sample of genes was cross-checked against the GFF3 files. A
family-level table records, for each family, its partition, size, genome
prevalence and the distinct NCBI product strings its members carry.

## Marker panel and presence calling

17 targets were mapped onto gene families by annotation-keyword rules applied
to the family annotation table. A target matching more than 10 families was
treated as a broad domain and excluded; families matching more than one target
were treated as cross-target-ambiguous and removed. The reassembled
single-cluster matrix was checked against the stored presence matrix.

Six definitions of gene presence were then applied:

| Scheme | Rule |
|---|---|
| **A** single cluster | a member of any keyword-matched family, ambiguous families removed |
| **B** curated single family | a member of the one family whose members predominantly (>= 80%) carry the annotation |
| **C** gene annotation | a gene in this genome is itself annotated with the target product |
| **D** function level with family closure | a member of any family in which some gene anywhere in the pan-genome carries the annotation |
| **D-pure** | the same closure restricted to families where at least 50% of members carry it |
| **E** protein domain | any protein of the genome carries the target Pfam domain |

Only E is independent of annotation text.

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

## Protein-domain evidence

Profile HMMs for a fixed, pre-specified list of Pfam families were retrieved
from the InterPro API and cached. Searches were run with pyhmmer (HMMER3) at a
full-sequence E-value of 1e-5 and a best-domain E-value of 1e-5, over three
scopes: the representative protein of all 23,657 families; every member protein
of the families the panel uses; and every protein of all 148 genomes, which
gives scheme E. A profile that could not be retrieved was reported as
`NOT_AVAILABLE` and excluded from the conclusions.

CdiA candidates were additionally scanned for the VENN / (Q/E)LYN-type motif
marking the CdiA-CT boundary (Aoki et al. 2010; Ruhe et al. 2013; Willett
et al. 2015), reported as supporting evidence and never as a sole criterion.

Scheme E covers 10 of the 17 targets. No Pfam profile exists for SrfC; the
SrfA and PF18451 (CdiA C-terminal domain) profiles were retrieved and matched
nothing. These limits are reported rather than filled in.

## Core-genome phylogeny

Loci were every gene family present in all 148 genomes in exactly one copy
with no gene flagged as a fragment: 1,619 candidates, of which 1,595 were
retained (15 dropped as too short after trimming, 9 as not translatable).
Coding DNA was taken from the pan-genome and translated with table 11. Each
locus was aligned independently with FAMSA via pyfamsa 0.7.0 using a UPGMA
guide tree. Alignment columns with more than 20% gaps were removed and loci
shorter than 50 positions after trimming were dropped. The retained loci were
concatenated into a 488,028-position supermatrix, of which 65,189 positions
(13.4%) are variable; per-genome missing data were at most 0.24%.

Maximum-likelihood inference used VeryFastTree 4.0.4 under LG + CAT with 20
rate categories and SH-like local support on six threads. A search on the full
supermatrix was attempted twice, with and without Gamma rescaling, and did not
complete within ten hours; the tree was therefore inferred from the variable
columns, the amino-acid analogue of a core-SNP alignment. Because constant
sites are removed and FastTree-family programs apply no ascertainment
correction, **branch lengths are substitutions per variable site and are not
comparable with substitutions per site over the whole core genome**. The
attempt and its outcome are recorded in the build JSON.

Robustness was assessed by inferring a second tree from a random half of the
loci and comparing topologies by Robinson-Foulds distance with DendroPy 5.1.3.
The same comparison was made against a tree inferred from one representative
protein per genome.

## Statistical analysis

Set out in full in [`statistical_analysis.md`](statistical_analysis.md). In
summary: two-sided Fisher exact tests; conditional maximum-likelihood odds
ratios with exact Cornfield intervals; unbounded estimates reported as
unbounded with a one-sided bound and a clearly labelled Haldane-Anscombe
sensitivity value; Wilson score intervals for prevalences; named testing
families corrected separately, Bonferroni for confirmatory families and
Benjamini-Hochberg for exploratory ones, with both the all-pairs and the
estimable-pairs denominators reported. All tests were repeated under every
presence definition. Seed 42 throughout.

## Accessory-genome structure

K-means was computed for comparability and compared with hierarchical
clustering on Jaccard and Hamming distances across K from 2 to 6, with
silhouette scores computed on the matching metric. Stability was assessed
against 50 random initialisations and 200 genome bootstrap replicates, with
agreement measured by adjusted Rand index. Circularity was quantified by
cross-tabulating clusters against the haemagglutinin / flagellin / TssG
profile and by re-clustering with those genes removed. Jaccard similarity was
recomputed on the full panel, on the variable panel genes only, and on the
whole 23,657-family pan-genome.

## Phylogenetic comparative analysis

Three tests, all pre-specified and all on the same tree.

Phylogenetic signal of each binary character: the minimum number of state
changes under Fitch parsimony against a null from 1,000 random permutations of
tip states, and the D statistic of Fritz and Purvis (2010) calibrated between a
Brownian threshold model and random association, with 500 simulations.

Pagel's (1994) test of correlated evolution: a four-state continuous-time
Markov chain on (00, 01, 10, 11) fitted by maximum likelihood with
Felsenstein's pruning algorithm under an independent model (4 rates) and a
dependent model (8 rates), compared by likelihood ratio, with a minimum branch
length of 1e-6. The chi-square(4) p-value is reported alongside a
parametric-bootstrap p-value over 100 replicates, because the asymptotic
approximation is unreliable at this sample size. **Identifiability is checked
before any likelihood ratio is interpreted**: unobserved joint states and
fitted rates on the optimiser boundary are reported, and the statistic is then
not interpreted.

The pairwise-comparison method of Brynildsrud et al. (2016): the maximum
number of non-overlapping contrasting tip pairs supporting versus opposing the
association, tested with an exact binomial test. As implemented the procedure
chooses the direction of the test from the data, which is anti-conservative, so
every contrast p-value was recomputed **two-sided** from the stored contrast
counts with Benjamini-Hochberg reapplied within the same family; both are
tabulated.

Associations of interest were re-tested on the independent half-loci tree.

## Genomic-neighbourhood analysis

For every genome carrying at least two members of a target set, contig, start,
stop and strand were recovered from the pan-genome annotation, and intergenic
distance and the number of intervening coding sequences computed. Pairs were
classified as same-contig/clustered (within 20,000 bp), same-contig/distant,
or different-contig. **Assembly fragmentation is handled explicitly**: a pair
on different contigs is reported as unresolved rather than unlinked whenever
either gene lies within 5,000 bp of a contig end, so that a limit of the
assembly is never read as a biological separation. Flanking regions of ten
coding sequences on each side were screened for mobile-genetic-element
annotation. A candidate CDI locus was defined as a CDI immunity gene within
10,000 bp of a two-partner-secretion or CDI-annotated gene on the same contig -
necessary but not sufficient for a functional system.

## Independent checks

Four scripts re-derive specific results independently of the stage that
produced them: the identifiability of the SrfA x SrfC correlated-evolution
statistic; the contrast tests recomputed two-sided; the reconciliation of the
multiple-testing denominators, the clustering-membership reproducibility, the
class C copy count and the ANI assignment against within-dataset clustering;
and the flagging of pairs that are dependent by construction.

## Figures

Generated from the stored results with matplotlib 3.11.2 at 300 dpi, with
vector SVG and PDF alongside. Magnitude is encoded with a single-hue ordinal
ramp; categorical hues are taken in a fixed, colour-vision-deficiency-checked
order and never cycled; no figure has two y-axes; every series carries a direct
label or a legend; a quantity that is not estimable is marked as such rather
than omitted.
