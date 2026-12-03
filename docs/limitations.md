# Limitations

These are properties of the study as performed. They are listed here so that
no result is read further than it reaches.

## 1. The collection

148 assemblies drawn from **one public archive** and selected by species
label. This is a convenience sample, not a sample of the *Enterobacter
cloacae* complex as it occurs in nature. Clinical isolates, outbreak clusters
and well-studied lineages are over-represented in public archives relative to
environmental and commensal strains.

The pan-genome is open and this sample has not exhausted the gene pool: the
148th genome still contributes a mean of 60 new families. **Absolute counts
are therefore properties of this collection**, not estimates of a complex-wide
quantity, and the prevalences are prevalences within this collection.

67 candidate assemblies were excluded because their RefSeq records are
suppressed. The status does not say why - contamination, misidentification, or
supersession are all possible - so the exclusion is conservative but not
selective on anything about the sequences.

## 2. Assembly fragmentation

39 of the 148 assemblies exceed 100 contigs; only 10 are closed. For the
genomic-neighbourhood analysis this is a hard limit: between 4.9% and 12.8% of
genomes per gene pair cannot resolve whether two determinants lie within 20 kb.

Those pairs are reported as **unresolved** and are never counted as evidence of
physical separation. The resolvable count is given alongside the total in every
row. But unresolved is not the same as resolved, and a closed-genome collection
could in principle find linkage this one cannot rule out - though the median
separations observed (0.19-2.19 Mb) make that unlikely for the pairs examined.

Fragmentation also affects the acquired class C analysis: the DHA-1 copies sit
on contigs with a median length of 7,597 bp, so their plasmid context is
indicated by annotation rather than resolved by assembly.

## 3. Annotation dependence

Each of the 148 assemblies carries **its own RefSeq annotation release**, so a
gene can differ in annotation between genomes for reasons that have nothing to
do with their sequences.

Five of the six presence definitions rest on annotation text, and they are
exposed to this to different degrees. The gene-annotation-level call (C) is
most exposed: a gene is "absent" if this genome's annotation release did not
assign the product string. Family closure (D) reduces the dependence, because
the annotation need only appear somewhere in the pan-genome - but it does not
remove it, since the families a target reaches are still selected by matching
annotation text.

Only the protein-domain call (E) is independent of product annotation, and it
has a different limitation rather than a smaller one:

| Limit | Target |
|---|---|
| no Pfam profile exists | SrfC |
| profile retrieved, matched nothing | SrfA |
| profile retrieved, matched nothing | PF18451, CdiA C-terminal domain |

So scheme E covers 10 of the 17 targets, and its coverage gaps are reported
rather than filled. **There is no annotation-free definition that covers the
whole panel.**

## 4. Clustering thresholds

The sweep varied **one dimension at a time** about the 80/80 baseline.
Untested: interactions between identity and coverage, the clustering mode, the
defragmentation step, and the partitioning parameters.

The association tests were **not re-run within each sweep run**, so the effect
of the thresholds on the associations themselves is not quantified - only
their effect on pan-genome size, partition shares and the fate of each target.

The clustering thresholds are also not merely a scaling parameter: they decide
which sequences count as the same gene, and so what a named determinant is.
The intrinsic/acquired class C distinction, for example, holds at identity
>= 0.80 and collapses at <= 0.70.

## 5. ANI reference coverage

**One reference genome per named species.** Ten genomes fall below the 95%
threshold to every reference; their nearest relatives are named ECC members,
and the most economical explanation is the absence of a sufficiently close
representative in the panel. A denser panel might assign them.

FracMinHash ANI is an estimator. It agrees closely with alignment-based ANI
above about 90% identity, which is the range that matters for the 95%
boundary, but it is an estimate, and the margins that decide assignment within
the complex (median 0.07 percentage points) are far smaller than its
uncertainty. **Species-level assignment within the ECC is not resolvable at
this precision**, which is why no result is stratified by species.

## 6. Phylogenetic inference

**Recombination is not modelled.** The supermatrix assumes one topology for
all 1,595 loci, and recombination is pervasive in the *Enterobacterales*. The
tree summarises the dominant vertical signal rather than the history of any
single locus.

**Branch lengths are substitutions per variable site**, because the
maximum-likelihood search on the full 488,028-column supermatrix did not
complete in a usable time and the tree was inferred from the 65,189 variable
columns with no ascertainment correction. They are not comparable with
substitutions per site over the whole core genome. Topology, support and
relative branch lengths are unaffected.

The core-gene tree is also a tree of the **core** genome, used to correct
tests about **accessory** genes. That is standard practice and it is the right
correction available, but a core tree is not a perfect account of the history
of an accessory locus that may have arrived horizontally.

**Phylogenetic correction is evidence against clonal confounding.** It is not
evidence of functional interaction, co-regulation or shared acquisition.

## 7. The comparative models

Pagel's test assumes a time-homogeneous Markov process and a flat root prior,
and its asymptotic chi-square approximation is unreliable at this sample size -
which is why a parametric-bootstrap p-value is reported alongside it.

Where the model is not identifiable the statistic is **reported as not
interpretable**, which is the case for SrfA x SrfC: two of four joint states
are never observed and two of eight fitted rates sit on the optimiser
boundary.

The contrast test makes no model assumptions and is correspondingly much less
powerful; with 8 : 0 or 33 : 13 contrasts, these are small counts.

## 8. Multiple testing and structural dependence

Because every pair within a scheme is tested, the Bonferroni denominators
include pairs in which one variable is constant and no association can exist,
and pairs whose definitions overlap or nest by construction. Keeping them is
conservative, but it means the denominators are not a count of meaningful
hypotheses. Both the all-pairs and the estimable-pairs denominators are
reported for that reason.

12 of the 33 pairs reaching Bonferroni significance anywhere in the all-pairs
table are dependent by construction and are flagged; none is a finding.

## 9. No phenotypic data

Nothing in this study establishes:

- gene expression, under any condition;
- motility, adhesion or biofilm formation;
- interbacterial killing or CDI function;
- antimicrobial susceptibility or resistance phenotype;
- virulence in any infection model.

**No determinant association has been experimentally validated.** The
chromosomal class C enzyme confers resistance only when derepressed, and the
regulatory mutations that determine its expression were not examined.

## 10. Software provenance

The **MMseqs2 build used for the primary pan-genome clustering was not
recorded** and cannot be recovered. Re-running the same thresholds under a
recorded build recovers the family count to within five families (0.02%) and
leaves 99.50% of families with identical membership, which bounds the
consequence; it does not establish identical clustering.

The pyhmmer version used for the domain searches was also not recorded.

No claim of exact reproduction of the primary clustering step is made anywhere
in this repository. See [`reproducibility.md`](reproducibility.md).

## 11. Repository and citation status

| Item | Status |
|---|---|
| Authorship and affiliations | **confirmed** 3 December 2026 and recorded in `CITATION.cff` and `README.md`. Funding is not stated, and no ORCID identifier or email address is recorded, because none was supplied |
| Archived snapshot and DOI | **none minted** |
| External deposit of the derived results | **none**; this repository is the only location |

Nothing in this repository claims otherwise.

## What survives all of this

The findings that do not depend on the choices above:

- the pan-genome is open and cloud-dominated at every clustering threshold
  tested;
- flagellin-associated sequence is present in all 148 genomes, confirmed by
  an annotation-independent domain search;
- no CdiB/TpsB transporter domain is detectable, so functional CDI prevalence
  is not estimable;
- the haemagglutinin/TPS-flagellin association survives Bonferroni
  correction, two phylogenetic tests, an independent tree, a second presence
  definition and genome deduplication;
- the *srfABC* genes are adjacent in every genome carrying them, with no
  genome in which the assembly leaves the question open: a complete
  three-gene arrangement of intact coding sequences in 144, and the
  *srfB* position occupied by an annotated pseudogene in the other two of
  the 146 *srfA*/*srfC* carriers;
- an intrinsic chromosomal class C cephalosporinase is present in every
  genome, and acquired plasmid-mediated class C determinants in 6 of 148.
