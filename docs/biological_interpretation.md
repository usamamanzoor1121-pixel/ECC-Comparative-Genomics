# Biological interpretation

What the results mean, and how far each reaches. The numbers are in
[`results.md`](results.md); the constraints on reading them are in
[`limitations.md`](limitations.md).

## The pan-genome is open, and that is a statement about sampling

75.9% of the 23,657 gene families occur in a small minority of genomes, and
accumulation has not saturated at 148 genomes: the 148th still contributes a
mean of 60 new families. For a species complex that spans soil, water, plant
material, the mammalian gut and the hospital environment, an open pan-genome
with a large rare fraction is the expected result - it reflects extensive
horizontal gene transfer and ecological breadth rather than anything
remarkable about this collection.

The right reading of 23,657 is therefore *this many families in these 148
genomes at these clustering thresholds*. The threshold sweep makes the second
qualification concrete: across ten settings the count ranges from 18,068 to
38,213. A number quoted without its thresholds is not comparable with anything.

## Taxonomy: a complex-level collection, and no finer

All 148 genomes sit nearest to a named member of the complex, so this is
confirmed as an ECC collection. The ten genomes below 95% ANI to every
reference are **unassigned at the threshold, not outside the complex**: their
nearest relatives are *E. asburiae* and *E. quasihormaechei*, both ECC
members, and the most economical explanation is that the reference panel
contains no sufficiently close representative.

Within the complex the question is not merely unanswered but unanswerable at
this precision. A median margin of 0.07 percentage points between the best and
second-best matching species means assignment turns on a difference far
smaller than the estimator's uncertainty, and 112 of 148 genomes lie within
one percentage point of a second species. This is a real biological property
of the ECC - its genomospecies are genuinely close - and not a defect of the
method.

The practical consequence is that no result here is stratified by species.
Anyone needing species-resolved conclusions about the ECC should expect to
need alignment-based ANI against a denser reference panel, and should treat
RefSeq species labels as unverified.

## What "presence" means, and why it had to be asked six times

The most consequential result of this study is methodological, and it is
biological in its implications.

**SrfB** is carried by no single sequence cluster that bears its annotation -
0% under the single-cluster call - yet 97.3% of genomes carry a member of a
family that bears it somewhere. A study reporting the first number would
conclude the gene is absent from the complex. A study reporting the second
would conclude it is nearly universal. Both numbers are correct under their
own definition, and only one of them corresponds to the biological question
"can this organism do this".

**Flagellin** is the mirror image. 717 flagellin-domain proteins are
distributed across all 148 genomes over 40 gene families at a median of six
copies per genome. Flagellin-associated sequence is present in **every**
genome. The single-cluster call's 68.9% is not a presence/absence pattern at
all - it is the distribution of alleles across sequence clusters at an 80%
identity threshold. Relaxing that threshold to 0.70 merges the families, which
confirms the mechanism from the clustering side.

This matters for how the flagellin associations must be described. They are
not associations between a determinant and its absence; they are covariation
between sequence-cluster classes. And because allele class tracks lineage, a
test on such a pattern **requires** phylogenetic correction before it means
anything.

The general lesson is that for hypervariable surface genes a single-cluster
presence call measures allele class, and for multidomain proteins sharing a
conserved module it measures the module. Neither is the determinant. Varying
the definition is the only way to tell which has happened.

## The haemagglutinin-flagellin association

This is the one association that survives everything asked of it: Bonferroni
correction over 136 pairs; Pagel's parametric model after correction; the
non-parametric contrast test two-sided; re-fitting on an independent
half-loci tree; replication under a second presence definition using a
different column; and removal of near-duplicate genomes.

What it is not is an explanation. Three readings are consistent with the
evidence and this study cannot separate them:

1. **Co-regulation.** Flagellar and adhesin programmes are coordinately
   regulated in many *Enterobacteriaceae*, and a shared regulatory input could
   produce correlated retention.
2. **Shared selective regime.** Surface-exposed determinants are both under
   immune and phage selection; genomes under that pressure may retain or lose
   both, without any mechanistic link.
3. **Allele-class covariation with a common cause.** Since what covaries is
   sequence-cluster class rather than presence, the association may reflect
   two gene families diversifying along the same lineage structure for reasons
   neither of them causes.

The genomic organisation rules out the simplest mechanistic explanation. The
two genes are 2.19 Mb apart in the median carrier and never within 20 kb in
any genome where the assembly resolves the question. Whatever links them is
not a shared locus, an operon, or a co-mobilised element.

## *srfABC*: conserved locus organisation

5 bp and 0 bp intergenic spacing between neighbouring genes in **all 144** genomes that carry all three as intact coding sequences, and 2,983 bp from *srfA* to *srfC* across the *srfB* position in all **146**, with no genome in which the assembly leaves the question open.

The two genomes without an *srfB* call are not missing the gene. Each carries a RefSeq-annotated pseudogene at that position - one frameshifted, one with an internal stop, both annotated *virulence factor SrfB* - which the pan-genome excluded because it was built with pseudogenes switched off. The locus is therefore intact in its organisation across all 146 carriers and degraded in its coding content in two of them, which is a different statement from absence and is the one the data support. This is conserved locus
organisation, and it explains the statistical association between *srfA* and
*srfC* completely - two genes in a fixed arrangement co-occur because they are
one unit.

It also explains why the correlated-evolution model fails for the pair: with
only two genomes lacking the genes there is no variation for a four-state
model to fit, and two of its four joint states are never observed. The honest
statement is that the genes are physically linked and the comparative test is
uninformative, which is what is reported.

Spacing of 0 bp is consistent with operonic organisation and with
co-transcription, but **co-transcription was not tested** and is not claimed.
Establishing it would need RNA-seq or RT-PCR across the junctions.

## Contact-dependent inhibition: an annotation signal, not a system

CDI-associated annotation is common in this collection, and almost none of it
supports a conclusion about CDI function.

The decisive observation is negative: **no CdiB/TpsB transporter domain was
detected in any of the 23,657 gene families.** A CDI system cannot work
without its transporter. So whatever the annotation describes, the prevalence
of complete functional CDI systems is **not estimable** from these data, and
no number in this repository is offered as that prevalence.

What the annotation does describe splits into quantities that differ by two
orders of magnitude: a named CdiA toxin in one genome (0.68%); CDI immunity
proteins in 50.7-70.3%; any CDI-related annotation in 50.7-89.2%; CDI effector
candidates anywhere from 0.68% to 79.1% depending on the definition. Reporting
any single one of these as "CDI prevalence" would be indefensible.

The mechanism behind the ambiguity is specific and checkable. CdiA toxins and
filamentous haemagglutinins share an N-terminal two-partner secretion module.
The domain evidence shows exactly that: families annotated as CDI immunity
proteins are small and carry no TPS domain, while the family annotated as a
CdiA toxin and the ambiguous mixed-annotation family are large TPS proteins. At
standard clustering thresholds these group together, and product annotation
cannot separate them.

What can be said positively is architectural: 102 genomes carry a CDI immunity
gene, and in 52 of them (35.1%) an immunity gene lies within 10 kb of a TPS- or
CDI-annotated gene, with a median spacing of 5 bp. That arrangement is
**necessary but not sufficient** for a functional system. Resolving the
question would require CdiA C-terminal domain typing and transporter-level
evidence.

## Type VI secretion

The TssG association with flagellin has mixed support: the contrast test is
significant (8 : 0) and Pagel's test is not after correction (Bonferroni
*P* = 0.12). It is reported as **suggestive**, not as a finding. TssG is near
universal (94.6-96.0%), so there is little variation for any test to work
with, and a near-invariant determinant cannot support a strong association
claim.

## Class C beta-lactamases

Every genome carries an intrinsic chromosomal class C cephalosporinase as a
single locus, annotated across 26 product strings spanning CMH-3 to CMH-24
alongside ACT-type alleles. This is the expected ECC background and the reason
the complex is intrinsically resistant to aminopenicillins, early-generation
cephalosporins and cephamycins.

Acquired plasmid-mediated class C determinants are uncommon here: 6 of 148
genomes (4.1%, 95% CI 1.9-8.6%), comprising DHA-1 in four genomes and CMY-4
and CMY-6 in one each. All six sit within ten coding sequences of
mobile-element annotation, and the DHA-1 copies lie on short contigs (median
7,597 bp) consistent with plasmid fragments. The mobile context is therefore
supported by annotation evidence rather than assumed - though short contigs
also mean the surrounding structure is not resolved.

Two cautions. These are **class C enzymes, not extended-spectrum
beta-lactamases**, which belong to Ambler class A; conflating them would
misstate the resistance phenotype. And the intrinsic/acquired distinction
holds at clustering identity >= 0.80 and collapses at <= 0.70, so it is partly
a property of the classification framework and not purely of the biology.

Nothing here is a susceptibility phenotype. Chromosomal AmpC confers
resistance only when derepressed, and this study did not examine the
regulatory mutations that determine expression.

## What none of this establishes

No phenotype was measured. There is no evidence here about expression,
motility, adhesion, interbacterial killing, or antimicrobial susceptibility,
and no association has been experimentally validated.

Phylogenetic correction is evidence against clonal confounding. It does not
establish functional interaction, co-regulation or shared acquisition, and no
result in this repository should be cited as though it did.
