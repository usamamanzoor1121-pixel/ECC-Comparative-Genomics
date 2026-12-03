# Research overview

## The question

The *Enterobacter cloacae* complex (ECC) has no compact repertoire of
pathogenicity islands. Determinants associated with host interaction and
interbacterial competition - adhesins and two-partner secretion proteins, type
VI secretion systems, contact-dependent growth inhibition systems, flagellar
and fimbrial loci - are dispersed across a large accessory genome. Pan-genome
analysis is the natural framework for describing that gene space, because it
supplies a defined gene-family structure across a population rather than
isolated similarity hits.

But between the pan-genome and any biological conclusion sits a step that is
rarely examined. A named determinant has to be **mapped** onto gene families
before it can be counted, and that mapping requires two decisions: which
sequence clusters constitute the determinant, and how annotation text selects
them. Both decisions bite hardest exactly where the biology is most
interesting. Hypervariable surface genes fragment across clusters at a fixed
identity threshold, so one gene looks like several. Multidomain proteins that
share a conserved module coalesce into one cluster, so several genes look like
one.

This study asks what the ECC pan-genome contains, how its genomes are related,
and how a panel of named determinants is distributed - and it asks the last
question **six times, under six alternative analytical definitions of target presence**, so
that the dependence of every answer on the definition is measurable rather
than assumed.

## What was done

148 *Enterobacter cloacae* complex genome assemblies from NCBI RefSeq were
assembled into a partitioned pan-genome, assigned to species by average
nucleotide identity, and placed on a single-copy core-gene phylogeny. A
17-target marker panel was then mapped onto gene families under five
annotation-based definitions and one protein-domain definition that uses no
annotation text at all. Prevalence estimation, association testing,
phylogenetic comparative analysis and genomic-neighbourhood analysis were
repeated under each definition.

[`../workflow/`](../workflow/) documents all ten stages.

## What was found

**The pan-genome is open and cloud-dominated.** 23,657 gene families, of which
75.9% occur in a small minority of genomes. Accumulation does not saturate:
the 148th genome still contributes a mean of 60 new families. But the absolute
size is a property of the clustering thresholds, not of the organism - across
ten threshold settings the family count ranges from 18,068 to 38,213.

**Species-level taxonomy is not resolvable at this precision.** 138 of 148
genomes fall within 95% ANI of an *Enterobacter* reference, but the median
margin between the best and second-best matching species is 0.07 percentage
points. Clustering the genomes against one another gives a consistent picture
and no finer resolution.

**Marker prevalence depends strongly on how presence is defined.** Four of six
variable targets move by more than 25 percentage points between definitions.
The clearest case is SrfB, which no single sequence cluster carries - 0% under
the single-cluster call - yet 97.3% of genomes carry a member of a family that
does somewhere.

**Flagellin is universal, not variable.** 717 flagellin-domain proteins are
detected across all 148 genomes, over 40 gene families at a median of six
copies per genome. The single-cluster call's 68.9% is the distribution of
alleles across sequence clusters, not the presence or absence of the gene.

**One association survives everything asked of it.** Haemagglutinin/TPS with
flagellin: odds ratio 8.11 (95% CI 3.52-19.73), Bonferroni-corrected
*P* = 6.2e-6, supported by two phylogenetic tests with different assumptions,
stable to re-fitting on an independent tree, replicated under a second
presence definition using a different column, and unaffected by removing
near-duplicate genomes.

**The determinants that co-occur are not physically linked.** The
haemagglutinin and flagellin genes are 2.19 Mb apart in the median carrier and
never within 20 kb in any genome where the assembly can resolve the question.
The *srfABC* genes, by contrast, are adjacent wherever they occur: 5 bp
between *srfA* and *srfB* and 0 bp between *srfB* and *srfC* in all 144
genomes carrying all three as intact coding sequences, and 2,983 bp from
*srfA* to *srfC* across the *srfB* position in all 146. That arrangement
explains their statistical association completely. In the two genomes
without an *srfB* call the position is occupied by an annotated
pseudogene, so 144 is the count of complete three-gene arrangements, not
the count of genomes carrying the locus.

**The CDI signal resolves into several non-equivalent quantities.** A named
CdiA toxin in 0.68% of genomes; CDI immunity proteins in 50.7-70.3%; any
CDI-related annotation in 50.7-89.2%. **No CdiB/TpsB transporter domain was
detected in any gene family**, so the prevalence of complete functional CDI
systems is not estimable, and no number here is offered as that prevalence.

**Class C beta-lactamases.** An intrinsic chromosomal cephalosporinase in
every genome as a single locus; acquired plasmid-mediated determinants in 6 of
148 (4.1%, 95% CI 1.9-8.6%), all six with mobile-element annotation in their
flanking regions.

## What this study does not establish

No phenotype was measured. Nothing here establishes expression, motility,
adhesion, interbacterial killing or antimicrobial susceptibility, and no
determinant association has been experimentally validated.

Phylogenetic correction is evidence **against clonal confounding**. It is not
evidence of functional interaction, co-regulation or shared acquisition.

The collection is a convenience sample of one public archive, selected by
species label. The pan-genome is open and this sample has not exhausted the
gene pool, so absolute counts are properties of this collection rather than of
the complex.

[`limitations.md`](limitations.md) sets all of this out in full.

## Why the definition dependence is the point

It would have been possible to choose one presence definition, report one set
of prevalences and one set of associations, and say nothing about the choice.
The numbers would have looked cleaner and several would have been wrong -
flagellin would have appeared absent from a third of genomes, SrfB absent from
all of them, and the CDI system would have had a single prevalence that does
not correspond to anything biological.

Reporting six definitions costs precision and buys calibration. A result that
holds across definitions that disagree about what the gene *is* can be
attributed to the organisms. A result that moves with the definition is a
statement about annotation and clustering, and is reported as one.
