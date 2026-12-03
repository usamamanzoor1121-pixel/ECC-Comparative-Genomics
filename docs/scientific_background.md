# Scientific background

## The organism and the clinical problem

The *Enterobacter cloacae* complex is a group of closely related Gram-negative
members of the *Enterobacteriaceae*, widespread in soil, water, plant material
and the mammalian gut, and an established opportunistic human pathogen. It
causes bacteraemia, pneumonia, urinary-tract infection and surgical-site
infection, predominantly in intensive-care, neonatal, post-surgical and
immunocompromised patients, and it persists in hospital environments and on
medical devices.

Its clinical importance has grown for a reason that is genomic rather than
virulence-related: the complex is an increasingly significant hospital
reservoir of resistance to cephalosporins and carbapenems. All members carry a
chromosomal class C cephalosporinase (AmpC), whose expression is inducible and
frequently derepressed by mutation, giving resistance to aminopenicillins,
first- and second-generation cephalosporins and cephamycins. On top of that
intrinsic background sits an acquired layer - plasmid-mediated class C
enzymes, extended-spectrum beta-lactamases of Ambler class A, and
carbapenemases - carried on mobile elements that move within and between
species.

## Two features that make the complex genomically awkward

### Taxonomy that single markers do not resolve

The complex contains multiple genomospecies - among them *E. cloacae*,
*E. hormaechei*, *E. asburiae*, *E. kobei*, *E. ludwigii*, *E. roggenkampii*,
*E. bugandensis* and several more recently named taxa - which 16S rRNA
sequencing and routine biochemical identification do not separate reliably.
Clinical and surveillance isolates are therefore often reported at
complex level, and public genome assemblies are labelled at deposition rather
than after genome-based verification.

The practical consequence for any study that assembles a collection from a
public archive is that a set of genomes carrying one species name may span
several genomospecies. This is why genome-based assignment by average
nucleotide identity is a step in this workflow rather than an assumption, and
why 58 of the candidate assemblies here carry an NCBI "unverified source
organism" flag.

### Determinants dispersed across a large accessory genome

Unlike *Salmonella* or *Yersinia*, the ECC has no compact set of pathogenicity
islands that can be catalogued and typed. The determinants of interest are
distributed:

- **Adhesins and two-partner secretion (TPS) proteins.** Large surface and
  secreted proteins, often hypervariable, that mediate attachment to host
  tissue and to surfaces. Filamentous haemagglutinin-family proteins are
  exported through a dedicated TpsB transporter.
- **Type VI secretion systems (T6SS).** Contractile nanomachines that
  translocate effectors directly into neighbouring bacterial or eukaryotic
  cells; important in interbacterial competition and gut colonisation.
- **Contact-dependent growth inhibition (CDI) systems.** A two-partner
  secretion system in which CdiA, exported by the CdiB/TpsB transporter,
  delivers a C-terminal toxin domain into a neighbouring cell, which survives
  only if it carries the matching CdiI immunity protein. CDI mediates
  self/non-self discrimination within and between species.
- **Flagellar and fimbrial loci.** Motility and surface attachment.
  Flagellin genes are among the most variable in the genome, under diversifying
  selection from host immunity and phage.
- **Iron acquisition.** Siderophore synthesis and uptake, a classical
  requirement for growth in host tissue.

## The methodological problem this creates

Two of these classes are a trap for pan-genome analysis, and in opposite
directions.

**Hypervariable surface genes fragment.** Flagellin alleles can differ enough
that a fixed clustering identity threshold splits them into many gene families.
A single-cluster presence call then reports the gene as absent from any genome
whose allele falls in a different cluster, and the resulting
"presence/absence" pattern tracks lineage - because allele class tracks
lineage - rather than gene content.

**Multidomain proteins coalesce.** CdiA toxins and filamentous
haemagglutinins share an N-terminal two-partner secretion module. At standard
clustering thresholds they group into the same family, and product annotation
cannot separate them, because the annotation of one member is enough to label
the family. A CDI prevalence derived that way may be measuring haemagglutinins.

Both failure modes produce plausible numbers. Neither announces itself. The
only way to tell is to vary the definition of presence and see what moves -
which is what this study does.

## Why a protein-domain definition is needed

Five of the six presence definitions used here rest on annotation text, and
all five inherit its limitations: the 148 genomes carry 148 different RefSeq
annotation releases, and a keyword match on one family member is enough to
label the whole family. A profile-HMM search against curated Pfam models
depends on neither the product text nor the clustering threshold, so it
provides an independent reference - limited instead by profile availability
and sensitivity, which is a different constraint, not a smaller one.

## References

The works below are cited for the biological and methodological background.
Each was verified by DOI resolution.

1. Davin-Regli A, Lavigne JP, Pagès JM. *Enterobacter* spp.: update on
   taxonomy, clinical aspects and emerging antimicrobial resistance. *Clin
   Microbiol Rev*. 2019;32(4):e00002-19. doi:10.1128/CMR.00002-19
2. Mezzatesta ML, Gona F, Stefani S. *Enterobacter cloacae* complex: clinical
   impact and emerging antibiotic resistance. *Future Microbiol*.
   2012;7(7):887-902. doi:10.2217/fmb.12.61
3. Jacoby GA. AmpC beta-lactamases. *Clin Microbiol Rev*. 2009;22(1):161-182.
   doi:10.1128/CMR.00036-08
4. Aoki SK, Diner EJ, de Roodenbeke CT, et al. A widespread family of
   polymorphic contact-dependent toxin delivery systems in bacteria. *Nature*.
   2010;468(7322):439-442. doi:10.1038/nature09490
5. Ruhe ZC, Low DA, Hayes CS. Bacterial contact-dependent growth inhibition.
   *Trends Microbiol*. 2013;21(5):230-237. doi:10.1016/j.tim.2013.02.003
6. Willett JLE, Ruhe ZC, Goulding CW, Low DA, Hayes CS. Contact-dependent
   growth inhibition (CDI) and CdiB/CdiA two-partner secretion proteins. *J Mol
   Biol*. 2015;427(23):3754-3765. doi:10.1016/j.jmb.2015.09.010
7. Tettelin H, Riley D, Cattuto C, Medini D. Comparative genomics: the
   bacterial pan-genome. *Curr Opin Microbiol*. 2008;11(5):472-477.
   doi:10.1016/j.mib.2008.09.006
8. Gautreau G, Bazin A, Gachet M, et al. PPanGGOLiN: depicting microbial
   diversity via a partitioned pangenome graph. *PLoS Comput Biol*.
   2020;16(3):e1007732. doi:10.1371/journal.pcbi.1007732
9. Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence
   searching for the analysis of massive data sets. *Nat Biotechnol*.
   2017;35(11):1026-1028. doi:10.1038/nbt.3988
10. Pagel M. Detecting correlated evolution on phylogenies: a general method
    for the comparative analysis of discrete characters. *Proc R Soc Lond B*.
    1994;255(1342):37-45. doi:10.1098/rspb.1994.0006
11. Brynildsrud O, Bohlin J, Scheffer L, Eldholm V. Rapid scoring of genes in
    microbial pan-genome-wide association studies with Scoary. *Genome Biol*.
    2016;17(1):238. doi:10.1186/s13059-016-1108-8
12. Fritz SA, Purvis A. Selectivity in mammalian extinction risk and threat
    types: a new measure of phylogenetic signal strength in binary traits.
    *Conserv Biol*. 2010;24(4):1042-1051.
    doi:10.1111/j.1523-1739.2010.01455.x
