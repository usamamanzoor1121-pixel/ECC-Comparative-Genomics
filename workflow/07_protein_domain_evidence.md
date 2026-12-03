# Stage 7 - protein-domain evidence

## Purpose

Test the panel against protein architecture rather than annotation text, and
produce the one presence definition that uses no annotation text at all.

## Why this stage exists

A product keyword does not establish orthology. Two proteins can carry the same
product string and share no domain; two proteins can share a domain and carry
unrelated product strings. If every definition of presence rests on annotation
text, there is no way to tell a biological result from an annotation artefact.
A profile-HMM search against curated Pfam models is independent of the product
text and of the MMseqs2 clustering threshold, so it provides the yardstick the
other five definitions are read against.

## Inputs

| Input | Source |
|---|---|
| `pangenome.h5` | stage 2 |
| `gene_table.csv.gz` | stage 5 |
| RefSeq proteomes of the 148 genomes | stage 1 |
| Pfam profile HMMs | InterPro API, fetched once and cached |

## Software

| Tool | Version | Role |
|---|---|---|
| pyhmmer (HMMER3) | **version not recorded** | profile-HMM search |
| Python | 3.14.7 | orchestration |

## Parameters

| Parameter | Value |
|---|---|
| full-sequence E-value | 1e-5 |
| best-domain E-value | 1e-5 |
| Pfam profile list | fixed and pre-specified; accessions in `../config/analysis_parameters.yaml` |

A profile that cannot be retrieved is reported as `NOT_AVAILABLE` and excluded
from the conclusions. Nothing is substituted for it.

## Three scopes of search

1. The **representative protein of all 23,657 gene families**, which gives the
   domain content of the pan-genome as a whole.
2. **Every member protein** of the families the panel uses, which makes
   within-family architectural heterogeneity visible - a family whose members
   do not share a domain is not an orthologue group.
3. **Every protein of all 148 genomes**, which gives presence definition E.

Separately, CdiA candidates are scanned for the VENN / (Q/E)LYN-type motif
that marks the CdiA-CT toxin boundary (Aoki et al. 2010; Ruhe et al. 2013;
Willett et al. 2015). That is reported as supporting evidence, never as a sole
diagnostic criterion.

## Commands

```bash
python scripts/genomics/06_protein_domain_scan_families.py
python scripts/genomics/07_protein_domain_scan_proteomes.py
```

Network access to the InterPro API is required on first run.

## Outputs

| Output | Contents |
|---|---|
| `data/processed/presence_matrix_scheme_E.csv` | the annotation-independent presence matrix, 10 targets |
| `tables/supplementary/S6_domain_validation_families.csv` | domain hits per panel family |
| `tables/supplementary/S7_focus_family_domain_profiles.csv` | per-member architecture of the decisive families |
| `tables/supplementary/S8_proteome_scan_coverage.csv` | scan coverage per genome |
| `tables/supplementary/S9_domain_copy_number_by_genome.csv` | domain copy number per genome |
| `tables/supplementary/CDI_family_validation.csv` | every member of every CDI- or haemagglutinin-related family with length, annotation and domain evidence |
| `results/marker_distribution/domain_validation.json`, `domain_presence.json` | the full records |

## Quality control and the limits of this evidence

Scheme E covers **10 of the 17 targets**, and the gaps are reported rather than
filled:

| Limit | Target |
|---|---|
| no Pfam profile exists | SrfC |
| profile retrieved, matched nothing | SrfA |
| profile retrieved, matched nothing | PF18451, the CdiA C-terminal domain |

So scheme E is annotation-independent but not more sensitive. It replaces
dependence on annotation text with dependence on profile availability and
profile sensitivity, which is a different limitation, not a smaller one.

## What the domain evidence establishes

**Flagellin.** 717 flagellin-domain proteins are detected across all 148
genomes, distributed over 40 gene families at a median of six copies per
genome. Flagellin-associated sequence is therefore present in every genome,
and the single-cluster call's 68.9% reflects the distribution of alleles across
sequence clusters, not the presence or absence of the gene. Relaxing the
clustering identity to 0.70 merges those families, confirming the mechanism
from the clustering side.

**Two-partner secretion and CDI.** The families annotated as CDI immunity
proteins are small and carry no TPS domain. The single family annotated as a
CdiA toxin, and the ambiguous family carrying mixed CDI and haemagglutinin
annotation, are large TPS-domain proteins. CdiA toxins and filamentous
haemagglutinins share an N-terminal two-partner secretion module, so at
standard clustering thresholds they group together and product annotation
cannot separate them.

**No CdiB/TpsB transporter domain was detected in any family.** A CDI system
needs its transporter, so the prevalence of complete functional CDI systems is
**not estimable** from these data, and no number in this repository is offered
as that prevalence.

## Interpretation

This stage converts two results from assertions into measurements. Flagellin is
not variably present - it is universally present and variably clustered, which
is a different biological statement and changes how the flagellin associations
in stage 9 must be described. And the CDI signal resolves into several distinct
quantities with prevalences from 0.68% to 89.2%, none of which is the
prevalence of a working CDI system.
