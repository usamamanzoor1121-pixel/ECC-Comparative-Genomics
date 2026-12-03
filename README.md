# Comparative Pan-Genome Analysis and Targeted Marker Association of the *Enterobacter cloacae* Complex

Reproducible comparative pan-genome, phylogenetic and targeted marker association analysis of 148 *Enterobacter cloacae* complex genome assemblies.

[![License: MIT](https://img.shields.io/badge/code%20license-MIT-blue.svg)](LICENSE)
[![Data: NCBI](https://img.shields.io/badge/genome%20data-NCBI%20RefSeq-green.svg)](config/genome_accessions.tsv)
[![Python](https://img.shields.io/badge/python-3.12%2B-blue.svg)](requirements.txt)

---

## Project overview

The *Enterobacter cloacae* complex (ECC) is a group of closely related Gram-negative opportunistic pathogens responsible for bacteraemia, pneumonia, and urinary-tract and surgical-site infection, particularly in intensive-care, neonatal and immunocompromised patients. It is also an increasingly important hospital reservoir of cephalosporin and carbapenem resistance.

Two features make the ECC genomically awkward and scientifically interesting. The first is taxonomic: the complex contains multiple genomospecies that single markers do not separate reliably, and public assemblies are labelled at deposition rather than after genome-based verification, so a collection carrying one species name may span several genomospecies. The second is architectural: unlike *Salmonella* or *Yersinia*, the ECC has no compact repertoire of pathogenicity islands. Determinants associated with host interaction and interbacterial competition — adhesins and two-partner secretion (TPS) proteins, type VI secretion systems, contact-dependent growth inhibition (CDI) systems, flagellar and fimbrial loci — are instead dispersed across a large accessory genome.

Pan-genome analysis is the natural framework for describing that gene space, because it supplies a defined gene-family structure across a population rather than isolated similarity hits. But between the pan-genome and any biological conclusion sits a step that is rarely examined. A named determinant has to be **mapped** onto gene families, and that mapping requires two decisions: which sequence clusters constitute the determinant, and how annotation text selects them. Both decisions bite hardest where the biology is most interesting. Hypervariable surface genes fragment across clusters at a fixed identity threshold; multidomain proteins that share a conserved module coalesce into one cluster.

This project characterises the ECC pan-genome, establishes the genome-based taxonomy and core-genome phylogeny of the collection, and then examines a 17-target marker panel under **six alternative analytical definitions of target presence** — five annotation-based and one protein-domain search that uses no annotation text at all. Prevalence estimation, association testing, phylogenetic comparative analysis and genomic-neighbourhood analysis are repeated under each definition, so that the sensitivity of every conclusion to annotation, gene-family assignment and domain-based classification is measurable rather than assumed. The six are not statistically independent: they share annotations, gene families and genomes by construction, and agreement across them is evidence of robustness to the mapping decision, not independent replication.

---

## Research objectives

1. **Characterise ECC pan-genome architecture** — family counts, core/shell/cloud partitioning, openness, and the dependence of all three on clustering thresholds.
2. **Investigate genomic and taxonomic diversity** — genome-based species assignment by average nucleotide identity (ANI), both against reference genomes and within the collection.
3. **Examine core-genome evolutionary relationships** — a concatenated single-copy core phylogeny with an independent replicate for topological robustness.
4. **Characterise selected virulence-associated and functional genomic markers** — a 17-target panel spanning competition, motility, adhesion, iron acquisition and β-lactam resistance.
5. **Assess marker associations using complementary statistical frameworks** — six definitions of gene presence, with exact tests, explicit testing families and structural-dependence flags.
6. **Evaluate the influence of phylogenetic relationships** — correlated-evolution modelling and a non-parametric contrast test on the core-genome tree.
7. **Investigate genomic neighbourhoods** — whether statistically associated determinants are physically close, with assembly-resolvability accounted for explicitly.
8. **Characterise intrinsic and acquired AmpC determinants** — allele diversity, prevalence and mobile-element context.

---

## Dataset

**148 genome assemblies** carrying the NCBI species label *Enterobacter cloacae*, selected from 219 candidates: 215 passed quality control recomputed from the sequence files, and 148 of those were current (non-suppressed) archive records.

| Property | Value |
|---|---|
| Genomes analysed | 148 |
| Coding sequences | 692,602 |
| Median genome size | 5.02 Mb (range 4.48–5.57) |
| Median contigs | 52 (range 1–436) |
| Closed assemblies | 10 |
| Assemblies > 100 contigs | 39 |
| Median CDS per genome | 4,654 (range 4,044–5,360) |
| Distinct annotation releases | 148 |

Every accession, with assembly statistics and a ready-made `datasets` retrieval command, is in **[`config/genome_accessions.tsv`](config/genome_accessions.tsv)** and **[`data/metadata/sample_manifest.tsv`](data/metadata/sample_manifest.tsv)**.

Genome sequences and annotations are **not redistributed here**. They are public at NCBI RefSeq and are retrieved by accession — see [`data/README.md`](data/README.md).

---

## Scientific workflow

```mermaid
flowchart TD
    A[Genome acquisition<br/>NCBI RefSeq, 219 candidates] --> B[Genome quality assessment<br/>recomputed from sequence; 148 retained]
    B --> C[Taxonomic assessment<br/>FracMinHash ANI vs 18 references]
    B --> D[Pan-genome construction<br/>PPanGGOLiN, MMseqs2 clustering]
    D --> E[Core-genome phylogeny<br/>1,595 single-copy loci]
    D --> F[Functional marker annotation<br/>17 targets, 6 presence definitions]
    F --> G[Targeted association analysis<br/>Fisher exact, explicit testing families]
    E --> H[Phylogenetic comparative analysis<br/>Pagel's model + contrast test]
    G --> H
    F --> I[Genomic neighbourhood analysis<br/>intergenic distance, resolvability]
    F --> J[AmpC analysis<br/>intrinsic vs acquired, mobile context]
    C --> K[Integrated interpretation]
    H --> K
    I --> K
    J --> K
```

Each stage is documented in [`workflow/README.md`](workflow/README.md) with its inputs, software, parameters, outputs and quality-control checks.

---

## Main findings

All values below are reproduced from the result files in [`results/`](results/) and are cross-referenced in [`docs/results.md`](docs/results.md).

### Pan-genome architecture

| Quantity | Value |
|---|---|
| Gene families | 23,657 |
| Persistent | 3,958 (16.7 %) |
| Shell | 1,738 (7.3 %) |
| Cloud | 17,961 (75.9 %) |
| Families in a single genome | 8,821 |
| Families in ≤ 2 genomes | 12,294 |
| Families in every genome | 1,994 |
| Heaps' exponent γ | 0.386 (bootstrap 95 % CI 0.384–0.388) |
| New-gene decay exponent α | 0.540 (95 % CI 0.533–0.547) |

Gene-family accumulation does not saturate at 148 genomes; the 148th genome still contributes a mean of 60 new families. Two caveats travel with these figures: the confidence interval reflects uncertainty from the order in which genomes are added, not uncertainty about which genomes were sampled; and γ is method-dependent, taking a value of 0.370 when the same data are fitted on the logarithmic scale.

Pan-genome size itself depends on the clustering thresholds. Across ten threshold combinations the family count ranges from **18,068 to 38,213** and the cloud share from 70.1 % to 87.9 %. No absolute pan-genome size is interpretable without its thresholds; the pan-genome is cloud-dominated at every setting tested.

### Genome-based taxonomy

138 of 148 genomes fall within 95 % ANI of at least one *Enterobacter* reference. The remaining 10 sit at 92.9–94.7 % to their closest reference, which is *E. asburiae* for eight and *E. quasihormaechei* for two — both named members of the complex — so they are **unassigned at the species threshold rather than demonstrably outside the ECC**.

Species-level assignment within the complex is not resolvable at this precision: the median margin between the best- and second-best-matching reference is **0.07 percentage points**, and 112 of 148 genomes lie within one percentage point of a second species. Clustering the genomes against one another gives a consistent picture — eight groups at the 95 % boundary, of sizes 130, 6, 5, 2, 2, 1, 1, 1 — with the 130-genome group corresponding exactly to the genomes assigned to *E. cloacae* and its subspecies.

### Marker distribution depends on how presence is defined

Four of six variable targets change prevalence by more than 25 percentage points between definitions:

| Target | Single cluster (A) | Function level (D) | Protein domain (E) |
|---|---:|---:|---:|
| Structural flagellin | 68.9 % | 100 % | 100 % |
| SrfB | 0 % | 97.3 % | 97.3 % |
| Haemagglutinin/TPS | 61.5 % | 85.1 % | 81.1 % |
| T6SS TssG | 94.6 % | 95.9 % | 96.0 % |

**Flagellin-associated sequences are detected across all 148 genomes**, with 717 flagellin-domain proteins distributed across 40 gene families at a median of six copies per genome. Marker association analyses involving flagellin therefore evaluate variation in sequence-cluster or allele classes rather than binary gene presence or absence. Relaxing the clustering identity threshold to 0.70 merges the flagellin families, confirming the mechanism from the clustering side independently of the annotation side.

### Marker associations

| Association | Fisher (scheme A) | Phylogenetic support | Status |
|---|---|---|---|
| Haemagglutinin/TPS × flagellin | OR 8.11 (95 % CI 3.52–19.73), *P* = 4.5 × 10⁻⁸ | Pagel LR 17.24 (Bonferroni *P* = 0.017); 33 : 13 contrasts (two-sided *P* = 0.0045) | supported under the definitions in which flagellin is variable; describes covariation between sequence-cluster classes |
| T6SS TssG × flagellin | OR unbounded (≥ 4.3), *P* = 5.5 × 10⁻⁵ | contrast test 8 : 0 (*P* = 0.0078); model test not significant after correction (Bonferroni *P* = 0.12) | mixed support; suggestive |
| SrfA × SrfC | OR unbounded (≥ 20.6), *P* = 9.2 × 10⁻⁵ | likelihood ratio not interpretable (half the model's state space unobserved) | explained by physical linkage |

The haemagglutinin–flagellin association survives Bonferroni correction, two phylogenetic tests, replication under a second presence definition using a different column, re-fitting on an independent half-loci tree, and removal of near-duplicate genomes (OR 9.21 at 139 genomes, 8.12 at 131). Both flagellin associations become **inestimable** under the four definitions in which flagellin is universal.

### Contact-dependent inhibition

CDI-associated annotation is common, but it resolves into several distinct and non-equivalent quantities:

| Quantity | Prevalence |
|---|---|
| Protein annotated as a CdiA toxin | 0.68 % (1 genome) |
| CDI immunity proteins | 50.7–70.3 % |
| Any CDI-related annotation | 50.7–89.2 % |
| CDI effector candidates | 0.68–79.1 % |
| CdiB/TpsB transporter domain | **0 families matched** |
| Immunity gene within 10 kb of a TPS/CDI gene | 35.1 % (52 genomes) |
| **Complete functional CDI system** | **not estimable** |

CdiA toxins and filamentous haemagglutinins share an N-terminal two-partner secretion module, so at standard clustering thresholds they group together and cannot be separated by product annotation. No figure here is the prevalence of functional CDI systems; establishing that would require CdiA C-terminal domain typing.

### Genomic organisation

The determinants that co-occur statistically are **not** physically associated, while the *srfABC* genes are adjacent in every genome that carries them:

| Gene pair | Carrying both | Resolvable | Unresolved | Median separation | Within 20 kb |
|---|---:|---:|---:|---:|---:|
| Haemagglutinin/TPS × flagellin | 78 | 68 | 10 (12.8 %) | 2.19 Mb | 0 of 68 |
| Flagellin × TssG | 102 | 97 | 5 (4.9 %) | 0.19 Mb | 0 of 97 |
| Haemagglutinin/TPS × TssG | 89 | 81 | 8 (9.0 %) | 1.99 Mb | 0 of 81 |
| *srfA* × *srfB* | 144 | 144 | 0 | **5 bp** | 144 of 144 |
| *srfB* × *srfC* | 144 | 144 | 0 | **0 bp** | 144 of 144 |
| *srfA* × *srfC* | 146 | 146 | 0 | **2,983 bp** | 146 of 146 |

**What the three rows mean, and what they do not.** 146 genomes carry both
*srfA* and *srfC*; 144 of those also carry an intact *srfB* coding sequence.
The two exceptions — `GCF_004801595.1` and `GCF_018595775.1` — are not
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
between the closest pair of instances on the same contig — `max(start₂ −
stop₁, start₁ − stop₂, 0)` — so it is clamped at zero where two genes abut or
overlap. The *srfA*–*srfC* gap therefore spans *srfB* and the two short
intergenic gaps either side of it, which is why it is 2,983 bp rather than a
few base pairs; the median number of intervening coding sequences for that
pair is one. All three medians were re-derived independently from the
coordinates in `S13_neighbourhood_gene_loci.csv`.

A pair is *unresolved* when the two genes lie on different contigs whose ends are close enough that a separation below 20 kb remains possible. Unresolved pairs are never counted as evidence of physical separation. The *srfABC* arrangement is described as conserved locus organisation; co-transcription has not been tested.

### Class C β-lactamases

An intrinsic chromosomal class C cephalosporinase is present in **every** genome as a single locus, annotated across 26 product strings spanning CMH-3 to CMH-24 alongside ACT-type alleles. Acquired plasmid-mediated class C determinants occur in **6 of 148 genomes (4.1 %, 95 % CI 1.9–8.6 %)**: DHA-1 in four, CMY-4 and CMY-6 in one each. All six carry mobile-element annotation within ten flanking coding sequences, and the DHA-1 copies sit on contigs with a median length of 7,597 bp. These are class C enzymes, not extended-spectrum β-lactamases, which belong to Ambler class A. The intrinsic/acquired distinction holds at clustering identity ≥ 0.80 and collapses at ≤ 0.70, so it depends partly on the classification framework.

---

## Repository structure

```
ECC-Comparative-Genomics/
├── config/          project configuration, genome accessions, parameters, software versions
├── data/
│   ├── metadata/    genome metadata and retrieval manifest
│   ├── reference/   ANI reference genome accessions (retrieved, not redistributed)
│   └── processed/   presence/absence matrices and small derived tables
├── workflow/        per-stage documentation: purpose, inputs, software, parameters, outputs, QC
├── scripts/
│   ├── data_processing/   environment capture, QC, gene table construction
│   ├── genomics/          pan-genome, ANI, domains, alignment, trees, neighbourhoods
│   ├── statistics/        association testing, accessory structure, comparative methods
│   ├── visualisation/     figure generation
│   └── validation/        independent checks of reported results
├── results/         machine-readable outputs, one directory per analysis stage
├── figures/         publication figures (PNG 300 dpi, SVG, PDF) with a manifest
├── tables/          main and supporting result tables
├── docs/            background, objectives, methods, results, interpretation, limitations
├── tests/           integrity and consistency tests
└── checksums.sha256.tsv
```

---

## Reproducibility

Three different things can be meant by "reproducing this analysis", and they are not equivalent. This repository is explicit about which is achievable:

| Level | Achievable here? |
|---|---|
| **Reproducing the reported results from the stored outputs** — recomputing every number and table from the files in `results/` and `tables/` | **Yes.** The 209 tests in `tests/` do exactly this, with no external data. Eight of the ten figures also regenerate byte for byte; see the note below. |
| **Re-running the analysis with the documented workflow** — rebuilding the pan-genome and downstream analyses from the genome accessions | **Yes, with caveats.** All parameters are recorded and all scripts are included. Requires retrieving ~2 GB of genomes from NCBI, a Linux or WSL environment for PPanGGOLiN, and substantial compute. |
| **Exact reproduction of the original computational environment** | **No.** The MMseqs2 build used for the primary clustering is not recorded in the stored output and cannot be recovered. See the note below. |

### What runs from this repository alone, and what does not

Measured by running each script with the working data directory pointed at an
empty folder, so that only committed files were reachable:

| Script | Outcome |
|---|---|
| `tests/` — all 209 checks | pass |
| `scripts/visualisation/16_make_figures.py` | runs; writes all ten figures |
| `scripts/statistics/12_phylogenetic_comparative.py` | runs; reproduced the priority pairs' likelihood ratios, chi-square p-values and contrast counts exactly |
| `scripts/validation/V1`, `V2`, `V4` | run |
| `scripts/validation/V3_cross_analysis_reconciliation.py` | **exits** — its denominator reconciliation completes, but its other three parts need the gene table, the threshold sweep and the within-dataset ANI matrix |
| `scripts/statistics/09_marker_association_tests.py` | **exits** — it reads `output/table_fisher_pairwise.csv` (the baseline pairwise Fisher table) and the whole-pan-genome Jaccard matrix from the working data directory, neither of which is redistributed here |

**Two of the ten figures do not reproduce byte for byte from committed files
alone**, and both differ only in their third panel:

- `pan_genome_composition` panel C draws the partition-sensitivity runs from
  the working data directory. Without them the panel renders empty and the
  script does **not** fail, so this is a silent degradation. The committed
  figure is the complete one.
- `accessory_genome_structure` panel 3 selects Jaccard rows by label; the
  committed image predates a label harmonisation, so a regenerated figure
  includes one row the committed image omits.

Neither difference is non-determinism: two independent renders were
byte-identical for all ten figures. Full detail in
[`workflow/README.md`](workflow/README.md) and
[`figures/README.md`](figures/README.md).

### The MMseqs2 version limitation

The MMseqs2 build used for the primary pan-genome clustering is not recorded in the stored PPanGGOLiN output. Re-running the same thresholds under a recorded build recovers the family count to within five families (0.02 %) and leaves **99.50 % of families with identical membership** and 99.23 % of genes in an identically constituted family. Of the 1,059 families used by any target definition, 10 change membership, and those 10 belong to three targets that carry no reported prevalence or association.

This **bounds** the consequence; it does not establish identical clustering. No claim of exact reproduction of the primary clustering step is made anywhere in this repository.

### Determinism

Random seeds are fixed at 42 wherever a result depends on one: rarefaction genome orders, bootstrap resampling, K-means initialisation, permutation nulls, parametric bootstrap, and multi-start optimisation in the correlated-evolution model. Parameters are in [`config/analysis_parameters.yaml`](config/analysis_parameters.yaml); software versions, including the MMseqs2 build hash used for the threshold sweep, are in [`config/software_versions.tsv`](config/software_versions.tsv).

Full detail: [`docs/reproducibility.md`](docs/reproducibility.md).

---

## Installation

```bash
git clone https://github.com/usamamanzoor1121-pixel/ECC-Comparative-Genomics.git
cd ECC-Comparative-Genomics

# conda (recommended: includes the non-Python tools)
conda env create -f environment.yml
conda activate ecc-genomics

# or pip, for the Python analysis and figure layers only
python -m pip install -r requirements.txt
```

Python 3.12 or later is required. PPanGGOLiN and sourmash are Linux tools; on Windows they run under WSL. The Python analysis, statistics and figure layers run natively on Windows, macOS and Linux.

---

## Running the analysis

Stages are numbered in the order they are performed. Each script resolves paths relative to its own location and reads the project configuration; none contains an absolute path.

```bash
# 0. record the environment actually used
python scripts/data_processing/00_record_environment.py

# 1. genome quality control and dataset definition
python scripts/data_processing/01_genome_quality_control.py

# 2. pan-genome summary and partition sensitivity
python scripts/genomics/02_pangenome_summary.py
bash   scripts/genomics/02b_partition_sensitivity.sh        # Linux/WSL

# 3. pan-genome openness
python scripts/genomics/03_pangenome_openness.py

# 4. per-gene table
python scripts/data_processing/04_build_gene_table.py

# 5-7. marker panel and protein-domain evidence
python scripts/genomics/05_marker_panel_mapping.py
python scripts/genomics/06_protein_domain_scan_families.py
python scripts/genomics/07_protein_domain_scan_proteomes.py

# 8. core-genome alignment and tree
python scripts/genomics/08_core_genome_alignment.py
python scripts/genomics/08b_core_genome_tree.py

# 9-12. statistics
python scripts/statistics/09_marker_association_tests.py
python scripts/genomics/10_genomic_neighbourhood.py
python scripts/statistics/11_accessory_structure.py
python scripts/statistics/12_phylogenetic_comparative.py

# 20-22. clustering-threshold sweep and ANI
bash   scripts/genomics/20_clustering_threshold_sweep.sh    # Linux/WSL
python scripts/genomics/21_ani_taxonomy.py
python scripts/genomics/22_threshold_sweep_analysis.py

# figures
python scripts/visualisation/16_make_figures.py
```

**Execution status is stated honestly in [`workflow/README.md`](workflow/README.md).** Stages requiring the full genome set, PPanGGOLiN, or network access to NCBI and InterPro cannot be executed from this repository alone, because the large inputs are retrieved rather than redistributed. The tests in `tests/` run against the committed outputs and pass without any external data.

---

## Data availability

- **Genome assemblies and annotations**: public at NCBI RefSeq. All 148 accessions, with assembly statistics and retrieval commands, are in [`config/genome_accessions.tsv`](config/genome_accessions.tsv). Not redistributed here.
- **ANI reference genomes**: 16 *Enterobacter* reference and type-strain genomes plus *Klebsiella pneumoniae* and *Escherichia coli* as outgroups, accessions in [`tables/supplementary/S28_ani_reference_genomes.csv`](tables/supplementary/S28_ani_reference_genomes.csv), retrieved through the NCBI Datasets API.
- **Pfam profile HMMs**: retrieved from InterPro; accessions listed in [`config/analysis_parameters.yaml`](config/analysis_parameters.yaml). Not redistributed.
- **Derived results, tables and figures**: in this repository.
- **Large intermediates** (the pan-genome HDF5, the core-genome supermatrix, the per-gene table, the threshold-sweep matrices): not included; see [`data/README.md`](data/README.md) for what they are, why they are excluded, and how to regenerate them.

No analysis output has been deposited in an external archive. Nothing in this repository claims otherwise.

## Code availability

This repository. A permanent archived snapshot has **not** yet been created; if one is minted, its DOI should be added here and to `CITATION.cff`.

---

## Citation

A manuscript describing this work is in preparation. Until it appears, please cite the repository:

```
Manzoor U, Khalid A, Medvedeva YA. Comparative Pan-Genome Analysis and
Targeted Marker Association of the Enterobacter cloacae Complex. GitHub
repository, 2026.
https://github.com/usamamanzoor1121-pixel/ECC-Comparative-Genomics
```

### Authors

| Author | Affiliation |
|---|---|
| Usama Manzoor | Jinnah Sindh Medical University |
| Ayesha Khalid | Lahore College for Women University |
| Yulia A. Medvedeva | Muhammad Bin Zaid University of Artificial Intelligence |

Machine-readable metadata is in [`CITATION.cff`](CITATION.cff). No ORCID identifiers or email addresses are recorded, because none were supplied. No DOI is recorded: no archived snapshot has been minted, and no journal or publication date is asserted.

---

## Limitations

These are characteristics of the study as performed, and are discussed in full in [`docs/limitations.md`](docs/limitations.md).

- **Genome sampling.** 148 assemblies drawn from one public archive and selected by species label. The pan-genome is open and this sample has not exhausted the gene pool, so absolute counts are properties of this collection.
- **Assembly fragmentation.** 39 assemblies exceed 100 contigs. Between 4.9 % and 12.8 % of genomes per gene pair cannot resolve whether two determinants lie within 20 kb; these are reported as unresolved and never counted as evidence of separation.
- **Annotation dependence.** Each assembly carries its own annotation release. Gene-annotation-level calls are most exposed to this; family closure reduces the dependence but does not remove it, because the families a target reaches are still selected by matching annotation text. Only the protein-domain call is independent of product annotation, and it is limited instead by profile availability and sensitivity — the SrfA and CdiA-CT profiles matched nothing, and no profile exists for SrfC.
- **Clustering thresholds.** The threshold sweep varied one dimension at a time; interactions between identity and coverage, the clustering mode, the defragmentation step and the partitioning parameters are untested, and the association tests were not re-run within each sweep run.
- **ANI reference coverage.** One reference genome per named species. Ten genomes fall below the species threshold to every reference; their nearest relatives are named ECC members, and the most economical explanation is that the panel contains no sufficiently close representative.
- **Phylogenetic inference.** The supermatrix assumes one topology for all loci and does not model recombination, which is pervasive in the *Enterobacterales*. Branch lengths are substitutions per variable site. Phylogenetic correction is evidence against clonal confounding, not evidence of functional interaction, co-regulation or shared acquisition.
- **No phenotypic data.** Nothing here establishes expression, motility, adhesion, interbacterial killing or antimicrobial susceptibility. No determinant association has been experimentally validated.
- **Software provenance.** The MMseqs2 build used for the primary clustering is unrecorded; see *Reproducibility* above.

---

## Licence

Code and documentation in this repository are released under the [MIT Licence](LICENSE).

This licence covers **only** the contents of this repository: the code, the documentation, and the derived result tables and figures. It does not extend to the third-party data the analysis reads, none of which is redistributed here — see [`NOTICE.md`](NOTICE.md) for each source and its terms.

---

## Contact

Please open an issue for questions about the analysis, the data, or reproducing any result.
