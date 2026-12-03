# Changelog

Changes to the contents of this repository. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the version
numbers follow [semantic versioning](https://semver.org/spec/v2.0.0.html),
read as: MAJOR for a change that alters a reported result, MINOR for new
analyses or data, PATCH for documentation and packaging.

## [1.0.0] - 2026-12-03

First public release, and the first tagged version. The repository contents
were pushed earlier the same day but never tagged, so this entry covers
everything the release contains, including the pre-release audit corrections.

### Authorship

- Author list confirmed: Usama Manzoor (Jinnah Sindh Medical University),
  Ayesha Khalid (Lahore College for Women University), Yulia A. Medvedeva
  (Muhammad Bin Zaid University of Artificial Intelligence), recorded in
  `CITATION.cff` and `README.md` in that order. No ORCID identifier, email
  address or DOI is recorded, because none was supplied or minted.

### Contents

- **Analysis code** - 22 scripts covering the ten workflow stages: dataset
  definition and quality control, pan-genome summary and partition
  sensitivity, openness and Heaps' law, the gene-level table, panel mapping
  under six presence definitions, protein-domain scans at family and proteome
  level, the core-gene supermatrix and tree, association statistics,
  accessory-genome structure, phylogenetic comparative tests, genomic
  neighbourhoods, ANI taxonomy, the clustering-threshold sweep, and figure
  generation. Four further scripts re-derive specific reported results as
  independent checks.
- **Results** - 22 machine-readable result files grouped by analysis stage,
  the core-genome tree and its half-loci replicate in Newick format.
- **Tables** - 6 main and 32 supporting result tables as CSV.
- **Figures** - 10 figures as 300 dpi PNG with vector SVG and PDF, with a
  manifest giving each caption and its source files.
- **Processed data** - the six presence/absence matrices that are the direct
  input to the association analysis, the rarefaction curve, the gene-family
  frequency distribution and the core loci used.
- **Metadata** - all 148 genome accessions with assembly statistics,
  organism labels, taxon ids, annotation provenance and ready-made retrieval
  commands.
- **Configuration** - every analysis parameter and random seed, and the
  recorded software versions.
- **Documentation** - scientific background, objectives, data description,
  methods, results, statistical analysis, biological interpretation,
  limitations, reproducibility and a glossary, plus per-stage workflow
  documentation.
- **Tests** - checks that the committed inputs are present and well formed,
  that the stored results are internally consistent, and that the headline
  numbers in the documentation match the result files.
- **Checksums** - SHA-256 for every tracked file.

### Known limitations at this release

- The MMseqs2 build used for the primary pan-genome clustering is not
  recorded in the stored output and cannot be recovered. Its consequence is
  bounded but not eliminated; see `docs/reproducibility.md`.
- Funding is not stated, and no ORCID identifier or email address is
  recorded for any author, because none was supplied.
- No archived snapshot exists, so no DOI is available.
- Genome assemblies, annotations, the pan-genome HDF5 and the large
  intermediates are retrieved or regenerated rather than redistributed; see
  `data/README.md`.


### Corrected during pre-release audit

No analysis was re-run and no numeric result changed. The corrections below
are to descriptions that overstated or misattributed what the stored results
show, and to two code defects.

- **srfABC locus description.** The genes were described as "invariantly
  contiguous", which conflated two different counts. 146 genomes carry
  *srfA* and *srfC*; 144 of those carry an intact *srfB* coding sequence. The
  two exceptions carry a RefSeq-annotated pseudogene at the *srfB* position -
  `E7729_RS10190` (frameshifted) and `KKQ43_RS07360` (internal stop), both
  annotated *virulence factor SrfB* - which the pan-genome excluded because
  it was built with `use_pseudo: false`. The locus is structurally present in
  all 146 and complete as three intact coding sequences in 144. How the
  intergenic distances were measured is now stated, and the three medians
  were re-derived independently from the coordinate table. The glossary entry
  for the locus now distinguishes structural presence in 146 genomes from
  three intact coding sequences in 144, and names the pseudogenised state of
  the remaining two.
- **"Six independent definitions of gene presence"** became *six alternative
  analytical definitions of target presence*, with an explicit statement that
  the frameworks are not statistically independent: they share annotations,
  gene families and genomes by construction, so agreement across them
  measures sensitivity to the mapping decision rather than providing
  independent replication.
- **`CITATION.cff` failed schema validation.** Its `references` entry lacked
  the `authors` key that CFF 1.2.0 requires. The file now validates, is
  marked PROVISIONAL, and lists exactly which author fields are needed before
  release. `authors` cannot be omitted - the schema requires it with at least
  one entry - so a single entity author stands in, asserting no individual's
  name.
- **Reference-panel type-strain count.** "14 of them type strains" was
  attached to the 16 *Enterobacter* references; 14 is the count across all 18
  panel genomes, of which 12 of the 16 *Enterobacter* entries and both
  outgroups are type strains.
- **Parametric-bootstrap resolution floor disclosed.** With 100 replicates
  and 10 fitted hypotheses the Bonferroni-corrected bootstrap p-value cannot
  fall below 0.099, and all three priority pairs sit at exactly that value.
  The corrected bootstrap could not have reached 0.05 for any pair whatever
  the signal, so the significance statements rest on the chi-square
  Bonferroni values.
- **Reproducibility claims corrected to what was demonstrated.** Stage 9 does
  not run from committed files alone; it reads the baseline pairwise Fisher
  table and the whole-pan-genome Jaccard matrix from the working data
  directory. Validation check 3 needs working data for three of its four
  parts. Of the ten figures, eight reproduce the committed images byte for
  byte; the other two differ only in their third panel.
- **`V3_cross_analysis_reconciliation.py`** read two presence matrices from
  the working data directory instead of `data/processed`, so its denominator
  reconciliation failed needlessly. It now runs from committed files.
- **`11_accessory_structure.py`** wrote a Jaccard row label that no longer
  matched the label the figure script selects on, so re-running that stage
  would have silently dropped a row from the accessory-structure figure. The
  two are back in step and a test now enforces it.

### Added by the audit

- `tests/test_audit_corrections.py` - 16 checks, one per audit finding, so
  that none of the corrections can silently regress.
