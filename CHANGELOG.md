# Changelog

Changes to the contents of this repository. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the version
numbers follow [semantic versioning](https://semver.org/spec/v2.0.0.html),
read as: MAJOR for a change that alters a reported result, MINOR for new
analyses or data, PATCH for documentation and packaging.

## [1.0.0] - 2026-12-03

First public release.

### Added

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
- Authorship, affiliations and funding are not yet confirmed, so
  `CITATION.cff` carries a placeholder author entry.
- No archived snapshot exists, so no DOI is available.
- Genome assemblies, annotations, the pan-genome HDF5 and the large
  intermediates are retrieved or regenerated rather than redistributed; see
  `data/README.md`.
