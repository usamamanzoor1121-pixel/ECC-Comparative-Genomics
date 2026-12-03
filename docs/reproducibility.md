# Reproducibility

Three different things can be meant by "reproducing this analysis", and they
are not equivalent. This page states which are achievable from this
repository and which are not.

## The three levels

| Level | Achievable? |
|---|---|
| **1. Recompute the reported results from the stored outputs** - every number and table from the files in `../results/` and `../tables/`, and eight of the ten figures byte for byte | **Yes** |
| **2. Re-run the documented workflow** - rebuild the pan-genome and the downstream analyses from the genome accessions | **Yes, with caveats** |
| **3. Reproduce the original computational environment exactly** | **No** |

### Level 1: from the stored outputs

Everything needed is committed. The tests do exactly this:

```bash
python -m pytest tests/ -v
```

They check that the committed inputs are present and well formed, that the
stored results are internally consistent, and that the headline numbers quoted
in `README.md` and `docs/` match the files they are quoted from. No genome
data, no network access and no external tools are required.

The figure script also runs from committed files alone:

```bash
python scripts/visualisation/16_make_figures.py
```

It is deterministic - two independent runs give byte-identical PNGs - and
eight of its ten figures reproduce the committed images byte for byte. The
two that do not are documented in [`../figures/README.md`](../figures/README.md);
both differ only in their third panel, one because that panel needs the
partition-sensitivity runs and one because of a row label that has since
been harmonised.

Of the downstream stages, **what was demonstrated** is this: the
phylogenetic comparative tests re-run from the committed trees and matrices
and reproduce the priority pairs' likelihood ratios, chi-square p-values and
contrast counts exactly; and three of the four validation checks run to
completion. Stage 9 does **not** run from committed files alone - it reads the
baseline pairwise Fisher table and the whole-pan-genome Jaccard matrix from
the working data directory - and validation check 3 needs the gene table, the
threshold sweep and the ANI matrix for three of its four parts. The per-script
outcomes are tabulated in [`../workflow/README.md`](../workflow/README.md).

### Level 2: re-running the workflow

All parameters are recorded and all scripts are included. What it requires:

| Requirement | Detail |
|---|---|
| Genome data | about 2 GB from NCBI RefSeq, retrieved by accession; see [`../data/README.md`](../data/README.md) |
| Operating system | Linux or WSL for PPanGGOLiN, MMseqs2 and sourmash; the Python layers run natively on Windows and macOS too |
| Compute | the pan-genome build is hours; the clustering-threshold sweep rebuilds it ten times; the core-genome alignment is 1,595 independent alignments |
| Network | NCBI (genomes and reference genomes) and InterPro (Pfam profiles), on first run only |

Expect the pan-genome to differ slightly from the one used here - see the next
section for how much and why.

### Level 3: the original environment

Not achievable, for one specific and documented reason.

## The MMseqs2 version limitation

**The MMseqs2 build used for the primary pan-genome clustering is not recorded
in the stored PPanGGOLiN output and cannot be recovered.** PPanGGOLiN records
its own version and all its parameters, but not the version of the bundled
clustering binary.

The consequence was measured rather than assumed. Re-running the same
thresholds (80% identity, 80% coverage, mode 1, defragmentation on,
translation table 11) under a recorded build
(`8cc5ce367b5638c4306c2d7cfc652dd099a4643f`) gives:

| Comparison | Result |
|---|---|
| Family count | within 5 families (0.02%) of the primary run |
| Families with identical membership | 99.50% |
| Genes in an identically constituted family | 99.23% |
| Families used by any target definition that changed | 10 of 1,059 |
| Targets affected by those 10 | 3, none of which carries a reported prevalence or association |

This **bounds** the consequence. It does not establish identical clustering,
and **no claim of exact reproduction of the primary clustering step is made
anywhere in this repository.** The comparison is in
`../results/ampc/copy_number_resolution.json` and the per-setting results in
`../tables/supplementary/S29_threshold_sweep_pangenome.csv`.

The pyhmmer version used for the domain searches was also not recorded, which
is why `requirements.txt` leaves it unpinned rather than guessing.

## Determinism

Random seeds are fixed at **42** wherever a result depends on one:

| Stage | What the seed controls |
|---|---|
| 2 | PPanGGOLiN partitioning |
| 3 | rarefaction genome orders and the bootstrap over permutation replicates |
| 9 | the CDI sensitivity simulation and the deduplication sampling |
| 11 | K-means initialisation and the genome bootstrap |
| 12 | Fitch permutation nulls, D-statistic simulations, the Pagel parametric bootstrap, and multi-start optimisation |

Re-running any stage on the same committed inputs reproduces the reported
values exactly. The one stage whose output is not bit-reproducible across
environments is the maximum-likelihood tree search, where thread scheduling can
affect the order of equally likely rearrangements; the half-loci comparison in
`../results/phylogeny/phylogeny_build.json` quantifies the topological
variation that matters.

## Recorded environment

| Component | Version |
|---|---|
| Python | 3.14.7 |
| numpy | 2.5.3 |
| pandas | 3.1.1 |
| scipy | 1.18.1 |
| scikit-learn | 1.9.1 |
| statsmodels | 0.15.0 |
| matplotlib | 3.11.2 |
| PyTables | 3.11.1 |
| DendroPy | 5.1.3 |
| pyfamsa | 0.7.0 |
| pyhmmer | not recorded |
| PPanGGOLiN | 2.3.2 |
| MMseqs2 | not recorded for the primary run; `8cc5ce36...` for the sweep |
| sourmash | 4.9.4 |
| VeryFastTree | 4.0.4 |
| NCBI Datasets API | v2alpha |

The full manifest, including each component's role, is in
[`../config/software_versions.tsv`](../config/software_versions.tsv). It was
produced by `scripts/data_processing/00_record_environment.py`, which should be
run first in any re-execution so that the environment actually used is
recorded.

## Installation

```bash
conda env create -f environment.yml      # includes the non-Python tools
conda activate ecc-genomics
```

or, for the Python analysis and figure layers only:

```bash
python -m pip install -r requirements.txt
```

## Paths

No script contains an absolute path. Two roots are resolved by
`scripts/_paths.py`:

- the **repository**, for configuration, results, tables, processed data and
  figures;
- the **working data directory**, for inputs that are retrieved rather than
  redistributed and the large intermediates derived from them. It defaults to
  `work/` and is overridden with the `ECC_DATA_ROOT` environment variable.

```bash
export ECC_DATA_ROOT=/path/to/working/data
```

The two shell scripts take the same variable and otherwise resolve paths
relative to their own location.

## Integrity

`../checksums.sha256.tsv` carries a SHA-256 for every tracked file. To verify:

```bash
python - <<'EOF'
import hashlib, csv, pathlib
bad = 0
with open("checksums.sha256.tsv", encoding="utf-8") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        p = pathlib.Path(row["path"])
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        if h != row["sha256"]:
            print("MISMATCH", p); bad += 1
print("ok" if not bad else f"{bad} mismatches")
EOF
```

## What would make this more reproducible

Stated plainly, since none of it is done:

1. **An archived snapshot with a DOI.** This repository is mutable and has no
   permanent identifier.
2. **A container image** pinning the non-Python tools, which would remove the
   MMseqs2 problem for future runs even though it cannot repair the past one.
3. **Deposit of the large intermediates** - the pan-genome HDF5 and the
   supermatrix - in a data repository, which would let someone verify the
   downstream stages without rebuilding them.
4. **Recording the bundled clustering binary's version** at run time. This is
   the single change that would have prevented the one real reproducibility
   gap in this work.
