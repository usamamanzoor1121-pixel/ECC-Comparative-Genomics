#!/usr/bin/env python3
"""Where the analysis reads from and writes to.

Two roots are distinguished.

``ROOT`` is this repository. It holds the configuration, the derived
results, the tables and the figures - everything small enough to keep under
version control.

``DATA`` is the working data directory. It holds what is retrieved rather
than redistributed - the genome FASTA and GFF3 files from NCBI RefSeq, the
PPanGGOLiN pan-genome, the cached Pfam profiles and the reference genomes -
together with the large intermediates derived from them. It defaults to
``work/`` inside the repository and can be pointed anywhere with the
``ECC_DATA_ROOT`` environment variable. ``data/README.md`` describes the
layout it is expected to have and how to populate it.

Results are grouped by analysis stage and tables by whether they are main
or supporting, so ``result()``, ``table()`` and ``figure_path()`` resolve a
bare file name to its place in the repository. A script therefore never
needs to know the directory layout.
"""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("ECC_DATA_ROOT", ROOT / "work"))

PROC = ROOT / "data" / "processed"
METADATA = ROOT / "data" / "metadata"
CONFIG = ROOT / "config"
FIGURES = ROOT / "figures"
TABLES = ROOT / "tables"
RESULTS = ROOT / "results"

# Each result file belongs to exactly one analysis stage.
RESULT_STAGE = {
    "ppanggolin_parameters.json": "pan_genome",
    "pangenome_partition_summary.json": "pan_genome",
    "heaps_law.json": "pan_genome",
    "threshold_sweep.json": "pan_genome",
    "dataset_reconciliation.json": "taxonomy",
    "ani_taxonomy.json": "taxonomy",
    "core_tree.nwk": "phylogeny",
    "core_tree_halfloci.nwk": "phylogeny",
    "phylogeny_build.json": "phylogeny",
    "gene_table_build.json": "marker_distribution",
    "panel_mapping_summary.json": "marker_distribution",
    "domain_validation.json": "marker_distribution",
    "domain_presence.json": "marker_distribution",
    "statistics.json": "marker_associations",
    "phylogenetic_association.json": "marker_associations",
    "clustering_jaccard.json": "marker_associations",
    "srfA_srfC_pagel_diagnostics.json": "marker_associations",
    "contrast_pvalues.json": "marker_associations",
    "structural_pairs.json": "marker_associations",
    "neighbourhood_analysis.json": "genomic_neighbourhood",
    "copy_number_resolution.json": "ampc",
}

MAIN_FIGURES = {
    "pan_genome_composition", "pan_genome_accumulation",
    "core_genome_phylogeny", "marker_distribution",
    "cdi_locus_characterisation", "marker_association_forest",
    "genomic_neighbourhood_analysis",
}


def result(name: str) -> Path:
    """Path of a result file inside ``results/<stage>/``."""
    try:
        stage = RESULT_STAGE[name]
    except KeyError:
        raise KeyError(
            f"{name!r} is not a known result file; add it to RESULT_STAGE "
            "in scripts/_paths.py") from None
    d = RESULTS / stage
    d.mkdir(parents=True, exist_ok=True)
    return d / name


def table(name: str) -> Path:
    """Path of a result table.

    Supporting tables are numbered ``S<n>_`` or carry an explicit prefix;
    everything else is a main table.
    """
    supporting = name.startswith("CDI_") or name[:1] == "S" and name[1:2].isdigit()
    d = TABLES / ("supplementary" if supporting else "main")
    d.mkdir(parents=True, exist_ok=True)
    return d / name


def figure_path(stem: str, ext: str) -> Path:
    """Path of a figure file inside ``figures/main`` or ``figures/supplementary``."""
    d = FIGURES / ("main" if stem in MAIN_FIGURES else "supplementary")
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{stem}.{ext}"
