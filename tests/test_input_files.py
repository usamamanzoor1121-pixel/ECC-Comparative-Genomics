#!/usr/bin/env python3
"""Every file the documentation and the scripts refer to exists and parses.

These tests read only committed files: no genome data, no network access and
no external tools. Run from the repository root with `python -m pytest tests/`.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

# --------------------------------------------------------------------------
# the files the repository promises
# --------------------------------------------------------------------------
ROOT_FILES = [
    "README.md", "LICENSE", "CITATION.cff", "CHANGELOG.md",
    ".gitignore", ".gitattributes", "requirements.txt", "environment.yml",
    "checksums.sha256.tsv", "PROJECT_FILE_INVENTORY.md",
]

CONFIG_FILES = [
    "config/project_config.yaml", "config/analysis_parameters.yaml",
    "config/genome_accessions.tsv", "config/software_versions.tsv",
]

DATA_FILES = [
    "data/README.md",
    "data/metadata/genome_metadata.tsv",
    "data/metadata/sample_manifest.tsv",
    "data/reference/ani_reference_genomes.tsv",
    "data/processed/family_frequency.csv",
    "data/processed/pangenome_rarefaction.csv",
    "data/processed/core_loci_used.csv",
]

SCHEMES = ["A", "B", "C", "D", "D_pure", "E"]

RESULT_FILES = [
    "results/pan_genome/ppanggolin_parameters.json",
    "results/pan_genome/pangenome_partition_summary.json",
    "results/pan_genome/heaps_law.json",
    "results/pan_genome/threshold_sweep.json",
    "results/taxonomy/ani_taxonomy.json",
    "results/taxonomy/dataset_reconciliation.json",
    "results/phylogeny/core_tree.nwk",
    "results/phylogeny/core_tree_halfloci.nwk",
    "results/phylogeny/phylogeny_build.json",
    "results/marker_distribution/gene_table_build.json",
    "results/marker_distribution/panel_mapping_summary.json",
    "results/marker_distribution/domain_validation.json",
    "results/marker_distribution/domain_presence.json",
    "results/marker_associations/statistics.json",
    "results/marker_associations/phylogenetic_association.json",
    "results/marker_associations/clustering_jaccard.json",
    "results/marker_associations/srfA_srfC_pagel_diagnostics.json",
    "results/marker_associations/contrast_pvalues.json",
    "results/marker_associations/structural_pairs.json",
    "results/genomic_neighbourhood/neighbourhood_analysis.json",
    "results/ampc/copy_number_resolution.json",
]

MAIN_TABLES = [
    "marker_panel_composition.csv", "marker_prevalence_by_scheme.csv",
    "marker_associations_scheme_A.csv", "priority_associations_all_schemes.csv",
    "phylogenetic_comparative_results.csv", "genomic_neighbourhoods.csv",
]

DOC_PAGES = [
    "README.md", "research_overview.md", "scientific_background.md",
    "research_objectives.md", "data_description.md", "methods.md",
    "results.md", "statistical_analysis.md", "biological_interpretation.md",
    "limitations.md", "reproducibility.md", "glossary.md",
]

WORKFLOW_PAGES = [
    "README.md",
    "01_genome_acquisition_and_quality_control.md",
    "02_pangenome_construction.md",
    "03_pangenome_openness.md",
    "04_taxonomic_assignment.md",
    "05_gene_table.md",
    "06_marker_panel_definition.md",
    "07_protein_domain_evidence.md",
    "08_core_genome_phylogeny.md",
    "09_association_statistics.md",
    "10_comparative_and_organisation.md",
]

SCRIPTS = [
    "scripts/_paths.py",
    "scripts/data_processing/00_record_environment.py",
    "scripts/data_processing/01_genome_quality_control.py",
    "scripts/data_processing/04_build_gene_table.py",
    "scripts/genomics/02_pangenome_summary.py",
    "scripts/genomics/02b_partition_sensitivity.sh",
    "scripts/genomics/03_pangenome_openness.py",
    "scripts/genomics/05_marker_panel_mapping.py",
    "scripts/genomics/06_protein_domain_scan_families.py",
    "scripts/genomics/07_protein_domain_scan_proteomes.py",
    "scripts/genomics/08_core_genome_alignment.py",
    "scripts/genomics/08b_core_genome_tree.py",
    "scripts/genomics/10_genomic_neighbourhood.py",
    "scripts/genomics/20_clustering_threshold_sweep.sh",
    "scripts/genomics/21_ani_taxonomy.py",
    "scripts/genomics/22_threshold_sweep_analysis.py",
    "scripts/statistics/09_marker_association_tests.py",
    "scripts/statistics/11_accessory_structure.py",
    "scripts/statistics/12_phylogenetic_comparative.py",
    "scripts/visualisation/16_make_figures.py",
    "scripts/validation/V1_model_identifiability.py",
    "scripts/validation/V2_contrast_test_two_sided.py",
    "scripts/validation/V3_cross_analysis_reconciliation.py",
    "scripts/validation/V4_flag_structurally_dependent_pairs.py",
]


@pytest.mark.parametrize("rel", ROOT_FILES + CONFIG_FILES + DATA_FILES
                         + RESULT_FILES + SCRIPTS)
def test_file_exists(rel):
    p = ROOT / rel
    assert p.is_file(), f"missing: {rel}"
    assert p.stat().st_size > 0, f"empty: {rel}"


@pytest.mark.parametrize("name", MAIN_TABLES)
def test_main_table_exists(name):
    assert (ROOT / "tables/main" / name).is_file()


@pytest.mark.parametrize("name", DOC_PAGES)
def test_doc_page_exists(name):
    p = ROOT / "docs" / name
    assert p.is_file() and p.stat().st_size > 500, f"missing or stub: {name}"


@pytest.mark.parametrize("name", WORKFLOW_PAGES)
def test_workflow_page_exists(name):
    p = ROOT / "workflow" / name
    assert p.is_file() and p.stat().st_size > 500, f"missing or stub: {name}"


@pytest.mark.parametrize("scheme", SCHEMES)
def test_presence_matrix_exists(scheme):
    p = ROOT / "data/processed" / f"presence_matrix_scheme_{scheme}.csv"
    assert p.is_file(), f"missing presence matrix for scheme {scheme}"


def test_supplementary_tables_present():
    supp = sorted(p.name for p in (ROOT / "tables/supplementary").glob("*.csv"))
    assert len(supp) >= 33, f"expected at least 33 supporting tables, got {len(supp)}"
    numbered = {int(m.group(1)) for n in supp
                if (m := re.match(r"S(\d+)_", n))}
    for required in (1, 2, 3, 5, 10, 18, 26, 34):
        assert required in numbered, f"missing supporting table S{required}"


# --------------------------------------------------------------------------
# the files parse
# --------------------------------------------------------------------------
@pytest.mark.parametrize("rel", [r for r in RESULT_FILES if r.endswith(".json")])
def test_result_json_parses(rel):
    with open(ROOT / rel, encoding="utf-8") as fh:
        obj = json.load(fh)          # tolerates NaN, which some outputs carry
    assert isinstance(obj, dict) and obj


@pytest.mark.parametrize("rel", ["config/project_config.yaml",
                                 "config/analysis_parameters.yaml",
                                 "CITATION.cff"])
def test_yaml_parses(rel):
    yaml = pytest.importorskip("yaml")
    with open(ROOT / rel, encoding="utf-8") as fh:
        obj = yaml.safe_load(fh)
    assert isinstance(obj, dict) and obj


CONFIRMED_AUTHORS = [
    ("Usama", "Manzoor", "Jinnah Sindh Medical University"),
    ("Ayesha", "Khalid", "Lahore College for Women University"),
    ("Yulia A.", "Medvedeva",
     "Muhammad Bin Zaid University of Artificial Intelligence"),
]


def test_citation_carries_the_confirmed_author_list():
    """The author list, its order and the affiliations are all pinned.

    Authorship was confirmed on 3 December 2026. This test fails if a name,
    an affiliation or the author order changes, or if a fourth author
    appears, so that the attribution cannot drift unnoticed.
    """
    yaml = pytest.importorskip("yaml")
    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    authors = cff["authors"]
    assert len(authors) == len(CONFIRMED_AUTHORS), (
        f"expected {len(CONFIRMED_AUTHORS)} authors, found {len(authors)}")
    for i, (given, family, affil) in enumerate(CONFIRMED_AUTHORS):
        a = authors[i]
        assert a.get("given-names") == given, (
            f"author {i + 1}: given-names {a.get('given-names')!r} != {given!r}")
        assert a.get("family-names") == family, (
            f"author {i + 1}: family-names {a.get('family-names')!r} "
            f"!= {family!r}")
        assert a.get("affiliation") == affil, (
            f"author {i + 1}: affiliation {a.get('affiliation')!r} != {affil!r}")


def test_citation_invents_no_personal_or_doi_metadata():
    """No ORCID, email or DOI was supplied, so none may appear."""
    yaml = pytest.importorskip("yaml")
    raw = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    cff = yaml.safe_load(raw)
    for i, a in enumerate(cff["authors"], 1):
        assert "orcid" not in a, (
            f"author {i} carries an ORCID; none was supplied")
        assert "email" not in a, (
            f"author {i} carries an email address; none was supplied")
    assert "doi" not in cff, "no DOI has been minted, so none may be asserted"
    assert "0000-0000-0000-0000" not in raw.split("authors:")[-1], (
        "the ORCID format template must stay in the header comment, not in "
        "the author entries")


# --------------------------------------------------------------------------
# shape and content of the committed tables
# --------------------------------------------------------------------------
def _read_tsv(rel):
    with open(ROOT / rel, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_genome_accessions_table():
    rows = _read_tsv("config/genome_accessions.tsv")
    assert len(rows) == 148
    for col in ("assembly_accession", "assembly_name", "organism", "taxid",
                "assembly_level", "genome_size_bp", "n_contigs",
                "contig_n50", "annotation_source", "ncbi_status"):
        assert col in rows[0], f"missing column {col}"
    accs = [r["assembly_accession"] for r in rows]
    assert len(set(accs)) == 148, "duplicate accessions"
    for a in accs:
        assert re.fullmatch(r"GC[AF]_\d+\.\d+", a), f"malformed accession {a}"
    for r in rows:
        assert r["ncbi_status"] == "latest"
        assert 4_000_000 <= int(r["genome_size_bp"]) <= 7_000_000
        assert 1 <= int(r["n_contigs"]) <= 500


def test_sample_manifest_carries_retrieval_commands():
    rows = _read_tsv("data/metadata/sample_manifest.tsv")
    assert len(rows) == 148
    for r in rows:
        cmd = r["ncbi_datasets_command"]
        assert cmd.startswith("datasets download genome accession ")
        assert r["assembly_accession"] in cmd


def test_reference_panel():
    rows = _read_tsv("data/reference/ani_reference_genomes.tsv")
    assert len(rows) == 18, "the ANI reference panel is 18 genomes"
    roles = [r["role"] for r in rows]
    assert roles.count("outgroup") == 2
    assert roles.count("Enterobacter reference") == 16


def test_software_versions_carry_no_personal_paths():
    rows = _read_tsv("config/software_versions.tsv")
    assert len(rows) >= 15
    blob = " ".join(r.get("location") or "" for r in rows)
    for bad in ("Users", "/home/", "Documents", "Desktop"):
        assert bad not in blob, f"a personal path survived in {bad!r}"
    comps = {r["component"] for r in rows}
    for required in ("python", "ppanggolin", "mmseqs2", "sourmash"):
        assert required in comps, f"{required} version not recorded"


def test_figure_manifest_matches_the_committed_figures():
    with open(ROOT / "figures/figure_manifest.csv", encoding="utf-8",
              newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 10, "ten figures are documented"
    for r in rows:
        stem, group = r["figure"], r["placement"]
        assert group in ("main", "supplementary")
        for ext in ("png", "svg", "pdf"):
            p = ROOT / "figures" / group / f"{stem}.{ext}"
            assert p.is_file(), f"missing figure file {p.relative_to(ROOT)}"
        assert len(r["caption"]) > 80, f"caption too short for {stem}"
        assert r["data_sources"], f"no data sources recorded for {stem}"


def test_no_manuscript_material_is_tracked():
    """The repository holds data, code and results - not manuscripts."""
    banned_ext = {".docx", ".doc", ".odt", ".rtf", ".tex", ".pptx"}
    banned_word = ("manuscript", "cover_letter", "coverletter", "rebuttal",
                   "submission", "reviewer")
    for p in ROOT.rglob("*"):
        if not p.is_file() or ".git" in p.parts:
            continue
        rel = p.relative_to(ROOT).as_posix()
        assert p.suffix.lower() not in banned_ext, f"manuscript file: {rel}"
        low = p.name.lower()
        for word in banned_word:
            assert word not in low, f"manuscript-named file: {rel}"
        if p.suffix.lower() == ".pdf":
            assert rel.startswith("figures/"), (
                f"the only PDFs tracked are figures; found {rel}")
