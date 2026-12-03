#!/usr/bin/env python3
"""Internal consistency of the committed data.

Counts that must agree, value domains that must hold, and identifier sets
that must match across files. Reads only committed files.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
N_GENOMES = 148
N_FAMILIES = 23657
SCHEMES = ["A", "B", "C", "D", "D_pure", "E"]


def jload(rel):
    with open(ROOT / rel, encoding="utf-8") as fh:
        return json.load(fh)


def read_csv_rows(rel, delimiter=","):
    with open(ROOT / rel, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


# --------------------------------------------------------------------------
# pan-genome counts
# --------------------------------------------------------------------------
def test_partition_counts_sum_to_the_family_total():
    pg = jload("results/pan_genome/ppanggolin_parameters.json")
    total = (pg["numberOfPersistent"] + pg["numberOfShell"]
             + pg["numberOfCloud"])
    assert total == pg["numberOfClusters"] == N_FAMILIES
    assert pg["numberOfGenomes"] == N_GENOMES
    assert pg["numberOfGenes"] == 692_602
    assert pg["numberOfPartitions"] == 3


def test_partition_summary_agrees_with_the_pangenome_metadata():
    pg = jload("results/pan_genome/ppanggolin_parameters.json")
    ps = jload("results/pan_genome/pangenome_partition_summary.json")
    assert ps["persistent_shell_cloud_total"] == pg["numberOfClusters"]
    counts = ps["partition_file_counts"]
    assert counts["persistent"] == pg["numberOfPersistent"]
    assert counts["shell"] == pg["numberOfShell"]
    assert counts["cloud"] == pg["numberOfCloud"]


def test_partition_percentages_sum_to_one_hundred():
    ps = jload("results/pan_genome/pangenome_partition_summary.json")
    pct = ps["partition_percentages"]
    assert abs(sum(float(v) for v in pct.values()) - 100.0) < 0.1


def test_family_frequency_table_covers_every_family():
    rows = read_csv_rows("data/processed/family_frequency.csv")
    assert len(rows) == N_FAMILIES
    col = next(c for c in rows[0] if "genome" in c.lower()
               and ("n_" in c.lower() or "count" in c.lower()
                    or "freq" in c.lower()))
    vals = [int(float(r[col])) for r in rows]
    assert min(vals) >= 1 and max(vals) <= N_GENOMES
    assert sum(v == N_GENOMES for v in vals) == 1994, (
        "families present in every genome")
    assert sum(v == 1 for v in vals) == 8821, "single-genome families"


def test_recorded_clustering_parameters_are_the_documented_ones():
    pg = jload("results/pan_genome/ppanggolin_parameters.json")
    cl = pg["parameters"]["cluster"]
    assert cl["identity"] == 0.8 and cl["coverage"] == 0.8
    assert str(cl["mode"]) == "1"
    assert cl["no_defrag"] is False
    assert cl["translation_table"] == 11
    part = pg["parameters"]["partition"]
    assert part["nb_of_partitions"] == 3
    assert part["beta"] == 0.0
    assert part["seed"] == 42
    assert part["ICL_margin"] == 0.05


# --------------------------------------------------------------------------
# dataset definition
# --------------------------------------------------------------------------
def test_dataset_reconciliation_adds_up():
    d = jload("results/taxonomy/dataset_reconciliation.json")
    assert d["candidate_assemblies_with_fasta"] == 219
    assert d["qc_pass_recomputed"] + d["qc_fail_recomputed"] == 219
    assert d["qc_pass_recomputed"] == d["post_qc_list_size"] == 215
    status = d["ncbi_status_counts"]
    assert status["latest"] + status["suppressed"] == 215
    assert d["final_analysed"] == d["final_with_gff3"] == N_GENOMES
    assert d["qc_verdict_disagreements_vs_stored_table"] == 0
    assert d["duplicate_assembly_accessions_in_final"] == []
    assert d["final_genes_per_genome"]["total"] == 692_602


def test_accession_sets_agree_across_files():
    def accs(rel, col="assembly_accession", delim="\t"):
        return {r[col] for r in read_csv_rows(rel, delim)}

    cfg = accs("config/genome_accessions.tsv")
    meta = accs("data/metadata/genome_metadata.tsv")
    manifest = accs("data/metadata/sample_manifest.tsv")
    assert len(cfg) == N_GENOMES
    assert cfg == meta == manifest

    s1 = {r["assembly_accession"] for r in
          read_csv_rows("tables/supplementary/S1_genome_quality_control.csv")
          if r["in_final_148"].strip().lower() == "true"}
    assert s1 == cfg, "S1's final-148 flag disagrees with the accession list"

    s2 = {re.match(r"(GC[AF]_\d+\.\d+)", r["genome"]).group(1) for r in
          read_csv_rows("tables/supplementary/S2_dataset_taxonomy.csv")}
    assert s2 == cfg, "S2 covers a different genome set"


def test_quality_control_table_respects_its_own_thresholds():
    rows = [r for r in
            read_csv_rows("tables/supplementary/S1_genome_quality_control.csv")
            if r["in_final_148"].strip().lower() == "true"]
    assert len(rows) == N_GENOMES
    for r in rows:
        assert int(r["contig_n50"]) >= 10_000
        assert int(r["n_contigs"]) <= 500
        assert 4.0 <= float(r["genome_size_mb"]) <= 7.0
        assert r["qc_pass_recomputed"].strip().lower() == "true"
        assert r["ncbi_status"] == "latest"


# --------------------------------------------------------------------------
# presence matrices
# --------------------------------------------------------------------------
@pytest.mark.parametrize("scheme", SCHEMES)
def test_presence_matrix_is_binary_over_the_analysed_genomes(scheme):
    rows = read_csv_rows(f"data/processed/presence_matrix_scheme_{scheme}.csv")
    assert len(rows) == N_GENOMES, f"scheme {scheme}: {len(rows)} rows"
    first = next(iter(rows[0]))                 # the index column
    targets = [c for c in rows[0] if c != first]
    assert targets, f"scheme {scheme} has no target columns"
    for r in rows:
        for c in targets:
            assert r[c] in ("0", "1"), (
                f"scheme {scheme}, {r[first]}, {c}: {r[c]!r} is not binary")


def test_presence_matrices_cover_the_same_genomes():
    sets = {}
    for scheme in SCHEMES:
        rows = read_csv_rows(
            f"data/processed/presence_matrix_scheme_{scheme}.csv")
        first = next(iter(rows[0]))
        sets[scheme] = {r[first] for r in rows}
    reference = sets["A"]
    assert len(reference) == N_GENOMES
    for scheme, s in sets.items():
        assert s == reference, f"scheme {scheme} covers different genomes"


def test_scheme_e_covers_only_the_targets_with_a_usable_profile():
    rows = read_csv_rows("data/processed/presence_matrix_scheme_E.csv")
    first = next(iter(rows[0]))
    targets = [c for c in rows[0] if c != first]
    assert len(targets) == 10, (
        "scheme E covers the 10 targets with a usable Pfam profile")


# --------------------------------------------------------------------------
# phylogeny
# --------------------------------------------------------------------------
@pytest.mark.parametrize("rel", ["results/phylogeny/core_tree.nwk",
                                 "results/phylogeny/core_tree_halfloci.nwk"])
def test_tree_has_one_tip_per_analysed_genome(rel):
    nwk = (ROOT / rel).read_text(encoding="utf-8").strip()
    assert nwk.endswith(";")
    assert nwk.count("(") == nwk.count(")"), "unbalanced parentheses"
    tips = re.findall(r"[(,]\s*([A-Za-z0-9_.]+):", nwk)
    assert len(tips) == N_GENOMES, f"{rel}: {len(tips)} tips"
    assert len(set(tips)) == N_GENOMES, f"{rel}: duplicate tip labels"


def test_core_loci_table_matches_the_build_record():
    pb = jload("results/phylogeny/phylogeny_build.json")
    rows = read_csv_rows("data/processed/core_loci_used.csv")
    sel = pb["locus_selection"]
    assert len(rows) == sel["n_candidate_loci"] == 1619
    kept = [r for r in rows if r["status"] == "kept"]
    dropped = [r for r in rows if r["status"] == "dropped"]
    assert len(kept) == sel["n_loci_kept"] == 1595
    assert len(dropped) == sel["n_loci_dropped"] == 24
    assert all(r["reason"].strip() for r in dropped), (
        "a dropped locus without a stated reason")
    assert sel["n_candidate_loci"] - sel["n_loci_dropped"] == sel["n_loci_kept"]
    assert sum(sel["drop_reasons"].values()) == sel["n_loci_dropped"]
    aln = pb["alignment"]
    assert aln["n_taxa"] == N_GENOMES
    assert aln["variable_sites"] < aln["supermatrix_length_aa"]
    assert aln["tree_alignment_length_aa"] == aln["variable_sites"]


def test_branch_length_caveat_is_recorded_with_the_tree():
    pb = jload("results/phylogeny/phylogeny_build.json")
    caveat = pb["tree"]["branch_length_caveat"]
    assert "per VARIABLE site" in caveat or "per variable site" in caveat
    assert "ascertainment" in caveat


# --------------------------------------------------------------------------
# rarefaction
# --------------------------------------------------------------------------
def test_rarefaction_curve_spans_every_sample_size():
    rows = read_csv_rows("data/processed/pangenome_rarefaction.csv")
    col = next(c for c in rows[0]
               if c.lower() in ("n", "n_genomes", "sample_size", "n_sampled"))
    sizes = {int(float(r[col])) for r in rows}
    assert sizes == set(range(1, N_GENOMES + 1))


# --------------------------------------------------------------------------
# taxonomy
# --------------------------------------------------------------------------
def test_ani_assignment_covers_every_genome_and_sums_correctly():
    rows = read_csv_rows("tables/supplementary/S26_ani_reference_assignment.csv")
    assert len(rows) == N_GENOMES
    above = [r for r in rows if r["above_95_threshold"].strip().lower() == "true"]
    assert len(above) == 138
    assert len(rows) - len(above) == 10


def test_ani_reference_matrix_shape():
    rows = read_csv_rows("tables/supplementary/S27_ani_reference_matrix.csv")
    assert len(rows) == N_GENOMES
    cols = [c for c in rows[0] if c and c != next(iter(rows[0]))]
    assert len(cols) == 18, "one column per reference genome"


# --------------------------------------------------------------------------
# statistics tables
# --------------------------------------------------------------------------
def test_scheme_a_association_table_is_all_pairs_of_the_panel():
    rows = read_csv_rows("tables/main/marker_associations_scheme_A.csv")
    assert len(rows) == 136, "17 targets give 136 unordered pairs"
    assert all(r["scheme"] == "A_single_cluster" for r in rows)


def test_every_non_estimable_row_carries_a_reason():
    rows = read_csv_rows(
        "tables/supplementary/S10_pairwise_associations_all_schemes.csv")
    assert rows
    reason_col = next((c for c in rows[0]
                       if "note" in c.lower() or "reason" in c.lower()), None)
    assert reason_col, "the all-pairs table must explain non-estimable pairs"
    for r in rows:
        if r.get("estimable", "").strip().lower() == "false":
            assert r[reason_col].strip(), (
                "a non-estimable pair without a stated reason")


def test_prevalence_counts_never_exceed_the_dataset():
    rows = read_csv_rows("tables/main/marker_prevalence_by_scheme.csv")
    assert rows
    n_col = next(c for c in rows[0] if c.lower() in ("n_present", "n"))
    for r in rows:
        if r[n_col].strip():
            assert 0 <= int(float(r[n_col])) <= N_GENOMES


def test_neighbourhood_pairs_never_claim_more_than_the_resolvable_genomes():
    nb = jload("results/genomic_neighbourhood/neighbourhood_analysis.json")
    found = 0
    for group, pairs in nb["pairwise_linkage"].items():
        for pair, rec in pairs.items():
            both = rec["n_genomes_with_both"]
            res = rec["n_resolvable"]
            unres = rec["n_unresolved_by_assembly"]
            found += 1
            assert res + unres == both, (
                f"{group}/{pair}: {res} resolvable + {unres} unresolved "
                f"!= {both} carrying both")
            assert rec["n_within_20kb_among_resolvable"] <= res, (
                f"{group}/{pair}: more clustered than resolvable")
            assert rec["n_same_contig"] <= both
    assert found >= 5, "expected several gene pairs in the linkage output"


def test_srf_cluster_is_contiguous_in_every_carrier():
    nb = jload("results/genomic_neighbourhood/neighbourhood_analysis.json")
    srf = nb["pairwise_linkage"]["srf_cluster"]
    assert srf, "the srf locus must be in the linkage output"
    for pair, rec in srf.items():
        assert rec["n_unresolved_by_assembly"] == 0, (
            f"{pair}: no genome should be unresolved for a contiguous locus")
        assert rec["n_within_20kb_among_resolvable"] == rec["n_resolvable"], (
            f"{pair}: every resolvable carrier should be within 20 kb")
        assert rec["intergenic_distance_bp_same_contig"]["max"] <= 20_000


def test_no_cdib_tpsb_transporter_domain_was_detected():
    """The CDI transporter model PF12545 matched nothing.

    This is the observation that makes functional CDI prevalence not
    estimable, so it is checked rather than taken on trust.
    """
    dp = jload("results/marker_distribution/domain_presence.json")
    assert "PF12545" in dp["pfam_profiles"], (
        "the CdiB/TpsB transporter model must be among the profiles searched")
    counts = dp["per_pfam_genome_counts"]
    assert counts.get("PF12545", 0) == 0, (
        "PF12545 matched a genome; the claim that no transporter domain was "
        "detected would no longer hold")
    assert dp["domain_group_prevalence"]["CdiA_CT_domain"]["n_genomes"] == 0


def test_cdi_locus_is_reported_as_necessary_but_not_sufficient():
    nb = jload("results/genomic_neighbourhood/neighbourhood_analysis.json")
    arch = nb["cdi_locus_architecture"]
    assert "necessary but not sufficient" in arch["definition"], (
        "the CDI locus definition must state that it is not sufficient")
    assert arch["n_genomes_with_candidate_cdi_locus"] == 52
    assert arch["pct_genomes_with_candidate_cdi_locus"] == 35.1
