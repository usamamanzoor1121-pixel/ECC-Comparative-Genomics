#!/usr/bin/env python3
"""The documentation agrees with the result files it quotes.

Every headline number in README.md and docs/ is quoted from a file in
results/ or tables/. These tests recompute the quotation from the source and
compare. A failure means the prose and the results have diverged: the result
files are the authority, and the prose is what needs correcting.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def jload(rel):
    with open(ROOT / rel, encoding="utf-8") as fh:
        return json.load(fh)


def rows(rel, delimiter=","):
    with open(ROOT / rel, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def text(*rels):
    return "\n".join((ROOT / r).read_text(encoding="utf-8") for r in rels)


PROSE = text("README.md", "docs/results.md", "docs/research_overview.md",
             "docs/data_description.md", "docs/biological_interpretation.md",
             "docs/limitations.md", "docs/reproducibility.md",
             "workflow/02_pangenome_construction.md",
             "workflow/03_pangenome_openness.md",
             "workflow/04_taxonomic_assignment.md",
             "workflow/07_protein_domain_evidence.md",
             "workflow/08_core_genome_phylogeny.md",
             "workflow/09_association_statistics.md",
             "workflow/10_comparative_and_organisation.md")

# the prose uses thousands separators and en dashes
FLAT = (PROSE.replace(",", "").replace("–", "-").replace("−", "-")
        .replace(" ", " "))


def quoted(value, where=FLAT):
    """Is this value written somewhere in the prose?"""
    return str(value) in where


# --------------------------------------------------------------------------
# pan-genome
# --------------------------------------------------------------------------
def test_family_and_partition_counts_are_quoted_correctly():
    pg = jload("results/pan_genome/ppanggolin_parameters.json")
    for value in (pg["numberOfClusters"], pg["numberOfPersistent"],
                  pg["numberOfShell"], pg["numberOfCloud"],
                  pg["numberOfGenes"], pg["numberOfGenomes"]):
        assert quoted(value), f"{value} is not quoted in the documentation"
    # and no stale value from a different partition is quoted
    for stale in (23652, 3957, 1739, 17960):
        assert not quoted(stale), f"stale count {stale} appears in the prose"


def test_partition_percentages_are_quoted_correctly():
    ps = jload("results/pan_genome/pangenome_partition_summary.json")
    for part, pct in ps["partition_percentages"].items():
        assert quoted(f"{float(pct):.1f}"), (
            f"{part} share {pct} is not quoted as written")


def test_heaps_law_values_are_quoted_correctly():
    h = jload("results/pan_genome/heaps_law.json")
    fit = h["fit_nls_all_replicates"]
    boot = h["bootstrap_over_permutations"]
    decay = h["new_gene_decay_fit"]

    assert quoted(f"{fit['gamma']:.3f}"), "gamma is not quoted to 3 decimals"
    lo, hi = boot["gamma_ci95_percentile"]
    assert quoted(f"{lo:.3f}") and quoted(f"{hi:.3f}"), (
        "the bootstrap interval for gamma is not quoted as computed")
    assert quoted(f"{h['fit_loglog_ols']['gamma']:.3f}"), (
        "the log-log gamma is not quoted")
    assert quoted(f"{decay['alpha']:.3f}"), "alpha is not quoted"
    alo, ahi = decay["alpha_ci95"]
    assert quoted(f"{alo:.3f}") and quoted(f"{ahi:.3f}")
    assert quoted(round(decay["mean_new_families_at_n148"])), (
        "the new families contributed by the 148th genome is not quoted")


def test_threshold_sweep_range_is_quoted_correctly():
    sw = rows("tables/supplementary/S29_threshold_sweep_pangenome.csv")
    ok = [r for r in sw if r.get("status", "ok") == "ok"
          and r.get("n_gene_families", "").strip()]
    fams = [int(float(r["n_gene_families"])) for r in ok]
    assert quoted(min(fams)) and quoted(max(fams)), (
        f"the sweep range {min(fams)}-{max(fams)} is not quoted as computed")
    clouds = [float(r["cloud_pct"]) for r in ok if r.get("cloud_pct", "").strip()]
    assert quoted(f"{min(clouds):.1f}") and quoted(f"{max(clouds):.1f}"), (
        "the cloud-share range is not quoted as computed")


# --------------------------------------------------------------------------
# dataset
# --------------------------------------------------------------------------
def test_dataset_counts_are_quoted_correctly():
    d = jload("results/taxonomy/dataset_reconciliation.json")
    for value in (d["candidate_assemblies_with_fasta"],
                  d["qc_pass_recomputed"], d["final_analysed"],
                  d["ncbi_status_counts"]["suppressed"],
                  d["final_single_contig_assemblies"],
                  d["final_assemblies_over_100_contigs"]):
        assert quoted(value), f"dataset count {value} is not quoted"


def test_assembly_statistics_are_quoted_correctly():
    d = jload("results/taxonomy/dataset_reconciliation.json")
    size = d["final_genome_size_mb"]
    assert quoted(f"{size['min']:.2f}") and quoted(f"{size['max']:.2f}")
    assert quoted(f"{size['median']:.2f}")
    contigs = d["final_n_contigs"]
    assert quoted(int(contigs["min"])) and quoted(int(contigs["max"]))
    assert quoted(round(contigs["median"]))
    genes = d["final_genes_per_genome"]
    assert quoted(int(genes["min"])) and quoted(int(genes["max"]))
    assert quoted(round(genes["median"]))


# --------------------------------------------------------------------------
# taxonomy
# --------------------------------------------------------------------------
def test_ani_assignment_counts_are_quoted_correctly():
    assign = rows("tables/supplementary/S26_ani_reference_assignment.csv")
    above = sum(1 for r in assign
                if r["above_95_threshold"].strip().lower() == "true")
    assert above == 138 and quoted(above)
    assert quoted(len(assign) - above)


def test_ani_margin_is_quoted_correctly():
    a = jload("results/taxonomy/ani_taxonomy.json")
    blob = json.dumps(a)
    m = re.search(r'"median[_a-z]*margin[_a-z]*"\s*:\s*([0-9.]+)', blob)
    assert m, "the ANI margin must be recorded in the result file"
    margin = float(m.group(1))
    assert quoted(f"{margin:.2f}"), (
        f"the median ANI margin {margin} is not quoted as computed")


def test_within_dataset_cluster_sizes_are_quoted_correctly():
    a = jload("results/taxonomy/ani_taxonomy.json")
    blob = json.dumps(a)
    m = re.search(r'"cluster_sizes"\s*:\s*\[([0-9,\s]+)\]', blob)
    assert m, "the within-dataset cluster sizes must be recorded"
    sizes = [int(x) for x in m.group(1).replace(" ", "").split(",") if x]
    assert sum(sizes) == 148
    assert quoted(len(sizes)), "the number of clusters is not quoted"
    assert quoted(max(sizes)), "the largest cluster size is not quoted"


# --------------------------------------------------------------------------
# presence calling
# --------------------------------------------------------------------------
def test_flagellin_is_reported_as_universal():
    dp = jload("results/marker_distribution/domain_presence.json")
    fl = dp["domain_group_prevalence"]["Flagellin_domain"]
    assert fl["n_genomes"] == 148 and fl["prevalence_pct"] == 100.0
    for value in (fl["n_proteins"], fl["n_families"],
                  int(fl["median_copies_per_carrier"])):
        assert quoted(value), f"flagellin domain figure {value} is not quoted"
    # the universality must be stated, not merely implied
    assert re.search(r"flagellin[^.]{0,200}(all 148|every genome|100 ?%)",
                     PROSE, re.I | re.S), (
        "the documentation must state that flagellin is detected in every "
        "genome")


def test_prevalence_spread_across_schemes_is_quoted_correctly():
    prev = rows("tables/supplementary/S5_prevalence_by_calling_scheme.csv")
    idx = next(iter(prev[0]))
    by_target = {r[idx]: r for r in prev}

    def pct(target, col):
        v = by_target[target][col]
        return None if not v.strip() else float(v)

    checks = [("Flagellin_structural", "A_pct"),
              ("Flagellin_structural", "D_pct"),
              ("CdiA_toxin_named", "D_pct")]
    for target, col in checks:
        v = pct(target, col)
        assert v is not None, f"{target}/{col} is empty"
        written = f"{v:.1f}" if v % 1 else f"{v:.0f}"
        assert quoted(written) or quoted(f"{v:.2f}"), (
            f"{target} {col} = {v} is not quoted as computed")


def test_scheme_e_coverage_is_stated():
    dp = jload("results/marker_distribution/domain_presence.json")
    groups = dp["domain_group_prevalence"]
    empty = [g for g, v in groups.items() if v["n_genomes"] == 0]
    assert empty, "the profiles that matched nothing must be recorded"
    assert re.search(r"(matched nothing|no profile exists|NOT_AVAILABLE)",
                     PROSE), (
        "the documentation must state which domain profiles produced no "
        "evidence")


# --------------------------------------------------------------------------
# associations
# --------------------------------------------------------------------------
def test_headline_odds_ratio_is_quoted_correctly():
    assoc = rows("tables/main/marker_associations_scheme_A.csv")
    hit = [r for r in assoc
           if {r["gene1"], r["gene2"]} == {"Hemagglutinin", "Flagellin_structural"}]
    assert len(hit) == 1, "the haemagglutinin x flagellin pair must be present"
    r = hit[0]
    for value, dp in ((float(r["or_conditional_mle"]), 2),
                      (float(r["or_ci_low"]), 2),
                      (float(r["or_ci_high"]), 2)):
        assert quoted(f"{value:.{dp}f}"), (
            f"{value} is not quoted to {dp} decimals in the documentation")
    assert float(r["fisher_p"]) < 1e-7
    assert r["significant_bonferroni_0.05"].strip().lower() == "true"


def test_deduplication_sensitivity_is_quoted_correctly():
    dd = rows("tables/supplementary/S25_deduplication_sensitivity.csv")
    assert dd, "the deduplication sensitivity table must not be empty"
    ns = {int(float(r[c])) for r in dd for c in r
          if c.lower() in ("n", "n_genomes", "n_genomes_retained")
          and r[c].strip()}
    assert ns, "the deduplicated sample sizes must be recorded"
    for n in ns:
        assert quoted(n), f"deduplicated n = {n} is not quoted"


def test_contrast_tests_are_reported_two_sided():
    cp = jload("results/marker_associations/contrast_pvalues.json")
    blob = json.dumps(cp).lower()
    assert "two-sided" in blob or "two_sided" in blob
    s33 = rows("tables/supplementary/S33_contrast_pvalues_one_vs_two_sided.csv")
    assert s33, "the one- versus two-sided comparison must be tabulated"
    cols = set(s33[0])
    assert any("two_sided" in c for c in cols)
    assert any("one_sided" in c for c in cols)
    assert re.search(r"two-sided", PROSE), (
        "the documentation must state that the contrast test is two-sided")


def test_srfa_srfc_is_reported_as_not_interpretable():
    diag = jload("results/marker_associations/srfA_srfC_pagel_diagnostics.json")
    blob = json.dumps(diag).lower()
    assert "not" in blob and "interpretable" in blob, (
        "the diagnostics must record that the statistic is not interpretable")
    assert re.search(r"not interpretable", PROSE, re.I), (
        "the documentation must state that the SrfA x SrfC likelihood ratio "
        "is not interpretable")
    assert not re.search(
        r"srfA[^.]{0,160}\bis (?:clear |strong )?evidence (?:of|for) "
        r"(?:repeated )?correlated evolution", PROSE, re.I), (
        "SrfA x SrfC must not be presented as evidence of correlated "
        "evolution")


def test_multiple_testing_denominators_are_quoted_correctly():
    den = rows("tables/supplementary/S34_multiple_testing_denominators.csv")
    assert den
    for r in den:
        for col in r:
            if "possible_pairs" in col and r[col].strip():
                assert quoted(int(float(r[col]))), (
                    f"denominator {r[col]} is not quoted")


# --------------------------------------------------------------------------
# genomic organisation
# --------------------------------------------------------------------------
def test_neighbourhood_figures_are_quoted_correctly():
    nb = jload("results/genomic_neighbourhood/neighbourhood_analysis.json")
    for group, pairs in nb["pairwise_linkage"].items():
        for pair, rec in pairs.items():
            if rec["n_genomes_with_both"] < 50:
                continue
            assert quoted(rec["n_genomes_with_both"]), (
                f"{pair}: carriers {rec['n_genomes_with_both']} not quoted")
            assert quoted(rec["n_resolvable"]), (
                f"{pair}: resolvable {rec['n_resolvable']} not quoted")


def test_unresolved_pairs_are_never_called_separated():
    nb = jload("results/genomic_neighbourhood/neighbourhood_analysis.json")
    assert nb["criteria"]["neighbourhood_bp"] == 20_000
    assert nb["criteria"]["contig_edge_bp"] == 5_000
    assert re.search(r"unresolved", PROSE, re.I)
    assert re.search(
        r"unresolved[^.]{0,200}(never counted|not counted|rather than)",
        PROSE, re.I | re.S), (
        "the documentation must state that unresolved pairs are not treated "
        "as evidence of separation")


def test_srf_spacing_is_quoted_correctly():
    nb = jload("results/genomic_neighbourhood/neighbourhood_analysis.json")
    srf = nb["pairwise_linkage"]["srf_cluster"]
    for pair, rec in srf.items():
        med = rec["intergenic_distance_bp_same_contig"]["median"]
        assert quoted(int(med)), f"{pair}: median spacing {med} is not quoted"
        assert quoted(rec["n_resolvable"])


# --------------------------------------------------------------------------
# class C beta-lactamases
# --------------------------------------------------------------------------
def test_acquired_class_c_prevalence_is_quoted_correctly():
    ampc = jload("results/ampc/copy_number_resolution.json")
    blob = json.dumps(ampc)
    assert re.search(r"GCF_014323445\.1", blob), (
        "the duplicated-contig resolution must name the assembly")
    assert quoted("GCF_014323445.1", PROSE), (
        "the assembly carrying the duplicated contig pair is not named in the "
        "documentation")
    assert re.search(r"4\.1 ?%", PROSE), (
        "the acquired class C prevalence is not quoted")
    assert re.search(r"class C(?![^.]{0,80}extended-spectrum)", PROSE), (
        "class C enzymes must be named as such")
    assert re.search(
        r"class C[^.]{0,200}not[^.]{0,80}extended-spectrum|"
        r"extended-spectrum[^.]{0,120}class A", PROSE, re.I | re.S), (
        "the documentation must distinguish class C enzymes from ESBLs")


# --------------------------------------------------------------------------
# phylogeny
# --------------------------------------------------------------------------
def test_phylogeny_figures_are_quoted_correctly():
    pb = jload("results/phylogeny/phylogeny_build.json")
    sel, aln, tree = pb["locus_selection"], pb["alignment"], pb["tree"]
    for value in (sel["n_loci_kept"], sel["n_candidate_loci"],
                  aln["supermatrix_length_aa"], aln["variable_sites"]):
        assert quoted(value), f"phylogeny figure {value} is not quoted"
    assert quoted(f"{tree['support_ge_0.95_pct']:.1f}")
    assert quoted(f"{tree['support_ge_0.70_pct']:.1f}")
    rf = pb["robustness"]["half_loci_replicate_vs_full"]["normalised_rf"]
    assert quoted(f"{rf:.3f}"), f"the half-loci RF {rf} is not quoted"


def test_branch_length_units_are_stated_wherever_the_tree_is_described():
    pb = jload("results/phylogeny/phylogeny_build.json")
    assert "variable" in pb["tree"]["branch_length_caveat"].lower()
    assert re.search(r"per variable site", PROSE), (
        "the documentation must state the branch-length units")


# --------------------------------------------------------------------------
# claims the documentation must not make
# --------------------------------------------------------------------------
@pytest.mark.parametrize("pattern,why", [
    (r"\bproves?\b", "nothing here proves anything"),
    (r"\bcauses?\s+(?:the\s+)?(?:expression|adhesion|motility)\b",
     "no causal claim is supported"),
    (r"functional CDI system[s]? (?:are|is) present in \d",
     "functional CDI prevalence is not estimable"),
    (r"flagellin is absent", "flagellin is detected in every genome"),
    (r"\bESBL\b[^.]{0,60}\bAmpC\b", "class C enzymes are not ESBLs"),
    (r"co-?transcri(bed|ption)(?![^.]{0,90}not "
     r"(?:been )?(?:tested|claimed))",
     "co-transcription was not tested"),
])
def test_documentation_avoids_unsupported_claims(pattern, why):
    hit = re.search(pattern, PROSE, re.I)
    assert not hit, f"{why}: found {hit.group(0)!r}"


def test_the_mmseqs_limitation_is_disclosed():
    assert re.search(r"MMseqs2[^.]{0,200}not recorded", PROSE, re.I | re.S), (
        "the unrecorded MMseqs2 build must be disclosed")
    assert re.search(r"99\.50 ?%", PROSE), (
        "the bound on the clustering-membership consequence must be quoted")
    # every mention of exact reproduction must be a denial of it
    for m in re.finditer(r"exact(?:ly)? reproduc\w+ of the "
                         r"(?:primary|original)\s+clustering", PROSE, re.I):
        lead = PROSE[max(0, m.start() - 60):m.start()].lower()
        assert re.search(r"\bno claim\b|\bnot\b|\bnever\b", lead), (
            "exact reproduction of the clustering is asserted rather than "
            f"denied: ...{PROSE[max(0, m.start() - 60):m.end()]}")


def test_no_doi_or_accession_is_invented():
    assert not re.search(r"10\.5281/zenodo\.\d+", PROSE), (
        "a Zenodo DOI appears but none has been minted")
    assert not re.search(r"\bPRJNA\d+|\bSRR\d+|\bSAMN\d+", PROSE), (
        "a sequencing accession appears, but no sequencing was performed")
    assert re.search(r"(no archived snapshot|has \*\*not\*\* yet been created|"
                     r"not yet been created|none minted)", PROSE, re.I), (
        "the absence of an archived snapshot must be stated")
