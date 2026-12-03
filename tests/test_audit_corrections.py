#!/usr/bin/env python3
"""Checks added by the pre-release audit.

Each test here corresponds to a defect the audit found. They exist so that
the correction cannot silently regress: a failure means the repository has
drifted back towards a claim the data do not support, or that code and data
have fallen out of step again.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def read(*rels):
    return "\n".join((ROOT / r).read_text(encoding="utf-8") for r in rels)


# CHANGELOG.md is excluded from the banned-phrase scans below: a changelog
# has to quote superseded wording in order to record that it was changed. Its
# quotations are checked separately by
# test_changelog_only_quotes_the_superseded_wording.
PROSE_FILES = [p.as_posix() for p in
               sorted(list(ROOT.glob("*.md")) + list(ROOT.glob("docs/*.md"))
                      + list(ROOT.glob("workflow/*.md"))
                      + list(ROOT.glob("*/README.md")))
               if p.name != "CHANGELOG.md"]
PROSE = "\n".join(Path(p).read_text(encoding="utf-8") for p in PROSE_FILES)


# =======================================================================
# 1. the srfABC locus
# =======================================================================
def test_srf_counts_are_what_the_loci_table_says():
    """146 carry srfA and srfC; 144 of those carry an intact srfB."""
    rows = list(csv.DictReader(
        (ROOT / "tables/supplementary/S13_neighbourhood_gene_loci.csv")
        .open(encoding="utf-8")))
    sets = {}
    for r in rows:
        if r["target"].startswith("Srf"):
            sets.setdefault(r["target"], set()).add(r["genome"])
    a, b, c = sets["SrfA"], sets["SrfB"], sets["SrfC"]
    assert len(a) == len(c) == 146
    assert len(b) == 144
    assert len(a & c) == 146
    assert len(a & b & c) == 144
    assert len((a & c) - b) == 2, "exactly two carriers lack an srfB call"


def test_srf_distances_recompute_from_the_coordinates():
    """The reported medians are the edge-to-edge gaps, clamped at zero."""
    import statistics
    rows = list(csv.DictReader(
        (ROOT / "tables/supplementary/S13_neighbourhood_gene_loci.csv")
        .open(encoding="utf-8")))
    by: dict[str, dict[str, list]] = {}
    for r in rows:
        if r["target"].startswith("Srf"):
            by.setdefault(r["genome"], {}).setdefault(r["target"], []).append(r)

    def gap(x, y):
        return max(int(y["start"]) - int(x["stop"]),
                   int(x["start"]) - int(y["stop"]), 0)

    expected = {("SrfA", "SrfB"): 5, ("SrfB", "SrfC"): 0, ("SrfA", "SrfC"): 2983}
    for (g1, g2), want in expected.items():
        gaps = []
        for t in by.values():
            if g1 in t and g2 in t:
                best = min((gap(x, y) for x in t[g1] for y in t[g2]
                            if x["contig"] == y["contig"]), default=None)
                if best is not None:
                    gaps.append(best)
        assert statistics.median(gaps) == want, (
            f"{g1} x {g2}: median {statistics.median(gaps)}, expected {want}")


def test_the_srf_locus_is_not_called_complete_in_all_146():
    """The 146/144 distinction must be explicit and unqualified claims absent."""
    for banned in ("invariantly contiguous", "contiguous in all 146",
                   "complete srfABC locus in all 146",
                   "complete, contiguous srfABC"):
        assert banned.lower() not in PROSE.lower(), (
            f"the prose claims {banned!r}, which overstates the result")
    assert re.search(r"146[^.]{0,400}144", PROSE, re.S), (
        "the documentation must state the 146 versus 144 distinction")


def test_the_pseudogene_explanation_is_recorded():
    """The two exceptions carry an annotated pseudogene, and the docs say so."""
    assert "pseudogene" in PROSE.lower(), (
        "the srfB pseudogene finding must be documented")
    for acc in ("GCF_004801595.1", "GCF_018595775.1"):
        assert acc in PROSE, f"{acc} must be named as one of the two exceptions"
    assert "use_pseudo" in PROSE, (
        "the documentation must state why pseudogenes are absent from the "
        "pan-genome")


def test_the_distance_definition_is_documented():
    assert re.search(r"edge-to-edge", PROSE, re.I), (
        "how the intergenic distances were measured must be stated")
    assert re.search(r"clamped at zero|clamped at 0", PROSE, re.I)


# =======================================================================
# 2. the six analytical schemes are not independent
# =======================================================================
def test_the_schemes_are_not_called_independent():
    bad = re.findall(r"six independent (?:definitions|schemes|calls|"
                     r"frameworks|measurements)", PROSE, re.I)
    assert not bad, f"the schemes are described as independent: {bad}"


def test_changelog_only_quotes_the_superseded_wording():
    """The old phrasing may appear in the changelog, but only as a quotation."""
    log = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    found = 0
    for m in re.finditer(r"six independent (?:definitions|schemes|calls)",
                         log, re.I):
        found += 1
        window = log[max(0, m.start() - 140):m.end() + 180]
        assert any(w in window for w in ("became", "replaced", "corrected")), (
            "the changelog uses the superseded phrasing outside a quotation "
            f"describing its correction: ...{window}...")
    assert found, (
        "the changelog should record that the independence wording was "
        "corrected")


def test_the_non_independence_is_stated_explicitly():
    assert re.search(r"not statistically independent", PROSE, re.I), (
        "the documentation must state that the six frameworks are not "
        "statistically independent")
    assert re.search(r"sensitivity", PROSE, re.I)


def test_configuration_does_not_claim_independence():
    cfg = (ROOT / "config/analysis_parameters.yaml").read_text(encoding="utf-8")
    assert "six independent" not in cfg.lower()
    assert "not statistically independent" in cfg.lower()


# =======================================================================
# 3. CITATION.cff
# =======================================================================
def test_citation_validates_against_the_cff_schema():
    """authors is required by CFF 1.2.0 and cannot be omitted."""
    yaml = pytest.importorskip("yaml")
    jsonschema = pytest.importorskip("jsonschema")
    try:
        import importlib.resources as res
        import cffconvert  # noqa: F401
        schema_path = next(x for x in res.files("cffconvert").rglob("schema.json"))
    except Exception:
        pytest.skip("cffconvert is not installed, so the schema is unavailable")
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    doc = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    errs = sorted(jsonschema.Draft7Validator(schema).iter_errors(doc),
                  key=lambda e: list(e.path))
    assert not errs, "; ".join(f"{list(e.path)}: {e.message}" for e in errs[:4])
    # the schema requires it, so confirm our understanding has not drifted
    assert "authors" in schema["required"]
    assert schema["properties"]["authors"]["minItems"] == 1


def test_citation_authorship_is_confirmed_not_provisional():
    """Authorship was confirmed, so the provisional marking must be gone.

    This replaces the earlier check that forbade any personal name. It is
    the stricter of the two: it requires the confirmed list to be present
    and complete, and the provisional language to be absent.
    """
    yaml = pytest.importorskip("yaml")
    raw = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert "PROVISIONAL" not in raw, (
        "authorship is confirmed, so the provisional marking must be removed")
    assert "must be confirmed" not in raw and "placeholder" not in raw.lower(), (
        "placeholder language remains in CITATION.cff")
    doc = yaml.safe_load(raw)
    assert len(doc["authors"]) == 3
    for a in doc["authors"]:
        assert a.get("given-names") and a.get("family-names"), (
            "every confirmed author needs given-names and family-names")
        assert a.get("affiliation"), (
            "every confirmed author needs an affiliation")
    assert "doi" not in doc, "no DOI has been minted, so none may be asserted"


def test_authorship_is_consistent_between_citation_and_readme():
    """The README citation block must name the same authors as CITATION.cff."""
    yaml = pytest.importorskip("yaml")
    doc = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    for a in doc["authors"]:
        full = f"{a['given-names']} {a['family-names']}"
        assert full in readme, f"{full} is not named in README.md"
        assert a["affiliation"] in readme, (
            f"the affiliation {a['affiliation']!r} is not in README.md")
    # the inline citation uses the family-name initial form
    assert "Manzoor U, Khalid A, Medvedeva YA" in readme, (
        "the README citation string must list all three authors in order")


# =======================================================================
# 4. code and data must stay in step
# =======================================================================
def test_jaccard_row_labels_agree_across_code_and_data():
    """Stage 11 writes the label; the figure script selects on it."""
    s16 = list(csv.DictReader(
        (ROOT / "tables/supplementary/S16_jaccard_summary.csv")
        .open(encoding="utf-8")))
    col = next(iter(s16[0]))
    labels = {r[col] for r in s16}

    fig = (ROOT / "scripts/visualisation/16_make_figures.py").read_text(
        encoding="utf-8")
    want = re.search(r"want = \[(.*?)\]", fig, re.S)
    assert want, "the figure script's row selector was not found"
    wanted = set(re.findall(r'"([^"]+)"', want.group(1)))
    missing = wanted - labels
    assert not missing, (
        f"the figure script selects Jaccard rows that S16 does not carry: "
        f"{sorted(missing)}")

    stage11 = (ROOT / "scripts/statistics/11_accessory_structure.py").read_text(
        encoding="utf-8")
    produced = set(re.findall(r'jac_summary\([^,]+,\s*\n?\s*"([^"]+)"', stage11))
    produced |= set(re.findall(r'jac_summary\([^,]+,\s*"([^"]+)"', stage11))
    panel = {p for p in produced if "panel" in p and "variable" not in p}
    assert panel <= labels, (
        f"stage 11 would write a label S16 does not have: "
        f"{sorted(panel - labels)}")


def test_validation_scripts_read_committed_matrices_not_working_data():
    """V3's denominator reconciliation must not need the working data dir."""
    v3 = (ROOT / "scripts/validation/V3_cross_analysis_reconciliation.py"
          ).read_text(encoding="utf-8")
    bad = re.findall(r"INT / (?:f\b|SCHEME_FILES)", v3)
    assert not bad, (
        "V3 reads a presence matrix from the working data directory; the "
        "matrices are committed in data/processed")


# =======================================================================
# 5. reproducibility must be claimed only as measured
# =======================================================================
def test_reproducibility_claims_are_qualified():
    wf = (ROOT / "workflow/README.md").read_text(encoding="utf-8")
    assert "| 9 | **Yes**" not in wf, (
        "stage 9 does not run from committed files alone")
    assert re.search(r"09_marker_association_tests\.py.{0,120}exited",
                     wf, re.S), (
        "the workflow page must record that stage 9 exits without the "
        "baseline Fisher table")
    figs = (ROOT / "figures/README.md").read_text(encoding="utf-8")
    assert "eight of the ten" in figs.lower(), (
        "the measured figure reproducibility must be stated")
    assert "reads only committed files, so it runs without the genome data" \
        not in figs, "the unqualified figure claim must be gone"


def test_no_claim_of_full_end_to_end_reproducibility():
    for pattern in (r"fully reproducible end[- ]to[- ]end",
                    r"complete end[- ]to[- ]end reproducib",
                    r"reproduces the entire (?:analysis|workflow)"):
        hit = re.search(pattern, PROSE, re.I)
        assert not hit, f"unsupported reproducibility claim: {hit.group(0)!r}"


def test_bootstrap_resolution_floor_is_disclosed():
    assert re.search(r"0\.099", PROSE), (
        "the Bonferroni-corrected bootstrap floor must be quoted")
    assert re.search(r"(resolution (limit|floor)|cannot (fall below|reach))",
                     PROSE, re.I), (
        "the documentation must explain that the corrected bootstrap p-value "
        "could not have reached 0.05 for any pair")


# =======================================================================
# 6. the reference panel composition
# =======================================================================
def test_type_strain_counts_are_attributed_correctly():
    rows = list(csv.DictReader(
        (ROOT / "data/reference/ani_reference_genomes.tsv").open(encoding="utf-8"),
        delimiter="\t"))
    ent = [r for r in rows if r["role"] == "Enterobacter reference"]
    out = [r for r in rows if r["role"] == "outgroup"]
    is_type = lambda rs: sum(1 for r in rs if r["is_type"].strip().lower() == "true")
    assert len(rows) == 18 and len(ent) == 16 and len(out) == 2
    assert is_type(rows) == 14 and is_type(ent) == 12 and is_type(out) == 2
    # the prose must not attribute the 18-genome count to the 16 references
    bad = re.search(r"16 \*?Enterobacter\*?[^.]{0,120}14 of (?:them|the 18)",
                    PROSE, re.S)
    assert not bad, (
        "14 type strains is the count across all 18 references, not across "
        "the 16 Enterobacter genomes, of which 12 are type strains")
