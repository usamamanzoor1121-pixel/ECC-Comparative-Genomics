#!/usr/bin/env python3
"""Stage 6 - protein-domain validation of the gene families the panel uses.

A product keyword does not establish orthology. The families each target
maps onto are tested against curated Pfam profile HMMs and against
published CdiA sequence landmarks, so that a presence call can be justified
on protein-architecture evidence rather than on annotation text.

  1. Downloads the profile HMMs of a fixed, pre-specified list of Pfam
     families from the InterPro API and caches them. A profile that cannot
     be retrieved is reported as NOT_AVAILABLE and excluded from the
     conclusions rather than substituted.
  2. Extracts the representative protein of all 23,657 pan-genome gene
     families from pangenome.h5 and searches every profile against them.
  3. Repeats the search over every individual member protein of the families
     that matter for the panel, using the per-genome RefSeq protein FASTA,
     so that within-family architectural heterogeneity is visible.
  4. Scans CdiA candidates for the VENN / (Q/E)LYN-type motif that marks the
     CdiA-CT toxin boundary (Aoki et al. 2010; Ruhe et al. 2013; Willett
     et al. 2015) - reported as supporting evidence, never as a sole
     diagnostic criterion.

Inputs (read-only):
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/pangenome.h5
  $ECC_DATA_ROOT/intermediate/gene_table.csv.gz
  $ECC_DATA_ROOT/faa_files/*_protein.faa
Outputs:
  $ECC_DATA_ROOT/pfam/*.hmm                               (cached profiles)
  $ECC_DATA_ROOT/intermediate/family_representatives.faa
  tables/supplementary/S6_domain_validation_families.csv
  tables/supplementary/S7_focus_family_domain_profiles.csv
  tables/supplementary/CDI_family_validation.csv
  results/marker_distribution/domain_validation.json
"""
from __future__ import annotations

import gzip
import io
import json
import re
import urllib.request
import sys
from pathlib import Path

import pandas as pd
import pyhmmer
import tables

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, result, table                      # noqa: E402

H5 = DATA / "output/pangenome/ppanggolin_148_results/pangenome.h5"
GT = DATA / "intermediate/gene_table.csv.gz"
FAA_DIR = DATA / "faa_files"
PFAM_DIR = DATA / "pfam"
INT = DATA / "intermediate"
for _p in (PFAM_DIR, INT):
    _p.mkdir(parents=True, exist_ok=True)

# Pre-registered Pfam families, verified against the InterPro API before use.
PFAM = {
    # two-partner secretion / filamentous haemagglutinin / CDI architecture
    "PF05860": "TPS secretion domain",
    "PF05594": "Haemagglutinin repeat",
    "PF13332": "Hemagglutinin repeat",
    "PF04830": "Possible hemagglutinin (DUF637)",
    "PF12545": "Filamentous haemagglutinin family outer membrane protein",
    "PF18451": "Contact-dependent growth inhibition CdiA C-terminal domain",
    # motility
    "PF00669": "Bacterial flagellin N-terminal helical region",
    "PF00700": "Bacterial flagellin C-terminal helical region",
    # inter-bacterial competition
    "PF06996": "Type VI secretion, TssG",
    # putative surface factors
    "PF07520": "Virulence factor SrfB",
    "PF24296": "SrfA protein",
    # resistance and adhesion
    "PF00144": "Beta-lactamase",
    "PF06321": "Major fimbrial subunit protein (FimA)",
    "PF00419": "Fimbrial protein",
}

# families that the panel depends on, scanned member-by-member
FOCUS_FAMILIES = {
    "ABR32_RS12825": "ambiguous CDI-effector / hemagglutinin-repeat family",
    "SG72_RS04870": "family driving the single-cluster hemagglutinin call",
    "P698_RS23625": "sole family annotated as a CdiA toxin",
    "HV357_RS12330": "CDI toxin immunity protein family",
    "M8N56_RS06445": "CDI toxin immunity protein family",
    "DR74_RS25060": "CDI immunity protein family (not in the targeted panel)",
    "DR74_RS03450": "CdiI immunity protein family (not in the targeted panel)",
    "YA49_RS24100": "hemagglutinin-repeat cloud family",
    "CGQ17_RS18255": "family used as the structural flagellin call",
    "EC036_RS14540": "second most prevalent flagellin family",
    "ABR35_RS21140": "third flagellin family",
    "DR74_RS09400": "fourth flagellin family",
    "DR74_RS09860": "T6SS TssG family",
    "P698_RS0104865": "SrfA family",
    "P698_RS0104860": "SrfB family",
    "DR74_RS13555": "SrfC family",
    "L8P05_RS20430": "chromosomal class C beta-lactamase family",
    "DD600_RS24445": "acquired DHA-1 class C beta-lactamase family",
    "LGR88_RS25590": "acquired CMY-type class C beta-lactamase family",
    "DR74_RS19350": "type 1 fimbrial major subunit FimA family",
}

# CdiA-CT boundary motifs reported in the CDI literature
CDIA_MOTIFS = {
    "VENN": r"VENN",
    "ENN":  r"[VIL]ENN",
    "QLYN": r"[QE]LYN",
    "NxLYN": r"N.LYN",
}


def fetch_hmms() -> tuple[dict[str, str], dict[str, str]]:
    """Download and cache the Pfam HMMs; return {acc: path} and failures."""
    ok, failed = {}, {}
    for acc, name in PFAM.items():
        dest = PFAM_DIR / f"{acc}.hmm"
        if dest.exists() and dest.stat().st_size > 100:
            ok[acc] = str(dest)
            continue
        url = f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{acc}/?annotation=hmm"
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "ecc-comparative-genomics/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r:
                raw = r.read()
            if raw[:2] == b"\x1f\x8b":
                raw = gzip.decompress(raw)
            if b"HMMER3" not in raw[:200]:
                raise ValueError("response is not a HMMER3 profile")
            dest.write_bytes(raw)
            ok[acc] = str(dest)
            print(f"[06] fetched {acc} ({name})")
        except Exception as exc:
            failed[acc] = f"{type(exc).__name__}: {exc}"
            print(f"[06] FAILED {acc} ({name}): {exc}")
    return ok, failed


def write_representatives() -> tuple[Path, dict[str, str]]:
    """Family representative proteins from the HDF5 -> FASTA."""
    out = INT / "family_representatives.faa"
    seqs: dict[str, str] = {}
    h = tables.open_file(str(H5), "r")
    try:
        fi = h.get_node("/geneFamiliesInfo")[:]
    finally:
        h.close()
    with out.open("w") as fh:
        for row in fi:
            fam = row["name"].decode()
            prot = row["protein"].decode().rstrip("*")
            if not prot:
                continue
            seqs[fam] = prot
            fh.write(f">{fam}\n{prot}\n")
    print(f"[06] wrote {len(seqs):,} family representatives -> {out}")
    return out, seqs


def load_member_proteins(wanted: dict[str, set[str]]) -> dict[str, dict[str, str]]:
    """{family_id: {protein_acc: sequence}} for the focus families."""
    need = {p for s in wanted.values() for p in s}
    found: dict[str, str] = {}
    for faa in sorted(FAA_DIR.glob("*_protein.faa")):
        acc = None
        buf: list[str] = []
        with faa.open(errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    if acc in need and buf:
                        found[acc] = "".join(buf)
                    acc = line[1:].split()[0]
                    buf = []
                else:
                    buf.append(line.strip())
        if acc in need and buf:
            found[acc] = "".join(buf)
    out: dict[str, dict[str, str]] = {}
    for fam, prots in wanted.items():
        out[fam] = {p: found[p] for p in prots if p in found}
    return out


def hmmsearch(hmm_paths: dict[str, str], seqs: dict[str, str],
              alphabet) -> pd.DataFrame:
    """Search every HMM against every sequence; return best hit per pair."""
    digital = []
    for name, s in seqs.items():
        try:
            digital.append(
                pyhmmer.easel.TextSequence(
                    name=name.encode(), sequence=s).digitize(alphabet))
        except Exception:
            continue
    rows = []
    for acc, path in hmm_paths.items():
        with pyhmmer.plan7.HMMFile(path) as hf:
            hmm = hf.read()
        for hits in pyhmmer.hmmsearch([hmm], digital, E=1e-3):
            for hit in hits:
                best = max(hit.domains, key=lambda d: d.score)
                rows.append({
                    "pfam": acc,
                    "pfam_name": PFAM[acc],
                    "sequence": (hit.name.decode() if isinstance(hit.name, bytes) else hit.name),
                    "full_evalue": hit.evalue,
                    "full_score": hit.score,
                    "n_domains_reported": sum(1 for d in hit.domains
                                              if d.i_evalue < 1e-3),
                    "best_domain_evalue": best.i_evalue,
                    "best_domain_score": best.score,
                    "ali_from": best.alignment.target_from,
                    "ali_to": best.alignment.target_to,
                })
    cols = ["pfam", "pfam_name", "sequence", "full_evalue", "full_score",
            "n_domains_reported", "best_domain_evalue", "best_domain_score",
            "ali_from", "ali_to"]
    return pd.DataFrame(rows, columns=cols)


def main() -> None:
    hmm_paths, hmm_failed = fetch_hmms()
    if not hmm_paths:
        raise SystemExit("FATAL: no Pfam HMM could be retrieved; "
                         "domain validation cannot proceed")
    rep_path, reps = write_representatives()
    alphabet = pyhmmer.easel.Alphabet.amino()

    print("[06] searching HMMs against all family representatives ...")
    rep_hits = hmmsearch(hmm_paths, reps, alphabet)
    rep_hits = rep_hits.rename(columns={"sequence": "family_id"})
    print(f"[06] {len(rep_hits):,} representative-level domain hits")

    gt = pd.read_csv(GT, usecols=["gene_id", "genome", "product", "family_id",
                                  "protein_name", "partition"])
    fam_meta = (gt.groupby("family_id")
                  .agg(n_genes=("gene_id", "size"),
                       n_genomes=("genome", "nunique"),
                       partition=("partition", "first"),
                       dominant_product=("product",
                                         lambda s: s.value_counts().index[0]),
                       n_distinct_products=("product", "nunique"))
                  .reset_index())

    # ---- family-level domain table ---------------------------------------
    wide = (rep_hits.pivot_table(index="family_id", columns="pfam",
                                 values="best_domain_score", aggfunc="max")
                    .reset_index())
    dom = fam_meta.merge(wide, on="family_id", how="left")
    dom["domains_detected"] = dom[[c for c in dom.columns if c.startswith("PF")]] \
        .notna().apply(lambda r: ";".join(sorted(r.index[r])), axis=1)
    dom.sort_values("n_genomes", ascending=False).to_csv(
        table("S6_domain_validation_families.csv"), index=False)
    print(f"[06] wrote {table('S6_domain_validation_families.csv')}")

    # ---- member-level scan of the focus families -------------------------
    print("[06] member-level scan of the focus families ...")
    wanted = {}
    for fam in FOCUS_FAMILIES:
        sub = gt[gt.family_id == fam]
        wanted[fam] = set(sub.protein_name.dropna().unique())
    members = load_member_proteins(wanted)

    focus_rows = []
    cdi_rows = []
    for fam, note in FOCUS_FAMILIES.items():
        sub = gt[gt.family_id == fam]
        seqs = members.get(fam, {})
        if not seqs:
            focus_rows.append({"family_id": fam, "role": note,
                               "status": "NO_MEMBER_PROTEIN_SEQUENCE_FOUND"})
            continue
        hits = hmmsearch(hmm_paths, seqs, alphabet)
        lens = {k: len(v) for k, v in seqs.items()}
        rep_dom = rep_hits[rep_hits.family_id == fam]
        row = {
            "family_id": fam,
            "role": note,
            "partition": sub.partition.iloc[0],
            "n_genes": int(len(sub)),
            "n_genomes": int(sub.genome.nunique()),
            "prevalence_pct": round(100 * sub.genome.nunique()
                                    / gt.genome.nunique(), 2),
            "n_member_proteins_scanned": len(seqs),
            "protein_len_min": min(lens.values()),
            "protein_len_median": int(pd.Series(lens).median()),
            "protein_len_max": max(lens.values()),
            "n_distinct_products": int(sub["product"].nunique()),
            "products": " | ".join(
                f"{p} (n={c})" for p, c in sub["product"].value_counts().items()),
            "representative_domains":
                ";".join(sorted(rep_dom.pfam.unique())) or "none",
        }
        for acc in hmm_paths:
            h = hits[hits.pfam == acc]
            row[f"{acc}_members_with_hit"] = int(h.sequence.nunique())
            row[f"{acc}_frac_members"] = round(
                h.sequence.nunique() / len(seqs), 3)
        # CdiA-CT boundary motifs
        motif_counts = {m: 0 for m in CDIA_MOTIFS}
        for s in seqs.values():
            for m, pat in CDIA_MOTIFS.items():
                if re.search(pat, s):
                    motif_counts[m] += 1
        for m, c in motif_counts.items():
            row[f"motif_{m}_n_members"] = c
        focus_rows.append(row)

        # per-member detail for the CDI / hemagglutinin question
        if acc_is_cdi_relevant(fam):
            for prot, seq in sorted(seqs.items()):
                g = sub[sub.protein_name == prot]
                h = hits[hits.sequence == prot]
                cdi_rows.append({
                    "family_id": fam,
                    "role": note,
                    "protein_accession": prot,
                    "genome": g.genome.iloc[0] if len(g) else "",
                    "locus_tag": g.gene_id.iloc[0] if len(g) else "",
                    "product": g["product"].iloc[0] if len(g) else "",
                    "protein_length_aa": len(seq),
                    "pfam_domains_detected": ";".join(
                        f"{r.pfam}({r.best_domain_score:.1f})"
                        for r in h.itertuples()) or "none",
                    "has_TPS_PF05860": bool((h.pfam == "PF05860").any()),
                    "has_CdiA_CT_PF18451": bool((h.pfam == "PF18451").any()),
                    "has_haemagg_repeat": bool(
                        h.pfam.isin(["PF05594", "PF13332", "PF04830"]).any()),
                    "VENN_motif": bool(re.search(CDIA_MOTIFS["VENN"], seq)),
                    "VIL_ENN_motif": bool(re.search(CDIA_MOTIFS["ENN"], seq)),
                    "QLYN_motif": bool(re.search(CDIA_MOTIFS["QLYN"], seq)),
                })

    focus = pd.DataFrame(focus_rows)
    focus.to_csv(table("S7_focus_family_domain_profiles.csv"), index=False)
    cdi = pd.DataFrame(cdi_rows)
    cdi.to_csv(table("CDI_family_validation.csv"), index=False)
    print(f"[06] wrote {table('S7_focus_family_domain_profiles.csv')}")
    print(f"[06] wrote {table('CDI_family_validation.csv')}  ({len(cdi)} proteins)")

    report = {
        "pfam_hmms_used": {a: PFAM[a] for a in hmm_paths},
        "pfam_hmms_unavailable": hmm_failed,
        "n_family_representatives_scanned": len(reps),
        "n_representative_domain_hits": int(len(rep_hits)),
        "families_with_TPS_domain_PF05860": int(
            rep_hits[rep_hits.pfam == "PF05860"].family_id.nunique()),
        "families_with_haemagglutinin_repeat": int(
            rep_hits[rep_hits.pfam.isin(["PF05594", "PF13332", "PF04830"])]
            .family_id.nunique()),
        "families_with_CdiA_CT_PF18451": int(
            rep_hits[rep_hits.pfam == "PF18451"].family_id.nunique()),
        "families_with_flagellin_domains": int(
            rep_hits[rep_hits.pfam.isin(["PF00669", "PF00700"])]
            .family_id.nunique()),
        "families_with_TssG_PF06996": int(
            rep_hits[rep_hits.pfam == "PF06996"].family_id.nunique()),
        "families_with_betalactamase_PF00144": int(
            rep_hits[rep_hits.pfam == "PF00144"].family_id.nunique()),
        "focus_family_summary": focus.to_dict("records"),
        "cdi_motif_caveat": ("the VENN / (Q/E)LYN motif marks the CdiA-CT "
                             "boundary in characterised CdiA proteins but is "
                             "neither necessary nor sufficient; it is reported "
                             "as supporting evidence only"),
    }
    (result("domain_validation.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(f"[06] wrote {result('domain_validation.json')}")


def acc_is_cdi_relevant(fam: str) -> bool:
    return fam in {"ABR32_RS12825", "SG72_RS04870", "P698_RS23625",
                   "HV357_RS12330", "M8N56_RS06445", "DR74_RS25060",
                   "DR74_RS03450", "YA49_RS24100"}


if __name__ == "__main__":
    main()
