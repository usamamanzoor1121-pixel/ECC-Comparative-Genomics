#!/usr/bin/env python3
"""Stage 7 - genome-level domain presence from a full proteome scan.

Every protein of all 148 genomes is searched against the curated Pfam
profiles, and a genome is called positive for a domain if any of its
proteins carries it. This is calling scheme E, which depends on neither the
RefSeq product text nor the MMseqs2 clustering threshold, and it is
therefore the annotation-independent reference against which schemes A to D
are read. Its own limitation is profile availability and sensitivity, which
is reported per target.

Inputs (read-only):
  $ECC_DATA_ROOT/faa_files/*_protein.faa, *.pep           RefSeq proteomes
  $ECC_DATA_ROOT/intermediate/gene_table.csv.gz
  $ECC_DATA_ROOT/pfam/*.hmm                          (cached in stage 6)
  $ECC_DATA_ROOT/output/pangenome/canonical_FINAL.txt
Outputs:
  $ECC_DATA_ROOT/intermediate/protein_domain_hits.csv.gz
  data/processed/presence_matrix_scheme_E.csv
  tables/supplementary/S8_proteome_scan_coverage.csv
  tables/supplementary/S9_domain_copy_number_by_genome.csv
  results/marker_distribution/domain_presence.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pyhmmer

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result, table                # noqa: E402

FAA_DIR = DATA / "faa_files"
PFAM_DIR = DATA / "pfam"
GT = DATA / "intermediate/gene_table.csv.gz"
INT = DATA / "intermediate"
CANON = DATA / "output/pangenome/canonical_FINAL.txt"
INT.mkdir(parents=True, exist_ok=True)

E_FULL = 1e-5          # full-sequence E-value threshold
E_DOMAIN = 1e-5        # best-domain E-value threshold

# domain groups -> the biological entity they evidence
DOMAIN_GROUPS = {
    "Flagellin_domain": ["PF00669", "PF00700"],
    "TPS_domain": ["PF05860"],
    "Haemagglutinin_repeat_domain": ["PF05594", "PF13332", "PF04830"],
    "TPS_or_haemagglutinin_repeat": ["PF05860", "PF05594", "PF13332", "PF04830"],
    "CdiA_CT_domain": ["PF18451"],
    "TssG_domain": ["PF06996"],
    "SrfB_domain": ["PF07520"],
    "SrfA_domain": ["PF24296"],
    "Beta_lactamase_domain": ["PF00144"],
    "Fimbrial_domain": ["PF00419", "PF06321"],
}


def proteome_files(genome: str) -> list[Path]:
    """Every RefSeq protein FASTA that may hold this genome's proteins."""
    stem = genome
    short = genome.split("_ASM")[0]
    cands = [FAA_DIR / f"{stem}_protein.faa", FAA_DIR / f"{stem}.faa",
             FAA_DIR / f"{short}.pep", FAA_DIR / f"{short}_protein.faa"]
    return [p for p in cands if p.exists()]


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    acc = None
    buf: list[str] = []
    with path.open(errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(buf)
                acc = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


def main() -> None:
    hmm_files = sorted(PFAM_DIR.glob("PF*.hmm"))
    if not hmm_files:
        raise SystemExit(f"FATAL: no HMM in {PFAM_DIR}; run step 06 first")
    accs = [p.stem for p in hmm_files]
    print(f"[07] {len(accs)} Pfam profiles: {', '.join(accs)}")

    genomes = [ln.strip().replace("_genomic", "")
               for ln in CANON.read_text().splitlines() if ln.strip()]
    gt = pd.read_csv(GT, usecols=["gene_id", "genome", "protein_name",
                                  "product", "family_id"])
    prot_to_gene = dict(zip(gt.protein_name, gt.gene_id))

    alphabet = pyhmmer.easel.Alphabet.amino()
    hmms = []
    for p in hmm_files:
        with pyhmmer.plan7.HMMFile(str(p)) as hf:
            hmms.append(hf.read())

    rows = []
    coverage = []
    for i, gen in enumerate(genomes, 1):
        files = proteome_files(gen)
        seqs: dict[str, str] = {}
        for f in files:
            seqs.update(read_fasta(f))
        expected = set(gt.loc[gt.genome == gen, "protein_name"].dropna())
        coverage.append({
            "genome": gen,
            "proteome_files": ";".join(p.name for p in files),
            "n_proteins_in_fasta": len(seqs),
            "n_cds_in_pangenome": int((gt.genome == gen).sum()),
            "n_pangenome_proteins_found": len(expected & set(seqs)),
            "frac_found": round(len(expected & set(seqs))
                                / max(len(expected), 1), 4),
        })
        if not seqs:
            continue
        digital = []
        for acc, s in seqs.items():
            if not s:
                continue
            try:
                digital.append(pyhmmer.easel.TextSequence(
                    name=acc.encode(), sequence=s).digitize(alphabet))
            except Exception:
                continue
        for hmm, acc in zip(hmms, accs):
            for hits in pyhmmer.hmmsearch([hmm], digital, E=E_FULL):
                for hit in hits:
                    if hit.evalue > E_FULL:
                        continue
                    best = max(hit.domains, key=lambda d: d.score)
                    if best.i_evalue > E_DOMAIN:
                        continue
                    pname = (hit.name.decode() if isinstance(hit.name, bytes)
                             else hit.name)
                    rows.append({
                        "genome": gen, "pfam": acc, "protein_accession": pname,
                        "full_evalue": hit.evalue, "full_score": hit.score,
                        "best_domain_evalue": best.i_evalue,
                        "best_domain_score": best.score,
                        "n_domains": sum(1 for d in hit.domains
                                         if d.i_evalue < E_DOMAIN),
                        "protein_len": len(seqs[pname]),
                    })
        if i % 25 == 0 or i == len(genomes):
            print(f"[07] scanned {i}/{len(genomes)} proteomes, "
                  f"{len(rows):,} hits so far")

    hits = pd.DataFrame(rows)
    hits["locus_tag"] = hits.protein_accession.map(prot_to_gene)
    hits = hits.merge(gt[["gene_id", "product", "family_id"]]
                      .rename(columns={"gene_id": "locus_tag"}),
                      on="locus_tag", how="left")
    hits.to_csv(INT / "protein_domain_hits.csv.gz", index=False,
                compression="gzip")
    print(f"[07] wrote {INT / 'protein_domain_hits.csv.gz'} ({len(hits):,} hits)")

    cov = pd.DataFrame(coverage)
    cov.to_csv(table("S8_proteome_scan_coverage.csv"), index=False)

    # ---- scheme E matrix -------------------------------------------------
    E = pd.DataFrame(index=genomes)
    detail = {}
    for name, group in DOMAIN_GROUPS.items():
        sub = hits[hits.pfam.isin(group)]
        carriers = set(sub.genome.unique())
        E[name] = [1 if g in carriers else 0 for g in genomes]
        detail[name] = {
            "pfam_accessions": group,
            "n_genomes": int(len(carriers)),
            "prevalence_pct": round(100 * len(carriers) / len(genomes), 2),
            "n_proteins": int(len(sub)),
            "n_families": int(sub.family_id.nunique()),
            "median_copies_per_carrier": float(
                sub.groupby("genome").size().median()) if len(sub) else 0.0,
            "top_products": sub["product"].value_counts().head(8).to_dict(),
        }
    E.index.name = "strain"
    E.to_csv(PROC / "presence_matrix_scheme_E.csv")

    per_genome = (hits.groupby(["genome", "pfam"]).size().unstack(fill_value=0)
                      .reindex(genomes).fillna(0).astype(int))
    per_genome.to_csv(table("S9_domain_copy_number_by_genome.csv"))

    report = {
        "pfam_profiles": accs,
        "thresholds": {"full_evalue": E_FULL, "best_domain_evalue": E_DOMAIN},
        "proteome_coverage": {
            "genomes_with_a_proteome_file": int((cov.n_proteins_in_fasta > 0).sum()),
            "median_frac_pangenome_proteins_found": float(cov.frac_found.median()),
            "min_frac_pangenome_proteins_found": float(cov.frac_found.min()),
            "genomes_below_90pct_coverage": int((cov.frac_found < 0.90).sum()),
        },
        "domain_group_prevalence": detail,
        "per_pfam_genome_counts": {
            a: int((per_genome[a] > 0).sum()) for a in accs if a in per_genome},
    }
    (result("domain_presence.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items()
                      if k != "domain_group_prevalence"}, indent=2))
    print("\n--- scheme E prevalence ---")
    for k, v in detail.items():
        print(f"  {k:<32} {v['n_genomes']:>4}/{len(genomes)} "
              f"({v['prevalence_pct']:>6.2f}%)  families={v['n_families']}")


if __name__ == "__main__":
    main()
