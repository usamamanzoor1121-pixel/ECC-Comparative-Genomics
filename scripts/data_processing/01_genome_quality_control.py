#!/usr/bin/env python3
"""Stage 1 - define the genome dataset and describe its assembly quality.

Assembly statistics (total length, contig count, N50, longest contig) are
recomputed directly from the downloaded nucleotide FASTA files rather than
read from a stored summary, and the dataset is then reconciled through its
three selection stages: candidate pool -> quality-control pass -> NCBI
assembly-status screen -> the 148 genomes analysed.

Inputs (read-only):
  $ECC_DATA_ROOT/faa_files/*_genomic.fna                 assembly FASTA
  $ECC_DATA_ROOT/output/pangenome/genome_qc_table.json   stored QC summary
  $ECC_DATA_ROOT/output/pangenome/canonical_215_genomes.txt
  $ECC_DATA_ROOT/output/pangenome/canonical_FINAL.txt
  $ECC_DATA_ROOT/output/pangenome/suppressed_check.log   status screen
  $ECC_DATA_ROOT/GFF3_215/*.gff.gz                       annotations used
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/exports/
      genomes_statistics.tsv
Outputs:
  tables/supplementary/S1_genome_quality_control.csv
  results/taxonomy/dataset_reconciliation.json
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, result, table                      # noqa: E402

FNA_DIR = DATA / "faa_files"
GFF_DIR = DATA / "GFF3_215"
PG = DATA / "output/pangenome"

QC_MIN_N50 = 10_000
QC_MAX_CONTIGS = 500
QC_MIN_MB = 4.0
QC_MAX_MB = 7.0


def contig_lengths(path: Path) -> list[int]:
    """Lengths of every record in a (optionally gzipped) FASTA file."""
    opener = gzip.open if path.suffix == ".gz" else open
    lens: list[int] = []
    cur = 0
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    lens.append(cur)
                cur = 0
            else:
                cur += len(line.strip())
    if cur:
        lens.append(cur)
    return lens


def n50(lens: list[int]) -> int:
    tot = sum(lens)
    acc = 0
    for length in sorted(lens, reverse=True):
        acc += length
        if acc >= tot / 2:
            return length
    return 0


def read_list(path: Path) -> list[str]:
    return [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]


def main() -> None:
    # ---- 1. recompute assembly statistics from the FASTA files ------------
    recs = []
    for fna in sorted(FNA_DIR.glob("*_genomic.fna")):
        full_id = fna.name[:-4]                                # drop ".fna"
        lens = contig_lengths(fna)
        recs.append({
            "full_id": full_id,
            "assembly_accession": full_id.split("_ASM")[0] if "_ASM" in full_id
            else "_".join(full_id.split("_")[:2]),
            "n_contigs": len(lens),
            "genome_size_bp": sum(lens),
            "genome_size_mb": round(sum(lens) / 1e6, 4),
            "contig_n50": n50(lens),
            "longest_contig": max(lens) if lens else 0,
        })
    df = pd.DataFrame(recs)
    df["qc_pass_recomputed"] = (
        (df.contig_n50 >= QC_MIN_N50)
        & (df.n_contigs <= QC_MAX_CONTIGS)
        & (df.genome_size_mb >= QC_MIN_MB)
        & (df.genome_size_mb <= QC_MAX_MB)
    )
    print("[01] recomputed statistics for %d assemblies; QC pass = %d"
          % (len(df), int(df.qc_pass_recomputed.sum())))

    # ---- 2. compare with the stored QC table -----------------------------
    orig = pd.DataFrame(json.loads((PG / "genome_qc_table.json").read_text()))
    merged = df.merge(
        orig[["full_id", "n_contigs", "size_mb", "n50", "qc_pass"]],
        on="full_id", how="outer", suffixes=("", "_stored"))
    disagree = merged[merged.qc_pass_recomputed.fillna(False)
                      != merged.qc_pass.fillna(False)]
    print("[01] QC-verdict disagreements with stored table: %d" % len(disagree))
    if len(disagree):
        print(disagree[["full_id", "n_contigs", "contig_n50", "genome_size_mb",
                        "qc_pass_recomputed", "qc_pass"]].to_string(index=False))

    # ---- 3. NCBI assembly-status screen ----------------------------------
    # Log format: an accession line ("GCF_x status=suppressed") may be followed
    # by continuation lines ("assembly anomaly=unverified source organism")
    # that belong to the accession above them.
    status: dict[str, str] = {}
    anomaly: dict[str, str] = {}
    last_acc: str | None = None
    for line in (PG / "suppressed_check.log").read_text().splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        if parts[0].startswith("GCF_") or parts[0].startswith("GCA_"):
            last_acc = parts[0]
            for tok in parts[1:]:
                if tok.startswith("status="):
                    status[last_acc] = tok.split("=", 1)[1]
        elif "anomaly=" in line and last_acc is not None:
            anomaly[last_acc] = line.split("anomaly=", 1)[1].strip()
    short = merged.full_id.str.replace("_genomic", "", regex=False)
    merged["ncbi_status"] = short.map(status)
    merged["ncbi_anomaly"] = short.map(anomaly)

    # ---- 4. membership of the analysed sets ------------------------------
    set215 = set(read_list(PG / "canonical_215_genomes.txt"))
    set148 = set(read_list(PG / "canonical_FINAL.txt"))
    merged["in_post_qc_215"] = merged.full_id.isin(set215)
    merged["in_final_148"] = merged.full_id.isin(set148)

    # ---- 5. annotation availability --------------------------------------
    have_gff = {p.name.replace("_genomic.gff.gz", "")
                for p in GFF_DIR.glob("*.gff.gz")}
    merged["gff3_available"] = short.isin(have_gff)

    # ---- 6. PPanGGOLiN per-genome statistics -----------------------------
    gs_path = (DATA / "output/pangenome/ppanggolin_148_results/exports/"
               "genomes_statistics.tsv")
    merged["genome"] = short
    if gs_path.exists():
        gs = pd.read_csv(gs_path, sep="\t", comment="#")
        gs = gs.rename(columns={"Genome_name": "genome"})
        keep = ["genome", "Contigs", "Genes", "Families", "Persistent_families",
                "Shell_families", "Cloud_families", "Families_in_multicopy",
                "Completeness", "Contamination", "Fragmentation"]
        merged = merged.merge(gs[[c for c in keep if c in gs.columns]],
                              on="genome", how="left")

    cols = ["full_id", "assembly_accession", "genome_size_bp", "genome_size_mb",
            "n_contigs", "contig_n50", "longest_contig", "qc_pass_recomputed",
            "qc_pass", "ncbi_status", "ncbi_anomaly", "gff3_available",
            "in_post_qc_215", "in_final_148"]
    cols += [c for c in ("Contigs", "Genes", "Families", "Persistent_families",
                         "Shell_families", "Cloud_families",
                         "Families_in_multicopy", "Completeness",
                         "Contamination", "Fragmentation")
             if c in merged.columns]
    out = merged[cols].sort_values("full_id")
    out.to_csv(table("S1_genome_quality_control.csv"), index=False)
    print("[01] wrote %s" % (table("S1_genome_quality_control.csv")))

    fin = out[out.in_final_148]
    rec = {
        "candidate_assemblies_with_fasta": int(len(df)),
        "qc_pass_recomputed": int(df.qc_pass_recomputed.sum()),
        "qc_fail_recomputed": int((~df.qc_pass_recomputed).sum()),
        "qc_verdict_disagreements_vs_stored_table": int(len(disagree)),
        "post_qc_list_size": len(set215),
        "ncbi_status_counts": pd.Series(status).value_counts().to_dict(),
        "ncbi_anomaly_counts": pd.Series(anomaly).value_counts().to_dict(),
        "suppressed_within_post_qc_215": int(
            out[out.in_post_qc_215].ncbi_status.eq("suppressed").sum()),
        "final_analysed": len(set148),
        "final_with_gff3": int(fin.gff3_available.sum()),
        "final_genome_size_mb": {
            "min": float(fin.genome_size_mb.min()),
            "median": float(fin.genome_size_mb.median()),
            "max": float(fin.genome_size_mb.max()),
            "mean": round(float(fin.genome_size_mb.mean()), 4)},
        "final_n_contigs": {
            "min": int(fin.n_contigs.min()),
            "median": float(fin.n_contigs.median()),
            "max": int(fin.n_contigs.max())},
        "final_contig_n50": {
            "min": int(fin.contig_n50.min()),
            "median": float(fin.contig_n50.median()),
            "max": int(fin.contig_n50.max())},
        "final_single_contig_assemblies": int((fin.n_contigs == 1).sum()),
        "final_assemblies_over_100_contigs": int((fin.n_contigs > 100).sum()),
        "duplicate_assembly_accessions_in_final": sorted(
            fin.assembly_accession[fin.assembly_accession.duplicated()].tolist()),
    }
    if "Genes" in fin.columns:
        rec["final_genes_per_genome"] = {
            "min": int(fin.Genes.min()), "median": float(fin.Genes.median()),
            "max": int(fin.Genes.max()), "total": int(fin.Genes.sum())}
    (result("dataset_reconciliation.json")).write_text(
        json.dumps(rec, indent=2, default=str), encoding="utf-8")
    print(json.dumps(rec, indent=2, default=str))


if __name__ == "__main__":
    main()
