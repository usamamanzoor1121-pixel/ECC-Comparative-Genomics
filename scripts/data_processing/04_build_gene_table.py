#!/usr/bin/env python3
"""Stage 4 - build the gene-level table that every downstream analysis reads.

Panel mapping, domain validation, neighbourhood analysis and the phylogeny
are all derived from one table joining, for all 692,602 coding sequences of
the 148 analysed genomes:

    gene_id | genome | contig | contig_len | start | stop | strand | position
            | product | protein_name | gene_type | is_fragment | family_id

The source is the PPanGGOLiN pangenome.h5 itself - exactly the annotation
and the clustering that the pan-genome analysis used - rather than a
re-parse of the GFF3 files, which could silently diverge from it. A
cross-check against the GFF3 files is performed on a random sample of genes.

A family-level annotation table is also written, one row per gene family,
carrying its partition, size, genome prevalence and the distinct NCBI
product strings its members hold. That table is what makes it possible to
judge whether an annotation keyword identifies one orthologous family or
many.

Inputs (read-only):
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/pangenome.h5
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/exports/
      partitions/{persistent,shell,cloud}.txt
  $ECC_DATA_ROOT/GFF3_215/*.gff.gz                (verification sample only)
Outputs:
  $ECC_DATA_ROOT/intermediate/gene_table.csv.gz
  $ECC_DATA_ROOT/intermediate/family_annotation.csv.gz
  results/marker_distribution/gene_table_build.json
"""
from __future__ import annotations

import gzip
import json
import random
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tables

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, result                             # noqa: E402

H5 = DATA / "output/pangenome/ppanggolin_148_results/pangenome.h5"
PARTS = DATA / "output/pangenome/ppanggolin_148_results/exports/partitions"
GFF_DIR = DATA / "GFF3_215"
INT = DATA / "intermediate"
INT.mkdir(parents=True, exist_ok=True)

SEED = 42


def dec(arr) -> np.ndarray:
    """bytes column -> python str column."""
    return np.array([x.decode("utf-8", "replace") if isinstance(x, bytes) else x
                     for x in arr], dtype=object)


def main() -> None:
    if not H5.exists():
        raise SystemExit(f"FATAL: missing {H5}")
    h = tables.open_file(str(H5), "r")
    try:
        print("[04] reading contigs ...")
        c = h.get_node("/annotations/contigs")[:]
        contigs = pd.DataFrame({
            "contig_id": c["ID"].astype(np.int64),
            "genome": dec(c["genome"]),
            "contig": dec(c["name"]),
            "contig_len": c["length"].astype(np.int64),
            "contig_is_circular": c["is_circular"].astype(bool),
        })

        print("[04] reading genedata ...")
        gd = h.get_node("/annotations/genedata")[:]
        genedata = pd.DataFrame({
            "genedata_id": gd["genedata_id"].astype(np.int64),
            "gene_type": dec(gd["gene_type"]),
            "protein_name": dec(gd["name"]),
            "position": gd["position"].astype(np.int64),
            "product": dec(gd["product"]),
            "start": gd["start"].astype(np.int64),
            "stop": gd["stop"].astype(np.int64),
            "strand": dec(gd["strand"]),
        })
        del gd

        print("[04] reading genes ...")
        g = h.get_node("/annotations/genes")[:]
        genes = pd.DataFrame({
            "gene_id": dec(g["ID"]),
            "contig_id": g["contig"].astype(np.int64),
            "genedata_id": g["genedata_id"].astype(np.int64),
            "is_fragment": g["is_fragment"].astype(bool),
        })
        del g

        print("[04] reading gene -> family map ...")
        gf = h.get_node("/geneFamilies")[:]
        fam = pd.DataFrame({"gene_id": dec(gf["gene"]),
                            "family_id": dec(gf["geneFam"])})
        del gf

        print("[04] reading family representative proteins ...")
        fi = h.get_node("/geneFamiliesInfo")[:]
        faminfo = pd.DataFrame({
            "family_id": dec(fi["name"]),
            "h5_partition": dec(fi["partition"]),
            "representative_protein": dec(fi["protein"]),
        })
        del fi
    finally:
        h.close()

    print("[04] joining ...")
    gt = (genes.merge(genedata, on="genedata_id", how="left")
                .merge(contigs, on="contig_id", how="left")
                .merge(fam, on="gene_id", how="left"))
    gt["length_bp"] = gt.stop - gt.start
    assert gt.family_id.notna().all(), "genes without a family assignment"
    assert gt.genome.notna().all(), "genes without a genome assignment"

    # partition labels from the exported flat files (authoritative for the
    # reported persistent/shell/cloud counts)
    part_of: dict[str, str] = {}
    for name in ("persistent", "shell", "cloud"):
        p = PARTS / f"{name}.txt"
        for ln in p.read_text().splitlines():
            ln = ln.strip()
            if ln:
                part_of[ln.split()[0]] = name
    gt["partition"] = gt.family_id.map(part_of)

    cols = ["gene_id", "genome", "contig", "contig_len", "contig_is_circular",
            "start", "stop", "strand", "position", "length_bp", "gene_type",
            "protein_name", "product", "is_fragment", "family_id", "partition"]
    gt = gt[cols].sort_values(["genome", "contig", "start"]).reset_index(drop=True)
    out_gt = INT / "gene_table.csv.gz"
    gt.to_csv(out_gt, index=False, compression="gzip")
    print(f"[04] wrote {out_gt}  ({len(gt):,} rows)")

    # ---- family-level annotation table -----------------------------------
    print("[04] summarising families ...")
    grp = gt.groupby("family_id", sort=False)
    fa = pd.DataFrame({
        "n_genes": grp.size(),
        "n_genomes": grp.genome.nunique(),
        "n_fragmented_genes": grp.is_fragment.sum(),
        "median_length_bp": grp.length_bp.median(),
        "n_distinct_products": grp["product"].nunique(),
    }).reset_index()
    prods = (grp["product"].agg(lambda s: " | ".join(
        f"{p} (n={c})" for p, c in s.value_counts().head(6).items()))
        .rename("products_top6").reset_index())
    fa = fa.merge(prods, on="family_id", how="left")
    fa = fa.merge(faminfo, on="family_id", how="left")
    fa["partition"] = fa.family_id.map(part_of)
    fa["prevalence_pct"] = (100 * fa.n_genomes / gt.genome.nunique()).round(2)
    fa["mean_copies_per_carrier"] = (fa.n_genes / fa.n_genomes).round(3)
    fa = fa.sort_values(["n_genomes", "n_genes"], ascending=False)
    out_fa = INT / "family_annotation.csv.gz"
    fa.to_csv(out_fa, index=False, compression="gzip")
    print(f"[04] wrote {out_fa}  ({len(fa):,} families)")

    # ---- verification against the source GFF3 files ---------------------
    print("[04] verifying a random sample against the GFF3 files ...")
    rng = random.Random(SEED)
    sample_genomes = rng.sample(sorted(gt.genome.unique()), 6)
    locus_re = re.compile(r"locus_tag=([^;]+)")
    product_re = re.compile(r"product=([^;\n]+)")
    checked = mismatch_prod = mismatch_coord = missing = 0
    examples = []
    for gen in sample_genomes:
        path = GFF_DIR / f"{gen}_genomic.gff.gz"
        if not path.exists():
            continue
        gff: dict[str, tuple[str, int, int, str]] = {}
        with gzip.open(path, "rt", errors="replace") as fh:
            for line in fh:
                if "\tCDS\t" not in line:
                    continue
                f = line.split("\t")
                lm, pm = locus_re.search(line), product_re.search(line)
                if lm and pm:
                    gff[lm.group(1)] = (pm.group(1), int(f[3]), int(f[4]), f[6])
        sub = gt[gt.genome == gen]
        sub = sub[sub.gene_type == "CDS"]
        for row in sub.sample(min(300, len(sub)), random_state=SEED).itertuples():
            rec = gff.get(row.gene_id)
            if rec is None:
                missing += 1
                continue
            checked += 1
            if rec[0] != row.product:
                mismatch_prod += 1
                if len(examples) < 5:
                    examples.append({"gene": row.gene_id, "h5": row.product,
                                     "gff3": rec[0]})
            # verified empirically: PPanGGOLiN keeps the GFF3 1-based
            # inclusive start/stop and the strand unchanged
            if not (rec[1] == row.start and rec[2] == row.stop
                    and rec[3] == row.strand):
                mismatch_coord += 1
    print(f"[04] verified {checked} CDS: {mismatch_prod} product mismatches, "
          f"{mismatch_coord} coordinate mismatches, {missing} not found in GFF3")

    report = {
        "n_genes_total": int(len(gt)),
        "n_cds": int((gt.gene_type == "CDS").sum()),
        "n_rna": int((gt.gene_type != "CDS").sum()),
        "n_genomes": int(gt.genome.nunique()),
        "n_contigs": int(gt.contig.nunique()),
        "n_families": int(gt.family_id.nunique()),
        "n_fragmented_genes": int(gt.is_fragment.sum()),
        "genes_without_product": int((gt["product"].fillna("") == "").sum()),
        "n_hypothetical_protein_genes": int(
            (gt["product"].str.lower() == "hypothetical protein").sum()),
        "families_with_multiple_distinct_products": int(
            (fa.n_distinct_products > 1).sum()),
        "families_with_ge5_distinct_products": int(
            (fa.n_distinct_products >= 5).sum()),
        "h5_partition_vs_flatfile_agreement": int(
            (fa.h5_partition.replace({"P": "persistent", "C": "cloud",
                                      "S1": "shell"}) == fa.partition).sum()),
        "gff3_verification": {
            "genomes_sampled": sample_genomes,
            "cds_checked": checked,
            "product_mismatches": mismatch_prod,
            "coordinate_mismatches": mismatch_coord,
            "not_found_in_gff3": missing,
            "mismatch_examples": examples,
        },
    }
    (result("gene_table_build.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    main()
