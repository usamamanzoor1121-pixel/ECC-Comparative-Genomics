#!/usr/bin/env python3
"""Stage 2 - summarise the pan-genome partition and the dataset's annotation.

(a) Extracts the NCBI source organism and taxon id of every analysed genome
    from its GFF3 annotation, giving the label composition of the dataset as
    deposited; genome-based assignment is done in stage 21.
(b) Derives the persistent / shell / cloud family counts from the exported
    partition files and from the pangenome.h5 metadata.
(c) Describes each partition by its observed genome-frequency distribution,
    so that "persistent" is not equated with a fixed occupancy threshold.

Inputs (read-only):
  $ECC_DATA_ROOT/GFF3_215/*.gff.gz
  $ECC_DATA_ROOT/output/pangenome/canonical_FINAL.txt
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/exports/
      partitions/*.txt
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/exports/
      gene_presence_absence.Rtab
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/pangenome.h5
Outputs:
  tables/supplementary/S2_dataset_taxonomy.csv
  results/pan_genome/pangenome_partition_summary.json
  data/processed/family_frequency.csv
"""
from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result, table                # noqa: E402

GFF_DIR = DATA / "GFF3_215"
PG = DATA / "output/pangenome/ppanggolin_148_results"
PARTS = PG / "exports/partitions"
RTAB = PG / "exports/gene_presence_absence.Rtab"
CANON = DATA / "output/pangenome/canonical_FINAL.txt"

# family counts the pan-genome run reported, re-derived and checked
# below
BASELINE = {"families": 23657, "persistent": 3958, "shell": 1738,
             "cloud": 17961, "genomes": 148}

STRAIN_RE = re.compile(r"strain=([^;\n]+)")
TAXON_RE = re.compile(r"Dbxref=taxon:(\d+)")


def genome_taxonomy(acc: str) -> dict:
    """Source organism, strain and taxon id from the first region line of a GFF3."""
    path = GFF_DIR / f"{acc}_genomic.gff.gz"
    out = {"genome": acc, "organism": None, "strain": None, "taxid": None,
           "annotation_source": None, "annotation_date": None}
    if not path.exists():
        out["organism"] = "GFF3_MISSING"
        return out
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#!annotation-source"):
                out["annotation_source"] = line.split(None, 1)[1].strip()
            elif line.startswith("#!annotation-date"):
                out["annotation_date"] = line.split(None, 1)[1].strip()
            elif "\tregion\t" in line:
                m = TAXON_RE.search(line)
                if m:
                    out["taxid"] = int(m.group(1))
                m = STRAIN_RE.search(line)
                if m:
                    out["strain"] = m.group(1)
                break
            elif not line.startswith("#"):
                break
    # The organism name lives in the FASTA deflines, not the GFF3.
    fna = DATA / "faa_files" / f"{acc}_genomic.fna"
    if fna.exists():
        with fna.open(errors="replace") as fh:
            head = fh.readline()
        desc = head[1:].strip().split(" ", 1)
        if len(desc) == 2:
            words = desc[1].split()
            # "Enterobacter hormaechei subsp. steigerwaltii strain X ..."
            take = []
            for w in words:
                take.append(w)
                if len(take) >= 2 and w[0].isupper() and len(take) > 2:
                    break
            out["organism"] = " ".join(words[:2])
            out["fasta_defline"] = desc[1][:160]
    return out


def main() -> None:
    canon = [ln.strip().replace("_genomic", "")
             for ln in CANON.read_text().splitlines() if ln.strip()]
    print(f"[02] analysed genomes: {len(canon)}")

    # ---- (a) taxonomy -----------------------------------------------------
    tax = pd.DataFrame([genome_taxonomy(a) for a in canon])
    tax.to_csv(table("S2_dataset_taxonomy.csv"), index=False)
    comp = tax.organism.value_counts()
    print("[02] species composition (NCBI source organism):")
    for name, n in comp.items():
        print(f"      {n:>4}  {name}")
    print(f"[02] distinct taxon ids: {tax.taxid.nunique()}")

    # ---- (b) partitions ---------------------------------------------------
    part_counts, part_members = {}, {}
    for name in ("persistent", "shell", "cloud", "exact_core",
                 "exact_accessory", "soft_core", "soft_accessory"):
        p = PARTS / f"{name}.txt"
        if p.exists():
            fams = [ln.strip() for ln in p.read_text().splitlines() if ln.strip()]
            part_counts[name] = len(fams)
            part_members[name] = set(fams)
    total_pcs = sum(part_counts[k] for k in ("persistent", "shell", "cloud"))
    print(f"[02] persistent+shell+cloud = {total_pcs}")

    # ---- (c) family frequency distribution --------------------------------
    print("[02] loading Rtab ...")
    rtab = pd.read_csv(RTAB, sep="\t", index_col=0)
    pres = (rtab > 0).astype(np.int8)
    n_genomes = pres.shape[1]
    freq = pres.sum(axis=1)
    fam_part = {}
    for name in ("persistent", "shell", "cloud"):
        for f in part_members.get(name, ()):
            fam_part[f] = name
    ff = pd.DataFrame({"family_id": freq.index, "n_genomes": freq.to_numpy()})
    ff["frequency"] = ff.n_genomes / n_genomes
    ff["partition"] = ff.family_id.map(fam_part)
    ff.to_csv(PROC / "family_frequency.csv", index=False)

    part_stats = {}
    for name, grp in ff.groupby("partition", dropna=True):
        part_stats[name] = {
            "n_families": int(len(grp)),
            "freq_min": round(float(grp.frequency.min()), 4),
            "freq_median": round(float(grp.frequency.median()), 4),
            "freq_mean": round(float(grp.frequency.mean()), 4),
            "freq_max": round(float(grp.frequency.max()), 4),
            "n_at_100pct": int((grp.n_genomes == n_genomes).sum()),
            "n_below_95pct": int((grp.frequency < 0.95).sum()),
            "n_singletons": int((grp.n_genomes == 1).sum()),
        }

    summary = {
        "rtab_shape": {"families": int(pres.shape[0]), "genomes": int(n_genomes)},
        "partition_file_counts": part_counts,
        "persistent_shell_cloud_total": int(total_pcs),
        "baseline_values": BASELINE,
        "reproduced_exactly": {
            "families": int(pres.shape[0]) == BASELINE["families"],
            "persistent": part_counts.get("persistent") == BASELINE["persistent"],
            "shell": part_counts.get("shell") == BASELINE["shell"],
            "cloud": part_counts.get("cloud") == BASELINE["cloud"],
            "genomes": int(n_genomes) == BASELINE["genomes"],
        },
        "partition_percentages": {
            k: round(100 * part_counts[k] / total_pcs, 2)
            for k in ("persistent", "shell", "cloud")},
        "partition_frequency_profile": part_stats,
        "frequency_threshold_alternatives": {
            "families_in_100pct_of_genomes": int((ff.n_genomes == n_genomes).sum()),
            "families_in_ge_99pct": int((ff.frequency >= 0.99).sum()),
            "families_in_ge_95pct": int((ff.frequency >= 0.95).sum()),
            "families_in_ge_97pct": int((ff.frequency >= 0.97).sum()),
            "families_in_ge_15pct": int((ff.frequency >= 0.15).sum()),
            "families_in_lt_15pct": int((ff.frequency < 0.15).sum()),
            "singleton_families": int((ff.n_genomes == 1).sum()),
            "families_in_1_or_2_genomes": int((ff.n_genomes <= 2).sum()),
        },
        "species_composition": comp.to_dict(),
        "n_distinct_taxids": int(tax.taxid.nunique()),
        "annotation_sources_distinct": int(tax.annotation_source.nunique()),
    }
    (result("pangenome_partition_summary.json")).write_text(
        json.dumps(summary, indent=2, default=str), encoding="utf-8")
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
