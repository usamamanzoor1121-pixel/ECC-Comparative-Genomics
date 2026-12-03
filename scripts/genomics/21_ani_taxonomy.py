#!/usr/bin/env python3
"""Stage 21 - genome-based taxonomic assignment by average nucleotide identity.

RefSeq species labels within the Enterobacter cloacae complex are known to
be unreliable, so each of the 148 genomes is assigned to the nearest
Enterobacter species by ANI against reference and type-strain genomes.

Method. FracMinHash sketches (k = 31, scaled = 1000) are built for every
study genome and every reference with sourmash, and ANI is estimated from
average containment (Irber et al. 2022; Hera et al. 2023). This is an
alignment-free estimator: it agrees closely with alignment-based ANI above
about 90% identity, which is the range that matters for the 95% species
boundary, but it is an estimate and is reported as such. Each genome is
assigned to the reference with the highest ANI and the conventional 95%
species threshold is applied; the margin to the second-best reference is
reported alongside, because it decides whether an assignment is meaningful.

Pairwise ANI among the 148 study genomes is also computed, so that the
number of species-level clusters in the dataset can be counted without
reference to any label.

Network use: the NCBI Datasets API and the NCBI genomes FTP, read-only.
Reference genomes are cached and downloaded only once.

Inputs (read-only):
  $ECC_DATA_ROOT/faa_files/*_genomic.fna
  $ECC_DATA_ROOT/output/pangenome/canonical_FINAL.txt
Outputs:
  $ECC_DATA_ROOT/reference_genomes/*.fna.gz             (cached references)
  $ECC_DATA_ROOT/intermediate/ani_within_dataset.csv.gz
  tables/supplementary/S26_ani_reference_assignment.csv
  tables/supplementary/S27_ani_reference_matrix.csv
  tables/supplementary/S28_ani_reference_genomes.csv
  results/taxonomy/ani_taxonomy.json
"""
from __future__ import annotations

import gzip
import json
import time
import urllib.parse
import urllib.request
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sourmash

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, result, table                      # noqa: E402

FNA_DIR = DATA / "faa_files"
CANON = DATA / "output/pangenome/canonical_FINAL.txt"
REFDIR = DATA / "reference_genomes"
INT = DATA / "intermediate"
for _p in (REFDIR, INT):
    _p.mkdir(parents=True, exist_ok=True)

KSIZE = 31
SCALED = 1000
SPECIES_THRESHOLD = 95.0          # conventional ANI species boundary
UA = {"User-Agent": "ecc-comparative-genomics/1.0", "Accept": "application/json"}

# The Enterobacter cloacae complex and its nearest outgroups. Reference
# genomes are requested from NCBI rather than chosen by hand.
ECC_SPECIES = [
    "Enterobacter cloacae",
    "Enterobacter cloacae subsp. cloacae",
    "Enterobacter cloacae subsp. dissolvens",
    "Enterobacter hormaechei",
    "Enterobacter asburiae",
    "Enterobacter kobei",
    "Enterobacter ludwigii",
    "Enterobacter mori",
    "Enterobacter roggenkampii",
    "Enterobacter bugandensis",
    "Enterobacter cancerogenus",
    "Enterobacter quasiroggenkampii",
    "Enterobacter quasihormaechei",
    "Enterobacter sichuanensis",
    "Enterobacter chuandaensis",
    "Enterobacter huaxiensis",
    # outgroups within Enterobacterales
    "Klebsiella pneumoniae",
    "Escherichia coli",
]


def api(url: str, tries: int = 3):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read())
        except Exception:
            time.sleep(2 * (i + 1))
    return None


def find_reference(species: str) -> dict | None:
    """Reference genome for a species; falls back to any assembly if none."""
    base = ("https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/"
            + urllib.parse.quote(species) + "/dataset_report")
    for query in (f"{base}?filters.reference_only=true&page_size=5",
                  f"{base}?filters.assembly_level=complete_genome&page_size=5"):
        d = api(query)
        for r in (d or {}).get("reports", []):
            ai = r.get("assembly_info", {})
            name = r.get("organism", {}).get("organism_name", "")
            # keep only assemblies whose own organism name matches the species
            if not name.lower().startswith(species.lower().split(" subsp.")[0]):
                continue
            if "subsp." in species and "subsp." not in name:
                continue
            return {"requested_species": species, "accession": r.get("accession"),
                    "assembly_name": ai.get("assembly_name"),
                    "organism_name": name,
                    "refseq_category": ai.get("refseq_category", ""),
                    "assembly_level": ai.get("assembly_level", ""),
                    "is_type": bool(
                        (ai.get("biosample", {}) or {}).get("strain")
                        and ai.get("refseq_category") == "reference genome")}
        time.sleep(0.4)
    return None


def download_reference(ref: dict) -> Path | None:
    acc = ref["accession"]
    name = (ref.get("assembly_name") or "").replace(" ", "_")
    dest = REFDIR / f"{acc}.fna.gz"
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    digits = acc.split("_")[1].split(".")[0]
    path = "/".join([digits[0:3], digits[3:6], digits[6:9]])
    url = (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{path}/"
           f"{acc}_{name}/{acc}_{name}_genomic.fna.gz")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA["User-Agent"]})
        with urllib.request.urlopen(req, timeout=300) as r, dest.open("wb") as fh:
            fh.write(r.read())
        if dest.stat().st_size < 100_000:
            dest.unlink(missing_ok=True)
            return None
        return dest
    except Exception as exc:
        print(f"    download failed for {acc}: {type(exc).__name__}")
        dest.unlink(missing_ok=True)
        return None


def sketch(path: Path, name: str) -> sourmash.MinHash:
    mh = sourmash.MinHash(n=0, ksize=KSIZE, scaled=SCALED)
    opener = gzip.open if path.suffix == ".gz" else open
    seq: list[str] = []
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if seq:
                    mh.add_sequence("".join(seq), force=True)
                seq = []
            else:
                seq.append(line.strip())
    if seq:
        mh.add_sequence("".join(seq), force=True)
    return mh


def ani(a: sourmash.MinHash, b: sourmash.MinHash) -> float:
    """Average-containment ANI in percent, 0 when the sketches do not overlap."""
    try:
        res = a.avg_containment_ani(b)
    except Exception:
        return float("nan")
    if res is None:
        return 0.0
    val = getattr(res, "ani", res)
    return float(val) * 100 if val is not None else 0.0


def main() -> None:
    genomes = [ln.strip().replace("_genomic", "")
               for ln in CANON.read_text().splitlines() if ln.strip()]
    print(f"[21] {len(genomes)} study genomes")

    print("[21] locating reference genomes ...")
    refs = []
    for sp in ECC_SPECIES:
        r = find_reference(sp)
        if r is None:
            print(f"    {sp:<42} NO REFERENCE FOUND")
            refs.append({"requested_species": sp, "accession": None,
                         "status": "no reference located"})
            continue
        p = download_reference(r)
        r["local_file"] = str(p.name) if p else None
        r["status"] = "downloaded" if p else "download failed"
        print(f"    {sp:<42} {r['accession']} {r['status']}")
        refs.append(r)
    refdf = pd.DataFrame(refs)
    ok_refs = [r for r in refs if r.get("local_file")]
    if not ok_refs:
        raise SystemExit("FATAL: no reference genome could be retrieved; "
                         "ANI assignment cannot be performed")
    print(f"[21] {len(ok_refs)} references available")

    print("[21] sketching references ...")
    ref_mh = {r["accession"]: sketch(REFDIR / r["local_file"], r["accession"])
              for r in ok_refs}
    print("[21] sketching study genomes ...")
    gen_mh = {}
    for i, g in enumerate(genomes, 1):
        f = FNA_DIR / f"{g}_genomic.fna"
        if not f.exists():
            print(f"    [WARN] missing {f.name}")
            continue
        gen_mh[g] = sketch(f, g)
        if i % 40 == 0:
            print(f"    sketched {i}/{len(genomes)}")

    print("[21] computing ANI against references ...")
    rows = []
    mat = {}
    for g, mh in gen_mh.items():
        vals = {r["accession"]: ani(mh, ref_mh[r["accession"]])
                for r in ok_refs}
        mat[g] = vals
        best = max(vals, key=vals.get)
        lab = next(r for r in ok_refs if r["accession"] == best)
        ordered = sorted(vals.items(), key=lambda kv: -kv[1])
        second = ordered[1] if len(ordered) > 1 else (None, float("nan"))
        rows.append({
            "genome": g,
            "best_reference": best,
            "best_reference_species": lab["organism_name"],
            "best_ani_pct": round(vals[best], 3),
            "second_reference_species": next(
                (r["organism_name"] for r in ok_refs
                 if r["accession"] == second[0]), ""),
            "second_ani_pct": round(second[1], 3),
            "margin_pct": round(vals[best] - second[1], 3),
            "assigned_species": (lab["organism_name"]
                                 if vals[best] >= SPECIES_THRESHOLD
                                 else "unassigned (<95% to every reference)"),
            "above_95_threshold": vals[best] >= SPECIES_THRESHOLD,
        })
    assign = pd.DataFrame(rows).sort_values("genome")
    assign.to_csv(table("S26_ani_reference_assignment.csv"), index=False)
    pd.DataFrame(mat).T.round(3).to_csv(table("S27_ani_reference_matrix.csv"))
    refdf.to_csv(table("S28_ani_reference_genomes.csv"), index=False)
    print(f"[21] wrote {table('S26_ani_reference_assignment.csv')}")

    print("[21] computing pairwise ANI within the dataset ...")
    gl = list(gen_mh)
    n = len(gl)
    M = np.zeros((n, n))
    for i in range(n):
        M[i, i] = 100.0
        for j in range(i + 1, n):
            v = ani(gen_mh[gl[i]], gen_mh[gl[j]])
            M[i, j] = M[j, i] = v
    within = pd.DataFrame(M, index=gl, columns=gl).round(3)
    within.to_csv(INT / "ani_within_dataset.csv.gz", compression="gzip")

    # single-linkage clusters at the species threshold
    import scipy.cluster.hierarchy as sch
    from scipy.spatial.distance import squareform
    d = squareform(np.clip(100 - M, 0, None), checks=False)
    Z = sch.linkage(d, method="single")
    cl = sch.fcluster(Z, t=100 - SPECIES_THRESHOLD, criterion="distance")
    sizes = pd.Series(cl).value_counts().sort_values(ascending=False)

    iu = np.triu_indices(n, 1)
    report = {
        "method": {
            "estimator": ("FracMinHash average-containment ANI (sourmash "
                          f"{sourmash.VERSION}), k = {KSIZE}, scaled = {SCALED}"),
            "species_threshold_pct": SPECIES_THRESHOLD,
            "caveat": ("alignment-free ANI estimate, not alignment-based ANI; "
                       "accurate near the species boundary but an estimate"),
        },
        "references": {
            "n_requested": len(ECC_SPECIES),
            "n_retrieved": len(ok_refs),
            "not_retrieved": [r["requested_species"] for r in refs
                              if not r.get("local_file")],
            "retrieved": [{"species": r["organism_name"],
                           "accession": r["accession"],
                           "category": r.get("refseq_category", ""),
                           "level": r.get("assembly_level", "")}
                          for r in ok_refs],
        },
        "assignment": {
            "n_genomes": int(len(assign)),
            "n_above_95pct": int(assign.above_95_threshold.sum()),
            "n_unassigned": int((~assign.above_95_threshold).sum()),
            "species_composition": assign.assigned_species.value_counts().to_dict(),
            "best_ani_pct": {
                "min": float(assign.best_ani_pct.min()),
                "median": float(assign.best_ani_pct.median()),
                "max": float(assign.best_ani_pct.max())},
            "median_margin_to_second_species_pct": float(assign.margin_pct.median()),
            "n_with_margin_below_1pct": int((assign.margin_pct < 1).sum()),
        },
        "within_dataset": {
            "pairwise_ani_pct": {
                "min": float(M[iu].min()), "median": float(np.median(M[iu])),
                "max": float(M[iu].max())},
            "n_pairs_above_95pct": int((M[iu] >= SPECIES_THRESHOLD).sum()),
            "n_pairs": int(len(M[iu])),
            "n_species_level_clusters_single_linkage_95pct": int(len(sizes)),
            "cluster_sizes": sizes.tolist(),
        },
    }
    (result("ani_taxonomy.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(json.dumps(report["assignment"], indent=2, default=str))
    print(json.dumps(report["within_dataset"], indent=2, default=str))


if __name__ == "__main__":
    main()
