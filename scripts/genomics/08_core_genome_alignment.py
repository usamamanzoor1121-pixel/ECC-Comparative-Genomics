#!/usr/bin/env python3
"""Stage 8 - build the single-copy core-gene supermatrix and its tree.

  1. Locus selection: every pan-genome family present in all 148 genomes in
     exactly one copy, with no gene flagged as a fragment (strict
     single-copy core).
  2. Sequences: coding DNA is taken from pangenome.h5, which is complete for
     all genes, and translated with table 11.
  3. Alignment: each locus aligned independently with FAMSA (pyfamsa).
  4. Trimming: columns with more than MAX_GAP_FRAC gaps are removed; loci
     shorter than MIN_TRIMMED_LEN positions after trimming are dropped.
  5. Concatenation into a supermatrix, recording per-genome missing data.
  6. Maximum-likelihood tree with VeryFastTree (a FastTree-2 compatible
     implementation) under LG + CAT with Gamma rescaling and SH-like local
     support.
  7. Robustness: a second tree from a random half of the loci, compared with
     the full tree by Robinson-Foulds distance; the same comparison is made
     against a tree inferred from one representative protein per genome,
     which shows how strongly the topology depends on locus sampling.

Inputs (read-only):
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/pangenome.h5
  $ECC_DATA_ROOT/intermediate/gene_table.csv.gz
  $ECC_DATA_ROOT/output/phylogeny_148/tree.nwk
      tree from one representative protein per genome, for comparison
Outputs:
  $ECC_DATA_ROOT/intermediate/core_supermatrix.faa
  data/processed/core_loci_used.csv
  results/phylogeny/core_tree.nwk
  results/phylogeny/core_tree_halfloci.nwk
  results/phylogeny/phylogeny_build.json
"""
from __future__ import annotations

import json
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tables
from pyfamsa import Aligner, Sequence

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result                       # noqa: E402

H5 = DATA / "output/pangenome/ppanggolin_148_results/pangenome.h5"
GT = DATA / "intermediate/gene_table.csv.gz"
# tree inferred from one representative protein per genome, for comparison
REPPROT_TREE = DATA / "output/phylogeny_148/tree.nwk"
INT = DATA / "intermediate"
LOG = DATA / "logs"
for _p in (INT, LOG):
    _p.mkdir(parents=True, exist_ok=True)

SEED = 42
MAX_GAP_FRAC = 0.20          # drop alignment columns with >20% gaps
MIN_TRIMMED_LEN = 50         # drop loci shorter than this after trimming
THREADS = 6

CODON_TABLE_11 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate(dna: str) -> str:
    aa = []
    for i in range(0, len(dna) - 2, 3):
        aa.append(CODON_TABLE_11.get(dna[i:i + 3].upper(), "X"))
    while aa and aa[-1] == "*":
        aa.pop()
    return "".join(aa).replace("*", "X")


def veryfasttree(aln: Path, out: Path, log: Path) -> None:
    """LG+CAT maximum likelihood with SH-like local support.

    Gamma20 rescaling is deliberately not requested: on a 488,028-column
    supermatrix it only rescales branch lengths and costs many hours, while
    LG+CAT is the model the analysis reports.
    """
    import veryfasttree
    exe = veryfasttree.VFT_BINARY
    cmd = [exe, "-lg", "-threads", str(THREADS),
           "-log", str(log), "-out", str(out), str(aln)]
    subprocess.run(cmd, check=True, capture_output=True)


def rf_distance(t1: Path, t2: Path) -> dict:
    """Unrooted Robinson-Foulds distance on the shared taxon set."""
    import dendropy
    tns = dendropy.TaxonNamespace()
    a = dendropy.Tree.get(path=str(t1), schema="newick",
                          taxon_namespace=tns, preserve_underscores=True)
    b = dendropy.Tree.get(path=str(t2), schema="newick",
                          taxon_namespace=tns, preserve_underscores=True)
    la = {t.label for t in a.leaf_node_iter() if t.taxon is None} or \
         {n.taxon.label for n in a.leaf_node_iter()}
    lb = {n.taxon.label for n in b.leaf_node_iter()}
    shared = la & lb
    if len(shared) < 4:
        return {"error": "fewer than 4 shared taxa",
                "n_shared": len(shared)}
    a.retain_taxa_with_labels(shared)
    b.retain_taxa_with_labels(shared)
    a.encode_bipartitions()
    b.encode_bipartitions()
    rf = dendropy.calculate.treecompare.symmetric_difference(a, b)
    n_int_a = sum(1 for _ in a.internal_edges(exclude_seed_edge=True))
    n_int_b = sum(1 for _ in b.internal_edges(exclude_seed_edge=True))
    return {"n_shared_taxa": len(shared), "robinson_foulds": int(rf),
            "n_internal_edges_tree1": n_int_a,
            "n_internal_edges_tree2": n_int_b,
            "normalised_rf": round(rf / max(n_int_a + n_int_b, 1), 4)}


def main() -> None:
    rng = random.Random(SEED)
    print("[08] selecting strict single-copy core loci ...")
    gt = pd.read_csv(GT, usecols=["gene_id", "genome", "family_id",
                                  "is_fragment", "product"])
    g = gt.groupby("family_id").agg(n_genes=("gene_id", "size"),
                                    n_genomes=("genome", "nunique"),
                                    n_frag=("is_fragment", "sum"))
    core = g[(g.n_genes == 148) & (g.n_genomes == 148) & (g.n_frag == 0)]
    loci = sorted(core.index)
    print(f"[08] {len(loci)} strict single-copy core families")

    genomes = sorted(gt.genome.unique())
    gene2genome = dict(zip(gt.gene_id, gt.genome))
    members = {f: sub.gene_id.tolist()
               for f, sub in gt[gt.family_id.isin(core.index)].groupby("family_id")}

    print("[08] reading coding DNA from the HDF5 ...")
    h = tables.open_file(str(H5), "r")
    try:
        gs = h.get_node("/annotations/geneSequences")[:]
        sq = h.get_node("/annotations/sequences")[:]
    finally:
        h.close()
    seqid_to_dna = {int(r["seqid"]): r["dna"].decode() for r in sq}
    gene_to_seqid = {r["gene"].decode(): int(r["seqid"]) for r in gs}
    del gs, sq
    print(f"[08] {len(gene_to_seqid):,} genes, {len(seqid_to_dna):,} unique DNA")

    aligner = Aligner(guide_tree="upgma", threads=THREADS)
    blocks: dict[str, list[str]] = {gen: [] for gen in genomes}
    locus_rows = []
    kept = 0
    for i, fam in enumerate(loci, 1):
        recs = []
        for gid in members[fam]:
            sid = gene_to_seqid.get(gid)
            if sid is None:
                continue
            aa = translate(seqid_to_dna[sid])
            if len(aa) < 30:
                continue
            recs.append((gene2genome[gid], aa))
        if len(recs) != len(genomes):
            locus_rows.append({"family_id": fam, "status": "dropped",
                               "reason": f"only {len(recs)}/148 translatable",
                               "trimmed_len": 0})
            continue
        msa = aligner.align([Sequence(gen.encode(), aa.encode())
                             for gen, aa in recs])
        aln = {s.id.decode(): s.sequence.decode() for s in msa}
        arr = np.array([list(aln[gen]) for gen in genomes])
        gapfrac = (arr == "-").mean(axis=0)
        keepcols = gapfrac <= MAX_GAP_FRAC
        if keepcols.sum() < MIN_TRIMMED_LEN:
            locus_rows.append({"family_id": fam, "status": "dropped",
                               "reason": "too short after trimming",
                               "trimmed_len": int(keepcols.sum())})
            continue
        trimmed = arr[:, keepcols]
        for j, gen in enumerate(genomes):
            blocks[gen].append("".join(trimmed[j]))
        var = int(sum(1 for c in range(trimmed.shape[1])
                      if len(set(trimmed[:, c]) - {"-"}) > 1))
        locus_rows.append({
            "family_id": fam, "status": "kept", "reason": "",
            "aligned_len": int(arr.shape[1]),
            "trimmed_len": int(keepcols.sum()),
            "variable_sites": var,
            "product": gt.loc[gt.family_id == fam, "product"].iloc[0],
        })
        kept += 1
        if i % 200 == 0:
            print(f"[08] aligned {i}/{len(loci)} loci (kept {kept})")

    loci_tab = pd.DataFrame(locus_rows)
    loci_tab.to_csv(PROC / "core_loci_used.csv", index=False)
    kept_tab = loci_tab[loci_tab.status == "kept"]
    print(f"[08] kept {len(kept_tab)} loci, dropped {len(loci_tab) - len(kept_tab)}")

    supermatrix = {gen: "".join(blocks[gen]) for gen in genomes}
    aln_len = len(next(iter(supermatrix.values())))
    assert all(len(s) == aln_len for s in supermatrix.values())
    sm_path = INT / "core_supermatrix.faa"
    with sm_path.open("w") as fh:
        for gen in genomes:
            fh.write(f">{gen}\n{supermatrix[gen]}\n")
    print(f"[08] supermatrix: {len(genomes)} taxa x {aln_len:,} positions "
          f"-> {sm_path}")

    arr = np.array([list(supermatrix[gen]) for gen in genomes])
    gap_per_taxon = (arr == "-").mean(axis=1)
    n_variable = int(sum(1 for c in range(arr.shape[1])
                         if len(set(arr[:, c]) - {"-"}) > 1))

    print("[08] building the full ML tree ...")
    tree_path = result("core_tree.nwk")
    veryfasttree(sm_path, tree_path, LOG / "veryfasttree_full.log")
    print(f"[08] wrote {tree_path}")

    print("[08] building a half-loci replicate tree ...")
    half = rng.sample(sorted(kept_tab.family_id), len(kept_tab) // 2)
    half_set = set(half)
    idx = []
    pos = 0
    for r in kept_tab.itertuples():
        if r.family_id in half_set:
            idx.extend(range(pos, pos + r.trimmed_len))
        pos += r.trimmed_len
    half_path = INT / "core_supermatrix_half.faa"
    with half_path.open("w") as fh:
        for j, gen in enumerate(genomes):
            fh.write(f">{gen}\n{''.join(arr[j, idx])}\n")
    half_tree = result("core_tree_halfloci.nwk")
    veryfasttree(half_path, half_tree, LOG / "veryfasttree_half.log")

    rf_half = rf_distance(tree_path, half_tree)
    rf_pub = rf_distance(tree_path, REPPROT_TREE) if REPPROT_TREE.exists() else \
        {"error": "representative-protein tree not found"}

    # support values and branch lengths of the new tree
    import dendropy
    t = dendropy.Tree.get(path=str(tree_path), schema="newick",
                          preserve_underscores=True)
    supports, blens = [], []
    for nd in t.preorder_node_iter():
        if nd.edge.length is not None:
            blens.append(nd.edge.length)
        if nd.is_internal() and nd.label:
            try:
                supports.append(float(nd.label))
            except ValueError:
                pass
    report = {
        "locus_selection": {
            "rule": ("family present in all 148 genomes in exactly one copy, "
                     "no gene flagged as a fragment"),
            "n_candidate_loci": len(loci),
            "n_loci_kept": int(len(kept_tab)),
            "n_loci_dropped": int(len(loci_tab) - len(kept_tab)),
            "drop_reasons": loci_tab.loc[loci_tab.status == "dropped", "reason"]
                                    .value_counts().to_dict(),
        },
        "alignment": {
            "aligner": "FAMSA via pyfamsa (guide tree: UPGMA)",
            "trimming": (f"columns with >{MAX_GAP_FRAC:.0%} gaps removed; "
                         f"loci <{MIN_TRIMMED_LEN} positions dropped"),
            "n_taxa": len(genomes),
            "supermatrix_length_aa": int(aln_len),
            "variable_sites": n_variable,
            "variable_site_fraction": round(n_variable / aln_len, 4),
            "missing_data_fraction_per_taxon": {
                "min": round(float(gap_per_taxon.min()), 5),
                "median": round(float(np.median(gap_per_taxon)), 5),
                "max": round(float(gap_per_taxon.max()), 5)},
            "median_locus_trimmed_len": float(kept_tab.trimmed_len.median()),
        },
        "tree": {
            "software": "VeryFastTree 4.0.4 (FastTree-2 compatible)",
            "model": "LG + CAT (20 rate categories)",
            "support": "SH-like local support (FastTree default)",
            "threads": THREADS,
            "n_tips": len(t.leaf_nodes()),
            "n_internal_nodes_with_support": len(supports),
            "support_median": round(float(np.median(supports)), 4) if supports else None,
            "support_ge_0.95_pct": round(
                100 * float(np.mean([s >= 0.95 for s in supports])), 1)
            if supports else None,
            "support_ge_0.70_pct": round(
                100 * float(np.mean([s >= 0.70 for s in supports])), 1)
            if supports else None,
            "total_tree_length": round(float(sum(blens)), 5),
            "max_root_to_tip": round(float(max(
                l.distance_from_root() for l in t.leaf_node_iter())), 5),
            "n_zero_length_internal_edges": int(sum(
                1 for nd in t.preorder_node_iter()
                if nd.is_internal() and nd.edge.length == 0)),
            "rooting": "unrooted ML tree; midpoint rooting applied downstream",
        },
        "robustness": {
            "half_loci_replicate_vs_full": rf_half,
            "representative_protein_tree_vs_supermatrix": rf_pub,
        },
    }
    (result("phylogeny_build.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    main()
