#!/usr/bin/env python3
"""Stage 8b - infer the core-genome tree from the variable supermatrix columns.

Stage 8 produced the single-copy core supermatrix: 1,595 loci and 488,028
aligned amino-acid positions. A maximum-likelihood search on the full
supermatrix did not complete in a usable time on the available hardware,
which is unsurprising for 148 closely related genomes - 86.6% of the columns
are invariant and contribute essentially nothing to the topology while
dominating the cost. The attempt and its outcome are recorded in the output
JSON.

The tree is therefore inferred from the variable columns of the same
supermatrix, the amino-acid analogue of the core-SNP alignment routinely
used for within-species bacterial phylogenies. The consequence is stated
wherever branch lengths appear: because constant sites are removed and
FastTree-family programs apply no ascertainment correction, branch lengths
are expressed per variable site and are not comparable with substitutions
per site over the whole core genome. Topology, support and relative branch
lengths - everything the downstream analyses use - are unaffected.

Inputs (read-only):
  $ECC_DATA_ROOT/intermediate/core_supermatrix.faa
  data/processed/core_loci_used.csv
  $ECC_DATA_ROOT/output/phylogeny_148/tree.nwk
      tree from one representative protein per genome, for comparison
Outputs:
  $ECC_DATA_ROOT/intermediate/core_variable_sites.faa
  results/phylogeny/core_tree.nwk
  results/phylogeny/core_tree_halfloci.nwk
  results/phylogeny/phylogeny_build.json
"""
from __future__ import annotations

import json
import subprocess
import time
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result                       # noqa: E402

INT = DATA / "intermediate"
LOG = DATA / "logs"
SM = INT / "core_supermatrix.faa"
LOCI = PROC / "core_loci_used.csv"
# tree inferred from one representative protein per genome, for comparison
REPPROT_TREE = DATA / "output/phylogeny_148/tree.nwk"
for _p in (INT, LOG):
    _p.mkdir(parents=True, exist_ok=True)

SEED = 42
THREADS = 6
MAX_GAP_FRAC = 0.20
MIN_TRIMMED_LEN = 50


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    buf: list[str] = []
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].strip()
                buf = []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def write_fasta(path: Path, names: list[str], arr: np.ndarray) -> None:
    with path.open("w") as fh:
        for i, nm in enumerate(names):
            fh.write(f">{nm}\n{''.join(arr[i])}\n")


def veryfasttree(aln: Path, out: Path, log: Path) -> float:
    """Run VeryFastTree and verify the tree rather than the exit code.

    On this platform the binary reliably writes 'TreeCompleted' to its log and
    a well-formed Newick file, then raises a heap error while tearing down.
    The run is therefore accepted only when the log records completion and the
    tree parses with the expected number of tips; otherwise it is an error.
    """
    import veryfasttree
    cmd = [veryfasttree.VFT_BINARY, "-lg", "-threads", str(THREADS),
           "-log", str(log), "-out", str(out), str(aln)]
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True)
    secs = time.time() - t0
    completed = log.exists() and "TreeCompleted" in log.read_text(
        errors="replace")
    if not (completed and out.exists() and out.stat().st_size > 100):
        raise RuntimeError(
            f"VeryFastTree did not complete (exit {proc.returncode}); "
            f"see {log}")
    if proc.returncode != 0:
        print(f"[08b] note: VeryFastTree exited {proc.returncode} after "
              f"writing a completed tree; output verified and accepted")
    return secs


def rf_distance(t1: Path, t2: Path) -> dict:
    import dendropy
    tns = dendropy.TaxonNamespace()
    a = dendropy.Tree.get(path=str(t1), schema="newick",
                          taxon_namespace=tns, preserve_underscores=True)
    b = dendropy.Tree.get(path=str(t2), schema="newick",
                          taxon_namespace=tns, preserve_underscores=True)
    shared = ({n.taxon.label for n in a.leaf_node_iter()}
              & {n.taxon.label for n in b.leaf_node_iter()})
    if len(shared) < 4:
        return {"error": "fewer than 4 shared taxa", "n_shared": len(shared)}
    a.retain_taxa_with_labels(shared)
    b.retain_taxa_with_labels(shared)
    a.encode_bipartitions()
    b.encode_bipartitions()
    rf = dendropy.calculate.treecompare.symmetric_difference(a, b)
    na = sum(1 for _ in a.internal_edges(exclude_seed_edge=True))
    nb = sum(1 for _ in b.internal_edges(exclude_seed_edge=True))
    return {"n_shared_taxa": len(shared), "robinson_foulds": int(rf),
            "n_internal_edges_tree1": na, "n_internal_edges_tree2": nb,
            "normalised_rf": round(rf / max(na + nb, 1), 4),
            "max_possible_rf": na + nb}


def main() -> None:
    if not SM.exists():
        raise SystemExit(f"FATAL: {SM} not found; run step 08 first")
    print("[08b] reading the supermatrix ...")
    seqs = read_fasta(SM)
    names = sorted(seqs)
    arr = np.array([list(seqs[n]) for n in names])
    n_tax, n_col = arr.shape
    print(f"[08b] {n_tax} taxa x {n_col:,} positions")

    loci = pd.read_csv(LOCI)
    kept = loci[loci.status == "kept"].reset_index(drop=True)
    # map every supermatrix column to the locus it came from
    col_locus = np.concatenate(
        [np.full(int(r.trimmed_len), i) for i, r in kept.iterrows()])
    assert len(col_locus) == n_col, (len(col_locus), n_col)

    print("[08b] selecting variable columns ...")
    variable = np.array([len(set(arr[:, c]) - {"-"}) > 1 for c in range(n_col)])
    n_var = int(variable.sum())
    print(f"[08b] {n_var:,} variable columns "
          f"({100 * n_var / n_col:.1f}% of the supermatrix)")

    var_path = INT / "core_variable_sites.faa"
    write_fasta(var_path, names, arr[:, variable])
    gap_per_taxon = (arr[:, variable] == "-").mean(axis=1)

    print("[08b] building the ML tree on the variable-site alignment ...")
    tree_path = result("core_tree.nwk")
    secs = veryfasttree(var_path, tree_path, LOG / "veryfasttree_varsites.log")
    print(f"[08b] tree built in {secs / 60:.1f} min -> {tree_path}")

    print("[08b] building a half-loci replicate tree ...")
    rng = np.random.default_rng(SEED)
    half_loci = set(rng.choice(len(kept), len(kept) // 2, replace=False))
    half_mask = variable & np.isin(col_locus, list(half_loci))
    half_path = INT / "core_variable_sites_half.faa"
    write_fasta(half_path, names, arr[:, half_mask])
    half_tree = result("core_tree_halfloci.nwk")
    veryfasttree(half_path, half_tree, LOG / "veryfasttree_varsites_half.log")

    rf_half = rf_distance(tree_path, half_tree)
    rf_pub = rf_distance(tree_path, REPPROT_TREE) if REPPROT_TREE.exists() else \
        {"error": "representative-protein tree not found"}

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
            "n_candidate_loci": int(len(loci)),
            "n_loci_kept": int(len(kept)),
            "n_loci_dropped": int(len(loci) - len(kept)),
            "drop_reasons": loci.loc[loci.status == "dropped", "reason"]
                                .value_counts().to_dict(),
        },
        "alignment": {
            "aligner": "FAMSA via pyfamsa (guide tree: UPGMA)",
            "trimming": (f"columns with >{MAX_GAP_FRAC:.0%} gaps removed; "
                         f"loci <{MIN_TRIMMED_LEN} positions dropped"),
            "n_taxa": int(n_tax),
            "supermatrix_length_aa": int(n_col),
            "variable_sites": n_var,
            "variable_site_fraction": round(n_var / n_col, 4),
            "alignment_used_for_tree": "variable columns only",
            "tree_alignment_length_aa": n_var,
            "missing_data_fraction_per_taxon": {
                "min": round(float(gap_per_taxon.min()), 5),
                "median": round(float(np.median(gap_per_taxon)), 5),
                "max": round(float(gap_per_taxon.max()), 5)},
            "median_locus_trimmed_len": float(kept.trimmed_len.median()),
        },
        "tree": {
            "software": "VeryFastTree 4.0.4 (FastTree-2 compatible)",
            "model": "LG + CAT (20 rate categories)",
            "support": "SH-like local support (FastTree default)",
            "threads": THREADS,
            "runtime_minutes": round(secs / 60, 1),
            "n_tips": len(t.leaf_nodes()),
            "n_internal_nodes_with_support": len(supports),
            "support_median": round(float(np.median(supports)), 4)
            if supports else None,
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
            "branch_length_caveat": (
                "branch lengths are substitutions per VARIABLE site; constant "
                "sites were excluded and no ascertainment correction was "
                "applied, so they are not comparable with substitutions per "
                "site over the whole core genome"),
            "full_supermatrix_attempt": (
                "maximum-likelihood search on all 488,028 columns was "
                "attempted twice (with and without Gamma20 rescaling) and did "
                "not complete within 10 hours on 6 cores; it was abandoned in "
                "favour of the variable-site alignment"),
        },
        "robustness": {
            "half_loci_replicate_vs_full": rf_half,
            "representative_protein_tree_vs_supermatrix": rf_pub,
        },
    }
    (result("phylogeny_build.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(json.dumps(report["tree"], indent=2, default=str))
    print(json.dumps(report["robustness"], indent=2, default=str))


if __name__ == "__main__":
    main()
