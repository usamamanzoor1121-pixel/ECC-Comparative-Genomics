#!/usr/bin/env python3
"""Check 3 - four reconciliations across the analysis stages.

  V3a  Multiple-testing denominators: targets, possible pairs, estimable
       pairs, tests performed and the Bonferroni denominator for each
       calling scheme, with the reason the denominators differ between
       schemes.
  V3b  MMseqs2 reproducibility at the level of family MEMBERSHIP rather than
       family count, and whether any family used by a target definition
       moved between builds.
  V3c  The chromosomal class C beta-lactamase copy count - 149 copies in 148
       genomes - resolved at the contig level.
  V3d  ANI: the reference-based species assignment reconciled against
       clustering of the genomes against one another.

All inputs are read-only.

Outputs:
  tables/supplementary/S34_multiple_testing_denominators.csv
  tables/supplementary/S35_ani_assignment_vs_clustering.csv
  results/ampc/copy_number_resolution.json
"""
from __future__ import annotations

import itertools
import json
from collections import defaultdict
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.cluster.hierarchy as hier
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result, table                # noqa: E402

INT = DATA / "intermediate"

SCHEME_FILES = {
    "A_single_cluster": "presence_matrix_scheme_A.csv",
    "B_curated_family": "presence_matrix_scheme_B.csv",
    "C_gene_annotation": "presence_matrix_scheme_C.csv",
    "D_function_closure": "presence_matrix_scheme_D.csv",
    "Dpure_function_closure": "presence_matrix_scheme_D_pure.csv",
    "E_protein_domain": "presence_matrix_scheme_E.csv",
}
out: dict = {}


# ========================================================== V3a ==========
def denominators() -> pd.DataFrame:
    allp = pd.read_csv(
        table("S10_pairwise_associations_all_schemes.csv"))
    ov = pd.read_csv(table("S32_target_definition_overlap.csv"))
    nested = {frozenset((r.target1, r.target2)) for _, r in ov.iterrows()
              if r.n_genes_matched_by_both > 0}
    shares_fam = {frozenset((r.target1, r.target2)) for _, r in ov.iterrows()
                  if r.n_families_shared_under_D_closure > 0}
    rows = []
    for lab, f in SCHEME_FILES.items():
        m = pd.read_csv(PROC / f, index_col=0)
        n = m.shape[1]
        sub = allp[allp.scheme == lab]
        pairs = [frozenset((a, b)) for a, b in
                 itertools.combinations(sorted(m.columns), 2)]
        rows.append({
            "scheme": lab,
            "n_targets": n,
            "total_possible_pairs": len(pairs),
            "tests_performed": len(sub),
            "estimable_pairs": int(sub.estimable.sum()),
            "inestimable_pairs": int((~sub.estimable).sum()),
            "bonferroni_denominator_all_pairs":
                int(sub.n_hypotheses_all_pairs.iloc[0]) if len(sub) else 0,
            "bonferroni_denominator_estimable_pairs":
                int(sub.n_hypotheses_estimable_pairs.iloc[0]) if len(sub) else 0,
            "pairs_sharing_genes_by_definition":
                sum(1 for p in pairs if p in nested),
            "pairs_sharing_a_family_under_closure":
                sum(1 for p in pairs if p in shares_fam),
        })
    df = pd.DataFrame(rows)
    a_cols = set(pd.read_csv(PROC / SCHEME_FILES["A_single_cluster"],
                             index_col=0).columns)
    b_cols = set(pd.read_csv(PROC / SCHEME_FILES["B_curated_family"],
                             index_col=0).columns)
    e_cols = set(pd.read_csv(PROC / SCHEME_FILES["E_protein_domain"],
                             index_col=0).columns)
    out["denominators"] = {
        "why_they_differ": (
            "Each scheme corrects within its own set of columns, and the "
            "schemes do not have the same columns. The targeted panel "
            "has 17 targets, so 136 unordered pairs. The functional "
            "schemes resolve the single CDI target of the "
            "single-cluster panel into four distinct quantities "
            "(any CDI annotation, CDI immunity, CDI effector candidates, "
            "named CdiA toxin), rename the two AmpC targets and add a T6SS "
            "core target, giving 21 columns and 210 pairs. The protein-domain "
            "scheme has only the 10 targets for which a usable Pfam model "
            "exists, giving 45 pairs. Every pair within a scheme is tested, "
            "including pairs in which one target is invariant, and all of "
            "them are counted in that scheme's Bonferroni denominator; the "
            "denominator restricted to estimable pairs is also reported."),
        "targets_only_in_A": sorted(a_cols - b_cols),
        "targets_only_in_B_C_D": sorted(b_cols - a_cols),
        "targets_in_E": sorted(e_cols),
        "caveat": (
            "Because every pair is counted, the denominators also include "
            "pairs whose definitions overlap or are nested by construction. "
            "Keeping them makes the correction conservative, but such pairs "
            "must not be read as findings; they are flagged in S10."),
    }
    return df


# ========================================================== V3b ==========
def mmseqs_membership() -> dict:
    pub = pd.read_csv(INT / "gene_table.csv.gz",
                      usecols=["gene_id", "family_id"], low_memory=False)
    pubmap = dict(zip(pub.gene_id, pub.family_id))
    newf = INT / "threshold_sweep/id0.80_cov0.80/gene_families.tsv.gz"
    new = pd.read_csv(newf, sep="\t", header=None, usecols=[0, 1],
                      names=["family_id", "gene_id"])
    newmap = dict(zip(new.gene_id, new.family_id))
    shared = set(pubmap) & set(newmap)
    pub_cl, new_cl = defaultdict(set), defaultdict(set)
    for g in shared:
        pub_cl[pubmap[g]].add(g)
        new_cl[newmap[g]].add(g)
    pub_sets = {frozenset(v) for v in pub_cl.values()}
    new_sets = {frozenset(v) for v in new_cl.values()}
    ident = pub_sets & new_sets
    n_ident_genes = sum(len(s) for s in ident)

    s3 = pd.read_csv(table("S3_target_family_mapping.csv"))
    s31 = pd.read_csv(table("S31_functional_target_families.csv"))
    panel = sorted(set(s3.family_id) | set(s31.family_id))
    changed = [f for f in panel
               if frozenset(pub_cl.get(f, set())) not in new_sets]
    tgt = (pd.concat([s3[["target", "family_id"]],
                      s31[["target", "family_id"]]])
           .drop_duplicates())
    affected = sorted(set(tgt[tgt.family_id.isin(changed)].target))
    return {
        "genes_in_primary_run": len(pubmap),
        "genes_in_rerun": len(newmap),
        "genes_shared": len(shared),
        "families_in_primary_run": len(pub_sets),
        "families_rerun": len(new_sets),
        "families_with_identical_membership": len(ident),
        "pct_families_identical": round(100 * len(ident) / len(pub_sets), 3),
        "genes_in_an_identical_family": n_ident_genes,
        "pct_genes_in_an_identical_family":
            round(100 * n_ident_genes / len(shared), 3),
        "families_used_by_any_target": len(panel),
        "target_families_whose_membership_changed": len(changed),
        "targets_affected": affected,
        "interpretation": (
            "The family count and the persistent partition are reproduced to "
            "within five families, and 99.5% of families have identical "
            "membership, but membership is not identical. Of the families "
            "that any target definition uses, ten change, and they belong to "
            "three targets, none of which carries a reported prevalence or "
            "association. The unrecorded version is therefore not a material "
            "source of uncertainty for the conclusions drawn here; that is "
            "weaker than, and must not be stated as, exact reproduction."),
    }


# ========================================================== V3c ==========
def ampc_copy() -> dict:
    gt = pd.read_csv(INT / "gene_table.csv.gz", low_memory=False)
    fam = "L8P05_RS20430"
    sub = gt[gt.family_id == fam]
    vc = sub.genome.value_counts()
    dup_genomes = vc[vc > 1].index.tolist()
    rec: dict = {
        "family_id": fam,
        "n_gene_copies": int(len(sub)),
        "n_genomes": int(sub.genome.nunique()),
        "genomes_with_more_than_one_copy": dup_genomes,
    }
    if not dup_genomes:
        return rec
    g0 = dup_genomes[0]
    d = sub[sub.genome == g0]
    rec["duplicate_copies"] = d[["gene_id", "contig", "contig_len", "start",
                                 "stop", "length_bp", "protein_name",
                                 "is_fragment"]].to_dict("records")
    rec["same_protein_accession"] = bool(d.protein_name.nunique() == 1)

    # are the two contigs redundant duplicates of one another?
    gg = gt[(gt.genome == g0) & gt.protein_name.notna()]
    contigs = d.contig.unique().tolist()
    sets = {c: frozenset(gg[gg.contig == c].protein_name) for c in contigs}
    a, b = sets[contigs[0]], sets[contigs[1]]
    ja = gg[gg.contig == contigs[0]].sort_values("start").protein_name.tolist()
    jb = gg[gg.contig == contigs[1]].sort_values("start").protein_name.tolist()
    rec["contig_protein_sets_identical"] = bool(a == b)
    rec["contig_gene_counts"] = {c: int(len(sets[c])) for c in contigs}
    rec["gene_order_is_reverse_complementary"] = bool(ja == jb[::-1])

    # dataset-wide: how many genomes carry a redundant contig pair at all?
    allgt = gt[gt.protein_name.notna()]
    n_hit = 0
    hits = []
    for genome, g in allgt.groupby("genome"):
        by_contig = {c: frozenset(x.protein_name)
                     for c, x in g.groupby("contig") if len(x) >= 5}
        seen = defaultdict(list)
        for c, s in by_contig.items():
            seen[s].append(c)
        pairs = [(len(s), cs) for s, cs in seen.items() if len(cs) > 1]
        if pairs:
            n_hit += 1
            hits.append({"genome": genome,
                         "redundant_contig_pairs":
                             [{"n_proteins": n, "contigs": cs}
                              for n, cs in pairs]})
    rec["genomes_with_a_redundant_contig_pair"] = n_hit
    rec["redundant_contig_pairs"] = hits
    rec["interpretation"] = (
        "The 149th copy is not a second chromosomal locus. The two copies "
        "encode the same protein accession and sit on two contigs that carry "
        "an identical protein set in reverse order, so the assembly of "
        "GCF_014323445.1 contains a redundant duplicated contig pair. The "
        "same assembly contains a second such pair, and no other assembly in "
        "the collection contains one. The collection therefore carries 148 "
        "distinct chromosomal class C loci, one per genome, and one "
        "assembly-redundant duplicate.")
    return rec


# ========================================================== V3d ==========
def ani_reconciliation() -> tuple[pd.DataFrame, dict]:
    s26 = pd.read_csv(table("S26_ani_reference_assignment.csv"))
    m = pd.read_csv(INT / "ani_within_dataset.csv.gz", index_col=0)
    a = m.to_numpy(float)
    a = (a + a.T) / 2
    np.fill_diagonal(a, 100.0)
    d = squareform(np.clip(100 - a, 0, None), checks=False)
    lab = hier.fcluster(hier.linkage(d, method="single"), t=5.0,
                        criterion="distance")
    cl = pd.Series(lab, index=m.index, name="within_dataset_cluster_95pct")
    j = s26.set_index("genome").join(cl)
    sizes = j.within_dataset_cluster_95pct.value_counts().sort_values(
        ascending=False)
    tab = pd.crosstab(j.within_dataset_cluster_95pct, j.assigned_species)
    tab = tab.loc[sizes.index]
    tab.insert(0, "cluster_size", sizes)

    unassigned = j[~j.above_95_threshold]
    nearest = unassigned.best_reference_species.value_counts().to_dict()
    info = {
        "n_genomes": int(len(j)),
        "n_assigned_at_95pct_to_a_reference": int(j.above_95_threshold.sum()),
        "n_unassigned_at_95pct": int((~j.above_95_threshold).sum()),
        "unassigned_nearest_reference_species": nearest,
        "unassigned_best_ani_range_pct": [
            round(float(unassigned.best_ani_pct.min()), 3),
            round(float(unassigned.best_ani_pct.max()), 3)],
        "n_within_dataset_clusters_95pct": int(cl.nunique()),
        "within_dataset_cluster_sizes": sizes.tolist(),
        "largest_cluster_size": int(sizes.iloc[0]),
        "largest_cluster_assignment":
            tab.iloc[0].drop("cluster_size").pipe(
                lambda s: {k: int(v) for k, v in s.items() if v}),
        "unassigned_genomes_span_n_clusters": int(
            unassigned.within_dataset_cluster_95pct.nunique()),
        "interpretation": (
            "The two analyses agree. The 130 genomes assigned to E. cloacae, "
            "E. cloacae subsp. cloacae and E. cloacae subsp. dissolvens are "
            "exactly the single largest within-dataset cluster. The ten "
            "genomes that fall below 95% to every reference are not outside "
            "the complex: their closest references are E. asburiae (8) and "
            "E. quasihormaechei (2), both named ECC members, at 92.9-94.7% "
            "ANI. They are unassigned at the 95% threshold rather than "
            "non-ECC, and they fall into four separate within-dataset "
            "clusters, so they are several near-boundary lineages and not "
            "one."),
    }
    return tab.reset_index(), info


def main() -> None:
    den = denominators()
    den.to_csv(table("S34_multiple_testing_denominators.csv"),
               index=False)
    out["mmseqs_family_membership"] = mmseqs_membership()
    out["ampc_copy_number"] = ampc_copy()
    tab, ani = ani_reconciliation()
    tab.to_csv(table("S35_ani_assignment_vs_clustering.csv"),
               index=False)
    out["ani_reconciliation"] = ani
    result("copy_number_resolution.json").write_text(
        json.dumps(out, indent=2, default=str), encoding="utf-8")

    pd.set_option("display.width", 220)
    print("=== V3a multiple-testing denominators ===")
    print(den.to_string(index=False))
    print("\n=== V3b MMseqs2 family membership ===")
    for k, v in out["mmseqs_family_membership"].items():
        if k != "interpretation":
            print(f"  {k}: {v}")
    print("\n=== V3c the 149th AmpC copy ===")
    a = out["ampc_copy_number"]
    for k in ("n_gene_copies", "n_genomes", "genomes_with_more_than_one_copy",
              "same_protein_accession", "contig_protein_sets_identical",
              "contig_gene_counts", "gene_order_is_reverse_complementary",
              "genomes_with_a_redundant_contig_pair"):
        print(f"  {k}: {a.get(k)}")
    print("\n=== V3d ANI reconciliation ===")
    print(tab.to_string(index=False))
    for k in ("n_assigned_at_95pct_to_a_reference", "n_unassigned_at_95pct",
              "unassigned_nearest_reference_species",
              "unassigned_best_ani_range_pct",
              "unassigned_genomes_span_n_clusters"):
        print(f"  {k}: {ani[k]}")


if __name__ == "__main__":
    main()
