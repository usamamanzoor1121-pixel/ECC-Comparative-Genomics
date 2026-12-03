#!/usr/bin/env python3
"""Stage 11 - accessory-genome structure: cluster validation and similarity.

Three things decide whether a clustering of accessory gene content means
anything, and all three are tested.

 1. Metric. K-means minimises Euclidean distance, which is not what binary
    presence/absence data call for. It is computed here for comparability
    and then compared with hierarchical clustering on Jaccard and Hamming
    distances, which are defined for binary data. K is scanned from 2 to 6
    with silhouette scores computed on the matching metric.
 2. Stability. Cluster membership is tested against random initialisation
    (many seeds, adjusted Rand index between runs) and against resampling of
    genomes (Hennig-style bootstrap recovery).
 3. Circularity. The same genes generate the clusters and are then tested
    for differing between them. The dependence is quantified by
    cross-tabulating clusters against the hemagglutinin / flagellin / TssG
    profile and by re-clustering with those genes removed.

Jaccard similarity is recomputed on the full panel, on the variable panel
genes only, and on the whole 23,657-family pan-genome, so that what a high
mean similarity actually measures is visible.

Inputs (read-only):
  data/processed/presence_matrix_scheme_A.csv
  data/processed/presence_matrix_scheme_D.csv
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/exports/
      gene_presence_absence.Rtab
  $ECC_DATA_ROOT/output/strain_clusters.csv      baseline K-means assignment
Outputs:
  tables/supplementary/S15_cluster_validation.csv
  tables/supplementary/S16_jaccard_summary.csv
  tables/supplementary/S17_cluster_chisquare.csv
  $ECC_DATA_ROOT/intermediate/jaccard_pangenome.csv.gz
  results/marker_associations/clustering_jaccard.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import chi2_contingency
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result, table                # noqa: E402

INT = DATA / "intermediate"
RTAB = (DATA / "output/pangenome/ppanggolin_148_results/exports/"
        "gene_presence_absence.Rtab")
# baseline K-means assignment, for comparison with the reproduced one
BASE_CLUST = DATA / "output/strain_clusters.csv"
INT.mkdir(parents=True, exist_ok=True)

SEED = 42
N_SEEDS = 50
N_BOOT = 200
DRIVER_GENES = ["Hemagglutinin", "Flagellin_structural", "T6SS_TssG"]


def cluster_sets(labels: np.ndarray) -> list[set[int]]:
    return [set(np.flatnonzero(labels == k)) for k in np.unique(labels)]


def jaccard_recovery(ref: np.ndarray, new: np.ndarray,
                     subset: np.ndarray) -> float:
    """Mean best-match Jaccard recovery of reference clusters (Hennig 2007)."""
    best = []
    for s in cluster_sets(ref):
        s = s & set(subset.tolist())
        if not s:
            continue
        vals = []
        for t in cluster_sets(new):
            t = {subset[i] for i in t}
            inter = len(s & t)
            union = len(s | t)
            vals.append(inter / union if union else 0.0)
        best.append(max(vals) if vals else 0.0)
    return float(np.mean(best)) if best else float("nan")


def evaluate(X: np.ndarray, label: str) -> list[dict]:
    rows = []
    n = X.shape[0]
    variable = X[:, X.std(axis=0) > 0]
    d_jac = pdist(variable, metric="jaccard")
    d_ham = pdist(variable, metric="hamming")
    d_euc = pdist(X, metric="euclidean")
    for k in range(2, 7):
        # K-means for comparability (Euclidean on the binary matrix)
        km = KMeans(n_clusters=k, n_init=20, random_state=SEED).fit(X)
        lab_km = km.labels_
        # hierarchical on binary-appropriate metrics
        lab_jac = fcluster(linkage(d_jac, method="average"), k,
                           criterion="maxclust")
        lab_ham = fcluster(linkage(d_ham, method="average"), k,
                           criterion="maxclust")
        # seed stability of K-means
        labs = [KMeans(n_clusters=k, n_init=1,
                       random_state=SEED + s).fit(X).labels_
                for s in range(N_SEEDS)]
        aris = [adjusted_rand_score(labs[i], labs[j])
                for i in range(len(labs)) for j in range(i + 1, len(labs))]
        # resampling stability of K-means
        rng = np.random.default_rng(SEED)
        recov = []
        for _ in range(N_BOOT):
            idx = rng.choice(n, size=int(0.8 * n), replace=False)
            lab_b = KMeans(n_clusters=k, n_init=20,
                           random_state=SEED).fit(X[idx]).labels_
            full = np.full(n, -1)
            full[idx] = lab_b
            recov.append(jaccard_recovery(lab_km, full[idx], idx))
        rows.append({
            "matrix": label, "k": k,
            "kmeans_sizes": ";".join(str(int(c)) for c in
                                     np.bincount(lab_km, minlength=k)),
            "silhouette_euclidean_kmeans": round(float(
                silhouette_score(squareform(d_euc), lab_km,
                                 metric="precomputed")), 4) if k < n else np.nan,
            "silhouette_jaccard_kmeans": round(float(
                silhouette_score(squareform(d_jac), lab_km,
                                 metric="precomputed")), 4),
            "silhouette_jaccard_hclust": round(float(
                silhouette_score(squareform(d_jac), lab_jac,
                                 metric="precomputed")), 4),
            "silhouette_hamming_hclust": round(float(
                silhouette_score(squareform(d_ham), lab_ham,
                                 metric="precomputed")), 4),
            "hclust_jaccard_sizes": ";".join(
                str(int(c)) for c in np.bincount(lab_jac)[1:]),
            "ari_kmeans_vs_hclust_jaccard": round(
                float(adjusted_rand_score(lab_km, lab_jac)), 4),
            "kmeans_seed_stability_mean_ari": round(float(np.mean(aris)), 4),
            "kmeans_seed_stability_min_ari": round(float(np.min(aris)), 4),
            "kmeans_bootstrap_jaccard_recovery_mean": round(
                float(np.mean(recov)), 4),
            "kmeans_bootstrap_jaccard_recovery_min": round(
                float(np.min(recov)), 4),
            "inertia": round(float(km.inertia_), 4),
        })
    return rows


def main() -> None:
    A = pd.read_csv(PROC / "presence_matrix_scheme_A.csv", index_col=0)
    D = pd.read_csv(PROC / "presence_matrix_scheme_D.csv", index_col=0)
    genomes = A.index.tolist()
    XA = A.to_numpy(float)

    print("[11] evaluating K = 2..6 under several metrics ...")
    rows = evaluate(XA, "schemeA_full_panel")
    XA_nodriver = A.drop(columns=DRIVER_GENES).to_numpy(float)
    rows += evaluate(XA_nodriver, "schemeA_drivers_removed")
    rows += evaluate(D.to_numpy(float), "schemeD_function_closure")
    cv = pd.DataFrame(rows)
    cv.to_csv(table("S15_cluster_validation.csv"), index=False)
    print(cv.to_string(index=False))

    # ---- K-means partition of the marker matrix -------------------------
    km3 = KMeans(n_clusters=3, n_init=20, random_state=SEED).fit(XA)
    repro = pd.Series(km3.labels_, index=genomes)
    pub = None
    pub_agree = None
    if BASE_CLUST.exists():
        pc = pd.read_csv(BASE_CLUST, index_col=0)
        col = next((c for c in pc.columns if "clust" in c.lower()), pc.columns[0])
        pub = pc[col]
        shared = [g for g in genomes if g in pub.index]
        pub_agree = {
            "n_shared_genomes": len(shared),
            "baseline_sizes": pub.loc[shared].value_counts().sort_index()
                                  .to_dict(),
            "reproduced_sizes": repro.loc[shared].value_counts().sort_index()
                                     .to_dict(),
            "adjusted_rand_index": round(float(adjusted_rand_score(
                pub.loc[shared], repro.loc[shared])), 4),
        }
        print("[11] baseline vs reproduced K=3:",
              json.dumps(pub_agree, default=str))

    # ---- circularity: clusters vs the three driver genes ----------------
    profile = A[DRIVER_GENES].astype(str).agg("".join, axis=1)
    ct = pd.crosstab(repro, profile)
    print("\n[11] K=3 clusters x hemagglutinin/flagellin/TssG profile")
    print(ct.to_string())
    # how well the three genes alone predict cluster membership
    perfect = bool((ct > 0).sum(axis=0).max() == 1)
    km3_nodriver = KMeans(n_clusters=3, n_init=20,
                          random_state=SEED).fit(XA_nodriver)
    ari_nodriver = float(adjusted_rand_score(km3.labels_, km3_nodriver.labels_))

    # chi-square of each gene across clusters, corrected as its own family
    chi_rows = []
    for g in A.columns:
        tab = pd.crosstab(repro, A[g])
        if tab.shape[1] < 2:
            chi_rows.append({"gene": g, "chi2": np.nan, "p_value": np.nan,
                             "dof": np.nan,
                             "note": "invariant gene; test not defined"})
            continue
        chi2, p, dof, _ = chi2_contingency(tab)
        chi_rows.append({"gene": g, "chi2": round(float(chi2), 4),
                         "p_value": float(p), "dof": int(dof),
                         "note": "gene used to build the clusters"
                         if g in DRIVER_GENES else ""})
    chi = pd.DataFrame(chi_rows)
    ok = chi.p_value.notna()
    chi.loc[ok, "n_hypotheses"] = int(ok.sum())
    chi.loc[ok, "p_bonferroni"] = np.minimum(1.0, chi.loc[ok, "p_value"]
                                             * int(ok.sum()))
    chi.loc[ok, "p_bh_fdr"] = multipletests(chi.loc[ok, "p_value"],
                                            method="fdr_bh")[1]
    chi.to_csv(table("S17_cluster_chisquare.csv"), index=False)

    # ---- Jaccard similarity ---------------------------------------------
    print("\n[11] Jaccard similarity ...")
    def jac_summary(mat: np.ndarray, name: str) -> dict:
        d = pdist(mat, metric="jaccard")
        sim = 1 - d
        return {"set": name, "n_features": int(mat.shape[1]),
                "n_pairs": int(len(sim)),
                "mean": round(float(np.mean(sim)), 4),
                "sd": round(float(np.std(sim, ddof=1)), 4),
                "min": round(float(np.min(sim)), 4),
                "q25": round(float(np.percentile(sim, 25)), 4),
                "median": round(float(np.median(sim)), 4),
                "q75": round(float(np.percentile(sim, 75)), 4),
                "max": round(float(np.max(sim)), 4),
                "pct_pairs_identical": round(
                    100 * float(np.mean(sim == 1.0)), 2)}

    # this label is matched verbatim by the figure script's row selector in
    # scripts/visualisation/16_make_figures.py; keep the two in step
    jac_rows = [jac_summary(XA, "17-target panel")]
    var_cols = [c for c in A.columns if 0 < A[c].sum() < len(A)]
    jac_rows.append(jac_summary(A[var_cols].to_numpy(float),
                                f"variable panel genes only ({len(var_cols)})"))
    jac_rows.append(jac_summary(A[DRIVER_GENES].to_numpy(float),
                                "three driver genes only"))

    print("[11] loading Rtab for whole-pan-genome Jaccard ...")
    rtab = pd.read_csv(RTAB, sep="\t", index_col=0)
    pres = (rtab[genomes].to_numpy() > 0).T.astype(np.int8)
    jac_rows.append(jac_summary(pres, "whole pan-genome (23,657 families)"))

    part = {}
    for name in ("persistent", "shell", "cloud"):
        p = (ROOT / "output/pangenome/ppanggolin_148_results/exports/"
             f"partitions/{name}.txt")
        fams = [ln.strip() for ln in p.read_text().splitlines() if ln.strip()]
        keep = rtab.index.isin(fams)
        part[name] = keep
        jac_rows.append(jac_summary(pres[:, keep],
                                    f"{name} families ({int(keep.sum())})"))
    acc = part["shell"] | part["cloud"]
    jac_rows.append(jac_summary(pres[:, acc],
                                f"accessory = shell + cloud ({int(acc.sum())})"))
    js = pd.DataFrame(jac_rows)
    js.to_csv(table("S16_jaccard_summary.csv"), index=False)
    print(js.to_string(index=False))

    sim_full = 1 - squareform(pdist(pres, metric="jaccard"))
    pd.DataFrame(sim_full, index=genomes, columns=genomes).to_csv(
        INT / "jaccard_pangenome.csv.gz", compression="gzip")

    # most-similar genome pairs (near-duplicate detection)
    iu = np.triu_indices(len(genomes), 1)
    simv = sim_full[iu]
    order = np.argsort(simv)[::-1][:10]
    top = [{"genome1": genomes[iu[0][i]], "genome2": genomes[iu[1][i]],
            "pangenome_jaccard": round(float(simv[i]), 4)} for i in order]

    report = {
        "kmeans_reproduction": pub_agree,
        "cluster_validation": cv.to_dict("records"),
        "circularity": {
            "k3_cluster_by_driver_profile_crosstab": ct.to_dict(),
            "each_driver_profile_maps_to_exactly_one_cluster": perfect,
            "n_distinct_driver_profiles": int(profile.nunique()),
            "ari_k3_with_vs_without_driver_genes": round(ari_nodriver, 4),
            "interpretation": (
                "the clusters are a re-encoding of the three variable genes; "
                "a chi-square test of those genes across the clusters cannot "
                "be independent confirmation of their pairwise associations"),
        },
        "cluster_chisquare": chi.to_dict("records"),
        "jaccard": js.to_dict("records"),
        "most_similar_genome_pairs": top,
        "baseline_values_for_comparison": {
            "kmeans_k": 3, "cluster_sizes": [78, 46, 24],
            "mean_panel_jaccard": 0.91, "panel_jaccard_range": [0.64, 1.00]},
    }
    (result("clustering_jaccard.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(f"\n[11] wrote {result('clustering_jaccard.json')}")
    print("[11] top-10 most similar genome pairs (whole pan-genome Jaccard):")
    for t in top:
        print(f"    {t['pangenome_jaccard']:.4f}  {t['genome1']}  {t['genome2']}")


if __name__ == "__main__":
    main()
