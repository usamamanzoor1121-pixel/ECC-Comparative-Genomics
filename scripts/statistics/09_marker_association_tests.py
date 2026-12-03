#!/usr/bin/env python3
"""Stage 9 - prevalence and pairwise-association statistics for the panel.

Four conventions are applied throughout.

 (i)   Unbounded odds ratios. Where a cell of a contingency table is zero
       the odds ratio is unbounded above. The conditional maximum-likelihood
       odds ratio and its exact (Cornfield) confidence interval are
       reported; when a zero margin makes the estimate unbounded this is
       stated and a one-sided bound given, with a clearly labelled
       Haldane-Anscombe estimate as a sensitivity value only.
 (ii)  Uncertainty. Every odds ratio carries a 95% interval and every
       prevalence a Wilson score interval.
 (iii) Multiple testing. The testing family and the number of hypotheses are
       stated for each correction: Bonferroni for the confirmatory family of
       panel pairs, Benjamini-Hochberg for exploratory sets. The families
       are corrected separately and never pooled.
 (iv)  Dependence on the presence-call definition. Every test is repeated
       under every calling scheme built in stages 5 and 7, so that a finding
       which is a property of ECC biology can be told apart from one which
       is a property of the keyword-to-family mapping.

A simulation-based sensitivity analysis quantifies what effect size the CDI
question could have detected at the observed margins, in place of an appeal
to low power.

Inputs (read-only):
  data/processed/presence_matrix_scheme_{A,B,C,D,D_pure,E}.csv
  $ECC_DATA_ROOT/intermediate/jaccard_pangenome.csv.gz         (stage 11)
  $ECC_DATA_ROOT/output/table_fisher_pairwise.csv
      pairwise Fisher results of the baseline implementation
Outputs:
  tables/main/marker_prevalence_by_scheme.csv
  tables/main/marker_associations_scheme_A.csv
  tables/main/priority_associations_all_schemes.csv
  tables/supplementary/S10_pairwise_associations_all_schemes.csv
  tables/supplementary/S11_cdi_sensitivity_simulation.csv
  tables/supplementary/S12_baseline_estimator_comparison.csv
  tables/supplementary/S25_deduplication_sensitivity.csv
  results/marker_associations/statistics.json
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result, table                # noqa: E402

INT = DATA / "intermediate"
# pairwise Fisher results of the baseline implementation, for estimator
# comparison
BASE_FISHER = DATA / "output/table_fisher_pairwise.csv"

SEED = 42
ALPHA = 0.05

SCHEMES = {
    "A_single_cluster": "presence_matrix_scheme_A.csv",
    "B_curated_family": "presence_matrix_scheme_B.csv",
    "C_gene_annotation": "presence_matrix_scheme_C.csv",
    "D_function_closure": "presence_matrix_scheme_D.csv",
    "Dpure_function_closure": "presence_matrix_scheme_D_pure.csv",
    "E_protein_domain": "presence_matrix_scheme_E.csv",
}

PRIORITY_PAIRS = [
    ("Hemagglutinin", "Flagellin_structural"),
    ("T6SS_TssG", "Flagellin_structural"),
    ("SrfA_family", "SrfC_Virulence"),
    ("Hemagglutinin", "CDI_Toxin"),
]


def wilson(k: int, n: int, alpha: float = ALPHA) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    z = stats.norm.ppf(1 - alpha / 2)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - h) / d), min(1.0, (c + h) / d))


def pair_stats(x: np.ndarray, y: np.ndarray) -> dict:
    """Complete 2x2 analysis of two binary vectors."""
    a = int(np.sum((x == 1) & (y == 1)))
    b = int(np.sum((x == 1) & (y == 0)))
    c = int(np.sum((x == 0) & (y == 1)))
    d = int(np.sum((x == 0) & (y == 0)))
    table = [[a, b], [c, d]]
    out = {"both_present": a, "gene1_only": b, "gene2_only": c,
           "neither": d, "n": a + b + c + d}

    row_degenerate = (a + b == 0) or (c + d == 0)
    col_degenerate = (a + c == 0) or (b + d == 0)
    out["estimable"] = not (row_degenerate or col_degenerate)

    if not out["estimable"]:
        out.update({
            "or_conditional_mle": np.nan, "or_ci_low": np.nan,
            "or_ci_high": np.nan, "fisher_p": 1.0,
            "or_haldane_anscombe": np.nan,
            "estimability_note": ("one variable is constant in this sample; "
                                  "no association is estimable"),
        })
        return out

    res = odds_ratio(table, kind="conditional")
    ci = res.confidence_interval(confidence_level=1 - ALPHA)
    _, p = stats.fisher_exact(table)
    ha = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    zero_cell = min(a, b, c, d) == 0
    out.update({
        "or_conditional_mle": float(res.statistic),
        "or_ci_low": float(ci.low),
        "or_ci_high": float(ci.high),
        "fisher_p": float(p),
        "or_haldane_anscombe": float(ha),
        "zero_cell_present": bool(zero_cell),
        "estimability_note": (
            "zero cell: the conditional MLE is unbounded in one direction; "
            "the exact interval gives a one-sided bound and the "
            "Haldane-Anscombe value is a sensitivity estimate only"
            if zero_cell else ""),
    })
    return out


def analyse_scheme(mat: pd.DataFrame, label: str) -> pd.DataFrame:
    genes = [g for g in mat.columns]
    rows = []
    for g1, g2 in itertools.combinations(genes, 2):
        s = pair_stats(mat[g1].to_numpy(), mat[g2].to_numpy())
        s.update({"scheme": label, "gene1": g1, "gene2": g2})
        rows.append(s)
    df = pd.DataFrame(rows)
    # Family 1: every unordered pair, including pairs in which
    # one gene is invariant and no association can exist.
    n_all = len(df)
    df["n_hypotheses_all_pairs"] = n_all
    df["p_bonferroni_all_pairs"] = np.minimum(1.0, df.fisher_p * n_all)
    # Family 2 (pre-specified here): only pairs for which an association is
    # estimable. Including structurally degenerate pairs in the denominator
    # makes the correction arbitrarily conservative.
    n_est = int(df.estimable.sum())
    df["n_hypotheses_estimable_pairs"] = n_est
    df["p_bonferroni_estimable"] = np.where(
        df.estimable, np.minimum(1.0, df.fisher_p * max(n_est, 1)), np.nan)
    df["p_bh_fdr_estimable"] = np.nan
    if n_est:
        df.loc[df.estimable, "p_bh_fdr_estimable"] = multipletests(
            df.loc[df.estimable, "fisher_p"], method="fdr_bh")[1]
    df["p_bonferroni"] = df.p_bonferroni_all_pairs
    df["p_bh_fdr"] = multipletests(df.fisher_p, method="fdr_bh")[1]
    df["significant_bonferroni_0.05"] = df.p_bonferroni_all_pairs < ALPHA
    df["significant_bonferroni_estimable_0.05"] = (
        df.p_bonferroni_estimable < ALPHA)
    df["significant_bh_0.05"] = df.p_bh_fdr < ALPHA
    return df


def min_attainable_fisher_p(n: int, n_rare: int, n_partner: int) -> dict:
    """Smallest two-sided Fisher p obtainable with these fixed margins.

    With only a handful of rare-gene-positive genomes the test may be unable
    to reach a corrected significance threshold for ANY true effect size.
    Both extreme allocations of the rare gene are evaluated.
    """
    best = None
    for k in (0, min(n_rare, n_partner)):
        a = k
        b = n_rare - a
        c = n_partner - a
        d = n - n_rare - c
        if min(a, b, c, d) < 0:
            continue
        _, p = stats.fisher_exact([[a, b], [c, d]])
        if best is None or p < best[0]:
            best = (float(p), [[a, b], [c, d]])
    return {"min_two_sided_fisher_p": best[0],
            "extreme_table": best[1],
            "reachable_at_alpha_0.05": best[0] < ALPHA,
            "reachable_at_bonferroni_136": best[0] < ALPHA / 136}


def cdi_sensitivity(n: int, n_cdi: int, p_other: float,
                    n_sim: int = 20_000) -> pd.DataFrame:
    """What true odds ratios could be detected with n_cdi positive genomes?

    Simulates a 2x2 table with the observed marginal for the rare gene and a
    specified true OR against the second gene, and records how often Fisher's
    exact test reaches nominal and Bonferroni-corrected significance.
    """
    rng = np.random.default_rng(SEED)
    rows = []
    for true_or in (0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2, 5, 10, 20, 50):
        # odds of carrying gene 2 among rare-gene carriers
        odds_other = p_other / (1 - p_other)
        odds_exposed = true_or * odds_other
        p_exposed = odds_exposed / (1 + odds_exposed)
        hit_nominal = hit_bonf = 0
        for _ in range(n_sim):
            k1 = rng.binomial(n_cdi, p_exposed)
            k0 = rng.binomial(n - n_cdi, p_other)
            table = [[k1, n_cdi - k1], [k0, n - n_cdi - k0]]
            _, p = stats.fisher_exact(table)
            if p < ALPHA:
                hit_nominal += 1
            if p < ALPHA / 136:
                hit_bonf += 1
        rows.append({
            "n_genomes": n, "n_rare_gene_positive": n_cdi,
            "prevalence_of_partner_gene": round(p_other, 4),
            "true_odds_ratio": true_or,
            "power_nominal_alpha_0.05": round(hit_nominal / n_sim, 4),
            "power_bonferroni_136_tests": round(hit_bonf / n_sim, 4),
            "n_simulations": n_sim,
        })
    return pd.DataFrame(rows)


def deduplicate(jaccard_path: Path, genomes: list[str],
                threshold: float) -> tuple[list[str], list[str]]:
    """Greedy removal of near-duplicate genomes above a Jaccard threshold.

    The 148 assemblies are not independent observations: two are the same
    strain and several pairs have near-identical gene content. Fisher's exact
    test assumes independence, so the associations are re-tested on a reduced
    set in which no retained pair exceeds the threshold. Genomes are walked in
    a fixed order so the result is deterministic; this tests sensitivity to
    near-duplicates, not biological causality.
    """
    sim = pd.read_csv(jaccard_path, index_col=0)
    sim = sim.reindex(index=genomes, columns=genomes)
    M = sim.to_numpy()
    keep: list[str] = []
    dropped: list[str] = []
    excluded: set[str] = set()
    for i, gi in enumerate(genomes):
        if gi in excluded:
            continue
        keep.append(gi)
        for j in range(i + 1, len(genomes)):
            if M[i, j] >= threshold and genomes[j] not in excluded:
                excluded.add(genomes[j])
                dropped.append(genomes[j])
    return keep, dropped


def main() -> None:
    mats = {}
    for label, fname in SCHEMES.items():
        p = PROC / fname
        if p.exists():
            mats[label] = pd.read_csv(p, index_col=0)
            print(f"[09] {label}: {mats[label].shape[1]} genes, "
                  f"{mats[label].shape[0]} genomes")
        else:
            print(f"[09] MISSING {p}")

    # ---- prevalence ------------------------------------------------------
    prev_rows = []
    for label, m in mats.items():
        n = len(m)
        for g in m.columns:
            k = int(m[g].sum())
            lo, hi = wilson(k, n)
            prev_rows.append({
                "scheme": label, "gene": g, "n_present": k, "n_absent": n - k,
                "n": n, "prevalence_pct": round(100 * k / n, 2),
                "wilson_ci_low_pct": round(100 * lo, 2),
                "wilson_ci_high_pct": round(100 * hi, 2),
                "ppanggolin_style_class": (
                    "core (>=97%)" if k / n >= 0.97 else
                    "shell (15-97%)" if k / n >= 0.15 else "rare (<15%)"),
            })
    prev = pd.DataFrame(prev_rows)
    prev.to_csv(table("marker_prevalence_by_scheme.csv"), index=False)
    print(f"[09] wrote {table('marker_prevalence_by_scheme.csv')}")

    # ---- pairwise associations under every scheme ------------------------
    allpairs = []
    for label, m in mats.items():
        df = analyse_scheme(m, label)
        allpairs.append(df)
        print(f"[09] {label}: {len(df)} pairs, "
              f"{int(df['significant_bonferroni_0.05'].sum())} Bonferroni-significant, "
              f"{int((~df.estimable).sum())} not estimable")
    allp = pd.concat(allpairs, ignore_index=True)
    allp.to_csv(table("S10_pairwise_associations_all_schemes.csv"), index=False)

    A = allp[allp.scheme == "A_single_cluster"].copy()
    A.sort_values("fisher_p").to_csv(
        table("marker_associations_scheme_A.csv"), index=False)

    # ---- estimator comparison against the baseline implementation ---
    pub = pd.read_csv(BASE_FISHER)
    pub_key = {tuple(sorted((r.protein_1, r.protein_2))): r
               for r in pub.itertuples()}
    cmp_rows = []
    for r in A.itertuples():
        key = tuple(sorted((r.gene1, r.gene2)))
        p = pub_key.get(key)
        if p is None:
            continue
        cmp_rows.append({
            "gene1": r.gene1, "gene2": r.gene2,
            "baseline_both": p.both_present,
            "recomputed_both": r.both_present,
            "cells_match": (sorted([p.both_present, p.p1_only, p.p2_only,
                                    p.both_absent])
                            == sorted([r.both_present, r.gene1_only,
                                       r.gene2_only, r.neither])),
            "baseline_p": p.p_value, "recomputed_p": round(r.fisher_p, 8),
            "p_abs_diff": abs(float(p.p_value) - r.fisher_p),
            "baseline_or": p.odds_ratio,
            "recomputed_or_conditional_mle": r.or_conditional_mle,
            "recomputed_or_ci": f"{r.or_ci_low:.3g}-{r.or_ci_high:.3g}"
            if r.estimable else "not estimable",
        })
    cmp = pd.DataFrame(cmp_rows)
    cmp.to_csv(table("S12_baseline_estimator_comparison.csv"), index=False)
    print(f"[09] baseline pairs reproduced: "
          f"{int(cmp.cells_match.sum())}/{len(cmp)} contingency tables identical; "
          f"max |dp| = {cmp.p_abs_diff.max():.2e}")

    # ---- priority pairs across schemes -----------------------------------
    print("\n--- priority pairs across calling schemes ---")
    prio_rows = []
    alias = {
        "Hemagglutinin": ["Hemagglutinin", "Hemagglutinin_TPS",
                          "TPS_or_haemagglutinin_repeat"],
        "Flagellin_structural": ["Flagellin_structural", "Flagellin_domain"],
        "T6SS_TssG": ["T6SS_TssG", "TssG_domain", "T6SS_core"],
        "SrfA_family": ["SrfA_family", "SrfA_domain"],
        "SrfC_Virulence": ["SrfC_Virulence"],
        # CDI is deliberately NOT aliased to CDI_effector: the CDI-effector and
        # hemagglutinin/TPS targets resolve to overlapping gene families, so an
        # association between them is not measurable with these annotations.
        # CDI_system_any is used instead, and the exclusion is recorded below.
        "CDI_Toxin": ["CDI_Toxin", "CDI_system_any", "CdiA_CT_domain"],
    }
    # (priority pair, scheme) combinations that are not tested, with the reason
    PRIORITY_EXCLUSIONS = {
        ("Hemagglutinin x CDI_Toxin", "Dpure_function_closure"):
            ("the hemagglutinin/TPS and CDI targets resolve to overlapping "
             "gene families under family closure, so no independent "
             "association between them is measurable; the pair is reported "
             "only under the single-cluster call, where the targets are disjoint "
             "by construction"),
        ("Hemagglutinin x CDI_Toxin", "D_function_closure"):
            ("the hemagglutinin/TPS and CDI targets resolve to overlapping "
             "gene families at function level, so no independent association "
             "between them is measurable; the pair is reported only under the "
             "single-cluster call, where the targets are disjoint by construction"),
    }
    for g1, g2 in PRIORITY_PAIRS:
        for label, m in mats.items():
            key = (f"{g1} x {g2}", label)
            if key in PRIORITY_EXCLUSIONS:
                prio_rows.append({
                    "priority_pair": key[0], "scheme": label,
                    "column1": "", "column2": "", "estimable": False,
                    "estimability_note": "EXCLUDED BY DESIGN: "
                                         + PRIORITY_EXCLUSIONS[key]})
                print(f"  {g1[:18]:<18} x {g2[:18]:<18} {label:<20} "
                      f"EXCLUDED BY DESIGN (overlapping target definitions)")
                continue
            c1 = next((c for c in alias[g1] if c in m.columns), None)
            c2 = next((c for c in alias[g2] if c in m.columns), None)
            if c1 is None or c2 is None:
                continue
            s = pair_stats(m[c1].to_numpy(), m[c2].to_numpy())
            n_tests = len(list(itertools.combinations(m.columns, 2)))
            s.update({"priority_pair": f"{g1} x {g2}", "scheme": label,
                      "column1": c1, "column2": c2,
                      "p_bonferroni": min(1.0, s["fisher_p"] * n_tests),
                      "n_hypotheses_in_family": n_tests})
            prio_rows.append(s)
            ors = (f"{s['or_conditional_mle']:.2f} "
                   f"[{s['or_ci_low']:.2f}, {s['or_ci_high']:.2f}]"
                   if s["estimable"] and np.isfinite(s["or_conditional_mle"])
                   else ("unbounded" if s["estimable"] else "not estimable"))
            print(f"  {g1[:18]:<18} x {g2[:18]:<18} {label:<20} "
                  f"{c1[:26]:<26}/{c2[:22]:<22} "
                  f"a={s['both_present']:>3} b={s['gene1_only']:>3} "
                  f"c={s['gene2_only']:>3} d={s['neither']:>3}  OR={ors:<28} "
                  f"p={s['fisher_p']:.3g} pB={s['p_bonferroni']:.3g}")
    prio = pd.DataFrame(prio_rows)
    prio.to_csv(table("priority_associations_all_schemes.csv"), index=False)

    # ---- de-duplication sensitivity analysis ------------------------------
    print("\n[09] clonal de-duplication sensitivity analysis ...")
    jac = INT / "jaccard_pangenome.csv.gz"
    dedup_rows: list[dict] = []
    dedup_meta: dict = {}
    if jac.exists():
        base = mats["A_single_cluster"]
        genomes = list(base.index)
        for thr in (0.99, 0.95):
            keep, dropped = deduplicate(jac, genomes, thr)
            sub = base.loc[keep]
            dedup_meta[f"threshold_{thr}"] = {
                "n_retained": len(keep), "n_dropped": len(dropped),
                "dropped_genomes": dropped}
            for g1, g2 in PRIORITY_PAIRS[:3]:
                s = pair_stats(sub[g1].to_numpy(), sub[g2].to_numpy())
                s.update({"jaccard_threshold": thr, "gene1": g1, "gene2": g2,
                          "n_genomes_retained": len(keep),
                          "n_genomes_dropped": len(dropped)})
                dedup_rows.append(s)
            print(f"    threshold {thr}: {len(keep)} genomes retained, "
                  f"{len(dropped)} dropped")
        # the full-data values, for side-by-side comparison
        for g1, g2 in PRIORITY_PAIRS[:3]:
            s = pair_stats(base[g1].to_numpy(), base[g2].to_numpy())
            s.update({"jaccard_threshold": "none (all 148)", "gene1": g1,
                      "gene2": g2, "n_genomes_retained": len(base),
                      "n_genomes_dropped": 0})
            dedup_rows.append(s)
        dd = pd.DataFrame(dedup_rows)
        dd = dd[["jaccard_threshold", "gene1", "gene2", "n_genomes_retained",
                 "n_genomes_dropped", "both_present", "gene1_only",
                 "gene2_only", "neither", "estimable", "or_conditional_mle",
                 "or_ci_low", "or_ci_high", "fisher_p", "estimability_note"]]
        dd.to_csv(table("S25_deduplication_sensitivity.csv"), index=False)
        print(f"[09] wrote {table('S25_deduplication_sensitivity.csv')}")
        for r in dd.itertuples():
            ors = (f"{r.or_conditional_mle:.2f}"
                   if np.isfinite(r.or_conditional_mle) else "unbounded")
            print(f"    {str(r.jaccard_threshold):<16} {r.gene1[:18]:<18} x "
                  f"{r.gene2[:20]:<20} n={r.n_genomes_retained:>3} "
                  f"OR={ors:<10} p={r.fisher_p:.3g}")
    else:
        print(f"[09] de-duplication skipped: {jac} not found "
              "(run 11_clustering_jaccard.py first)")

    # ---- CDI sensitivity simulation --------------------------------------
    print("\n[09] CDI sensitivity simulation ...")
    mA = mats["A_single_cluster"]
    sens = cdi_sensitivity(n=len(mA), n_cdi=int(mA["CDI_Toxin"].sum()),
                           p_other=float(mA["Hemagglutinin"].mean()))
    sens.to_csv(table("S11_cdi_sensitivity_simulation.csv"), index=False)
    print(sens.to_string(index=False))

    minp = min_attainable_fisher_p(
        n=len(mA), n_rare=int(mA["CDI_Toxin"].sum()),
        n_partner=int(mA["Hemagglutinin"].sum()))
    print("\n[09] smallest two-sided Fisher p attainable for "
          "CDI_Toxin x Hemagglutinin with the observed margins: "
          f"{minp['min_two_sided_fisher_p']:.4g}  "
          f"(Bonferroni threshold 0.05/136 = {ALPHA / 136:.3g}; "
          f"reachable = {minp['reachable_at_bonferroni_136']})")

    report = {
        "alpha": ALPHA,
        "schemes_analysed": list(mats),
        "odds_ratio_estimator": ("conditional maximum likelihood (Fisher "
                                 "noncentral hypergeometric) with exact "
                                 "Cornfield confidence interval; "
                                 "Haldane-Anscombe reported only as a "
                                 "labelled sensitivity value"),
        "multiple_testing": {
            "confirmatory_family": ("all unordered pairs of panel genes within "
                                    "one calling scheme; Bonferroni"),
            "exploratory": "Benjamini-Hochberg FDR over the same family",
            "n_hypotheses_per_scheme": {
                lab: len(list(itertools.combinations(m.columns, 2)))
                for lab, m in mats.items()},
            "note": ("each testing family is corrected separately and "
                     "named; the 136 panel pairs, the 9 k-means "
                     "chi-square tests, the 12 within-cluster "
                     "re-tests and the scheme comparisons are "
                     "distinct families and are not pooled"),
        },
        "reproduction_of_baseline_pairs": {
            "n_pairs_compared": int(len(cmp)),
            "contingency_tables_identical": int(cmp.cells_match.sum()),
            "max_abs_p_difference": float(cmp.p_abs_diff.max()),
        },
        "significant_pairs_by_scheme": {
            lab: allp[(allp.scheme == lab)
                      & allp["significant_bonferroni_0.05"]]
                 [["gene1", "gene2", "both_present", "gene1_only",
                   "gene2_only", "neither", "or_conditional_mle",
                   "or_ci_low", "or_ci_high", "fisher_p", "p_bonferroni"]]
                 .to_dict("records")
            for lab in mats},
        "non_estimable_pairs_by_scheme": {
            lab: int((~allp[allp.scheme == lab].estimable).sum())
            for lab in mats},
        "cdi_sensitivity_simulation": sens.to_dict("records"),
        "deduplication_sensitivity": {
            "rationale": ("the 148 assemblies are not independent: two are the "
                          "same strain (ATCC 13047) and several pairs have "
                          "near-identical gene content. Fisher's exact test "
                          "assumes independence, so the three associations "
                          "were re-tested after greedy removal of "
                          "near-duplicates. This tests sensitivity to "
                          "near-duplicate genomes, not biological causality"),
            "thresholds": dedup_meta,
            "results": dedup_rows,
        },
        "cdi_minimum_attainable_p": minp,
        "priority_pairs_excluded_by_design": [
            {"priority_pair": k[0], "scheme": k[1], "reason": v}
            for k, v in PRIORITY_EXCLUSIONS.items()],
        "significant_pairs_estimable_family_by_scheme": {
            lab: allp[(allp.scheme == lab)
                      & allp["significant_bonferroni_estimable_0.05"]
                        .fillna(False)]
                 [["gene1", "gene2", "both_present", "gene1_only",
                   "gene2_only", "neither", "or_conditional_mle",
                   "or_ci_low", "or_ci_high", "fisher_p",
                   "n_hypotheses_estimable_pairs", "p_bonferroni_estimable"]]
                 .to_dict("records")
            for lab in mats},
    }
    (result("statistics.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(f"\n[09] wrote {result('statistics.json')}")


if __name__ == "__main__":
    main()
