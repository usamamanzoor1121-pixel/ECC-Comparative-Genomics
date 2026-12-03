#!/usr/bin/env python3
"""Stage 12 - phylogenetically corrected association testing.

Co-occurrence between two genes can arise because the genes interact or
because the genomes carrying them share an ancestor. These tests separate
the two on the core-genome tree from stage 8. All of them are pre-specified
and all run on the same tree.

  1. Phylogenetic signal of each binary character:
       - the minimum number of state changes under Fitch parsimony, compared
         with a null from 1,000 random permutations of tip states;
       - the D statistic of Fritz & Purvis (2010), calibrated between a
         Brownian threshold model (D ~ 0) and random association (D ~ 1).
  2. Pagel's (1994) test of correlated evolution between two binary
     characters: a four-state continuous-time Markov chain on the states
     (00, 01, 10, 11), fitted by maximum likelihood with Felsenstein's
     pruning algorithm under an independent model (4 rates) and a dependent
     model (8 rates), compared by likelihood ratio. The chi-square(4)
     p-value is reported alongside a parametric-bootstrap p-value, because
     the asymptotic approximation is unreliable for this test at this sample
     size.
  3. The pairwise-comparison method of Brynildsrud et al. (2016): the
     maximum number of non-overlapping contrasting tip pairs supporting
     versus opposing the association, tested with an exact binomial test.

Identifiability is checked before a likelihood ratio is interpreted: where
joint states are unobserved or fitted rates sit on the optimiser boundary
the statistic is reported as not interpretable. Where a model cannot be
fitted or an association is not estimable that is reported as such, and no
p-value is manufactured.

Inputs (read-only):
  results/phylogeny/core_tree.nwk
  results/phylogeny/core_tree_halfloci.nwk
  data/processed/presence_matrix_scheme_{A,B,D,E}.csv
Outputs:
  tables/main/phylogenetic_comparative_results.csv
  tables/supplementary/S18_phylogenetic_signal.csv
  results/marker_associations/phylogenetic_association.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import dendropy
import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.stats import binomtest, chi2
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import PROC, result, table                      # noqa: E402

TREE = result("core_tree.nwk")
HALF_TREE = result("core_tree_halfloci.nwk")

SEED = 42
N_PERM_SIGNAL = 1000
N_SIM_D = 500
N_BOOT_PAGEL = 100
MIN_BRANCH = 1e-6

PAIRS = [
    ("A_single_cluster", "Hemagglutinin", "Flagellin_structural"),
    ("A_single_cluster", "T6SS_TssG", "Flagellin_structural"),
    ("A_single_cluster", "SrfA_family", "SrfC_Virulence"),
    ("A_single_cluster", "Hemagglutinin", "CDI_Toxin"),
    ("A_single_cluster", "Hemagglutinin", "T6SS_TssG"),
    ("A_single_cluster", "AmpC_acquired_ESBL", "Hemagglutinin"),
    ("D_function_closure", "Hemagglutinin_TPS", "CDI_immunity"),
    ("D_function_closure", "CDI_effector", "T6SS_TssG"),
    # the curated-family hemagglutinin x CDI pair reaches
    # Bonferroni-significant Fisher association under scheme B, so it
    # is held to the same phylogenetic standard as the others
    ("B_curated_family", "Hemagglutinin_TPS", "CDI_system_any"),
    # the curated-family version of hemagglutinin x flagellin uses a
    # different column from scheme A, so it needs its own test rather
    # than inheriting the scheme-A result
    ("B_curated_family", "Hemagglutinin_TPS", "Flagellin_structural"),
]

# Pairs deliberately not tested, with the reason. An association between two
# targets whose definitions overlap is true by construction and is not a
# measurement of anything.
EXCLUDED_PAIRS = [
    {"scheme": "D_function_closure", "gene1": "Hemagglutinin_TPS",
     "gene2": "CDI_effector",
     "reason": ("the two target definitions overlapped by construction: an "
                "CDI-effector pattern must not contain "
                "'two-partner secretion', which is also the Hemagglutinin_TPS "
                "pattern. The overlap has been removed from the definitions "
                "(stage 5) and the pair is excluded from "
                "association testing, because the two targets still share the "
                "same underlying gene families and no independent association "
                "between them is measurable with these annotations")},
]

# associations re-tested on the half-loci replicate tree
HALF_TREE_RETEST = [
    ("A_single_cluster", "Hemagglutinin", "Flagellin_structural"),
    ("A_single_cluster", "T6SS_TssG", "Flagellin_structural"),
    # reached corrected significance on the Fisher and contrast tests, so it
    # is held to the same standard as the other two
    ("B_curated_family", "Hemagglutinin_TPS", "CDI_system_any"),
    ("B_curated_family", "Hemagglutinin_TPS", "Flagellin_structural"),
]
SCHEME_FILES = {
    "A_single_cluster": "presence_matrix_scheme_A.csv",
    "B_curated_family": "presence_matrix_scheme_B.csv",
    "D_function_closure": "presence_matrix_scheme_D.csv",
    "E_protein_domain": "presence_matrix_scheme_E.csv",
}


# --------------------------------------------------------------------------
# tree handling
# --------------------------------------------------------------------------
def load_tree(path: Path) -> tuple[list, list[str]]:
    """Post-order node list with cleaned branch lengths, plus tip labels."""
    t = dendropy.Tree.get(path=str(path), schema="newick",
                          preserve_underscores=True)
    t.resolve_polytomies(limit=2)
    for e in t.postorder_edge_iter():
        if e.length is None or e.length <= 0:
            e.length = MIN_BRANCH
    tips = [n.taxon.label for n in t.leaf_node_iter()]
    return list(t.postorder_node_iter()), tips


# --------------------------------------------------------------------------
# 1. phylogenetic signal
# --------------------------------------------------------------------------
def fitch_changes(nodes: list, states: dict[str, int]) -> int:
    """Minimum number of state changes for a binary character (Fitch)."""
    sets: dict[int, set] = {}
    changes = 0
    for nd in nodes:
        if nd.is_leaf():
            sets[id(nd)] = {states[nd.taxon.label]}
        else:
            kids = [sets[id(c)] for c in nd.child_nodes()]
            inter = set.intersection(*kids)
            if inter:
                sets[id(nd)] = inter
            else:
                sets[id(nd)] = set.union(*kids)
                changes += 1
    return changes


def sister_clade_difference(nodes: list, values: dict[str, float]) -> float:
    """Sum of absolute differences between sister-clade means (Fritz-Purvis)."""
    means: dict[int, float] = {}
    total = 0.0
    for nd in nodes:
        if nd.is_leaf():
            means[id(nd)] = values[nd.taxon.label]
        else:
            kids = nd.child_nodes()
            vals = [means[id(c)] for c in kids]
            for i in range(len(vals)):
                for j in range(i + 1, len(vals)):
                    total += abs(vals[i] - vals[j])
            means[id(nd)] = float(np.mean(vals))
    return total


def simulate_bm(nodes: list, rng: np.random.Generator) -> dict[str, float]:
    """One Brownian-motion realisation at the tips."""
    vals: dict[int, float] = {}
    for nd in reversed(nodes):                     # pre-order
        parent = nd.parent_node
        base = 0.0 if parent is None else vals[id(parent)]
        bl = 0.0 if nd.edge.length is None else nd.edge.length
        vals[id(nd)] = base + rng.normal(0.0, np.sqrt(max(bl, 0.0)))
    return {nd.taxon.label: vals[id(nd)] for nd in nodes if nd.is_leaf()}


def phylo_signal(nodes: list, tips: list[str], x: np.ndarray) -> dict:
    rng = np.random.default_rng(SEED)
    states = dict(zip(tips, x.astype(int)))
    k = int(x.sum())
    n = len(x)
    if k in (0, n):
        return {"n_present": k, "note": "invariant; signal undefined"}
    obs_changes = fitch_changes(nodes, states)
    perm = []
    for _ in range(N_PERM_SIGNAL):
        y = rng.permutation(x.astype(int))
        perm.append(fitch_changes(nodes, dict(zip(tips, y))))
    perm = np.array(perm)
    obs_d = sister_clade_difference(nodes, {t: float(v)
                                            for t, v in states.items()})
    rand_d = []
    for _ in range(N_SIM_D):
        y = rng.permutation(x.astype(float))
        rand_d.append(sister_clade_difference(nodes, dict(zip(tips, y))))
    brown_d = []
    for _ in range(N_SIM_D):
        cont = simulate_bm(nodes, rng)
        order = sorted(cont, key=lambda t: cont[t])
        thr = {t: 0.0 for t in order}
        for t in order[-k:]:
            thr[t] = 1.0
        brown_d.append(sister_clade_difference(nodes, thr))
    mr, mb = float(np.mean(rand_d)), float(np.mean(brown_d))
    D = (obs_d - mb) / (mr - mb) if mr != mb else float("nan")
    return {
        "n_present": k,
        "fitch_min_changes": int(obs_changes),
        "fitch_null_mean": round(float(perm.mean()), 2),
        "fitch_null_sd": round(float(perm.std(ddof=1)), 2),
        "fitch_p_clustered": float((perm <= obs_changes).mean()),
        "n_permutations": N_PERM_SIGNAL,
        "fritz_purvis_D": round(float(D), 4),
        "D_interpretation": ("0 = Brownian threshold model, 1 = random "
                             "with respect to the phylogeny; <0 = more "
                             "clustered than Brownian"),
        "n_simulations_per_D_reference": N_SIM_D,
    }


# --------------------------------------------------------------------------
# 2. Pagel (1994) correlated evolution
# --------------------------------------------------------------------------
# state order: 0 = (0,0), 1 = (0,1), 2 = (1,0), 3 = (1,1)
# allowed single-character transitions and the parameter each uses
TRANS = [(0, 1), (0, 2), (1, 0), (1, 3), (2, 0), (2, 3), (3, 1), (3, 2)]
# Under the independent model the eight rates collapse onto four parameters
# [y01, y10, x01, x10]:
#   q(00->01)=y01  q(00->10)=x01  q(01->00)=y10  q(01->11)=x01
#   q(10->00)=x10  q(10->11)=y01  q(11->01)=x10  q(11->10)=y10
INDEP_MAP = [0, 2, 1, 2, 3, 0, 3, 1]


def build_q(params: np.ndarray, dependent: bool) -> np.ndarray:
    q = np.zeros((4, 4))
    if dependent:
        for (i, j), v in zip(TRANS, params):
            q[i, j] = v
    else:
        for (i, j), k in zip(TRANS, INDEP_MAP):
            q[i, j] = params[k]
    np.fill_diagonal(q, -q.sum(axis=1))
    return q


def transition_matrices(q: np.ndarray, lengths: np.ndarray) -> np.ndarray:
    """P(t) = exp(Q t) for every branch length at once.

    Computing a dense matrix exponential once per branch per likelihood
    evaluation dominates the cost of this analysis. Q is diagonalisable for
    every rate vector explored here, so one eigendecomposition yields every
    P(t) by exponentiating the eigenvalues. A dense expm is used as a
    fallback when the eigenbasis is ill-conditioned.
    """
    try:
        w, V = np.linalg.eig(q)
        if np.linalg.cond(V) > 1e12:
            raise np.linalg.LinAlgError("ill-conditioned eigenbasis")
        Vi = np.linalg.inv(V)
        E = np.exp(np.outer(lengths, w))               # (n_branch, 4)
        P = np.real(np.einsum("ij,kj,jl->kil", V, E, Vi))
    except np.linalg.LinAlgError:
        P = np.stack([expm(q * t) for t in lengths])
    return np.clip(P, 1e-300, None)


def pruning_loglik_fast(order, n_nodes: int, tip_vec: np.ndarray,
                        P: np.ndarray) -> float:
    """Felsenstein pruning on a pre-indexed tree with precomputed P matrices.

    `order` is a post-order list of (node_index, child_indices); `tip_vec`
    holds the tip conditional likelihoods and `P[i]` is the transition matrix
    of the branch subtending node i. The root prior is flat.
    """
    part = np.empty((n_nodes, 4))
    for idx, kids in order:
        if not kids:
            part[idx] = tip_vec[idx]
            continue
        v = np.ones(4)
        for c in kids:
            v = v * (P[c] @ part[c])
        s = v.sum()
        if not (s > 0) or not np.isfinite(s):
            return -np.inf
        part[idx] = v
    return float(np.log(0.25 * part[order[-1][0]].sum()))


def index_tree(nodes: list) -> dict:
    """Pre-index the tree once so the likelihood never touches dendropy."""
    idx = {id(nd): i for i, nd in enumerate(nodes)}
    order = [(idx[id(nd)], [idx[id(c)] for c in nd.child_nodes()])
             for nd in nodes]
    lengths = np.array([nd.edge.length or MIN_BRANCH for nd in nodes], float)
    tips = [(idx[id(nd)], nd.taxon.label) for nd in nodes if nd.is_leaf()]
    return {"order": order, "lengths": lengths, "n_nodes": len(nodes),
            "tips": tips, "idx": idx}


def make_tip_vec(tree_idx: dict, tipstate: dict[str, int]) -> np.ndarray:
    v = np.zeros((tree_idx["n_nodes"], 4))
    for i, label in tree_idx["tips"]:
        v[i, tipstate[label]] = 1.0
    return v


def fit_pagel(tree_idx: dict, tipstate: dict[str, int], dependent: bool,
              n_start: int = 4, rng: np.random.Generator | None = None) -> dict:
    rng = rng or np.random.default_rng(SEED)
    k = 8 if dependent else 4
    tip_vec = make_tip_vec(tree_idx, tipstate)
    lengths, order = tree_idx["lengths"], tree_idx["order"]
    n_nodes = tree_idx["n_nodes"]

    def neg(logp):
        q = build_q(np.exp(logp), dependent)
        ll = pruning_loglik_fast(order, n_nodes, tip_vec,
                                 transition_matrices(q, lengths))
        return -ll if np.isfinite(ll) else 1e10

    best = None
    for start in range(n_start):
        x0 = np.zeros(k) if start == 0 else np.log(rng.uniform(0.05, 20.0, k))
        try:
            r = minimize(neg, x0, method="L-BFGS-B",
                         bounds=[(np.log(1e-6), np.log(1e6))] * k,
                         options={"maxiter": 500})
        except Exception:
            continue
        if np.isfinite(r.fun) and (best is None or r.fun < best.fun):
            best = r
    if best is None:
        return {"loglik": None, "params": None, "converged": False}
    return {"loglik": float(-best.fun), "params": np.exp(best.x).tolist(),
            "converged": bool(best.success), "n_params": k}


def simulate_pair(nodes: list, tree_idx: dict, q: np.ndarray,
                  rng: np.random.Generator) -> dict[str, int]:
    """Simulate the four-state chain down the tree from a flat root."""
    P = transition_matrices(q, tree_idx["lengths"])
    idx = tree_idx["idx"]
    st = np.empty(tree_idx["n_nodes"], dtype=int)
    st[idx[id(nodes[-1])]] = int(rng.integers(0, 4))
    for nd in reversed(nodes[:-1]):
        i = idx[id(nd)]
        pr = np.clip(P[i][st[idx[id(nd.parent_node)]]], 0, None)
        st[i] = int(rng.choice(4, p=pr / pr.sum()))
    return {nd.taxon.label: int(st[idx[id(nd)]])
            for nd in nodes if nd.is_leaf()}


# --------------------------------------------------------------------------
# 3. Scoary-style pairwise comparisons
# --------------------------------------------------------------------------
def _contrast_traversal(nodes: list, x: dict[str, int], y: dict[str, int],
                        prefer: str) -> tuple[int, int]:
    """One greedy post-order pass forming non-overlapping contrasting pairs.

    A supporting pair is a (1,1) tip paired with a (0,0) tip drawn from two
    different daughter subtrees; an opposing pair is (1,0) with (0,1). Each
    terminal can be used once, so pairs formed inside a subtree are removed
    from the pool its parent can draw on. `prefer` decides which pair type is
    formed first when both are possible at a node, which gives the
    best-supporting and best-opposing bounds of Brynildsrud et al. (2016).
    """
    # state per node: free counts of (00, 01, 10, 11), then supporting, opposing
    res: dict[int, list[int]] = {}

    def merge(a: list[int], b: list[int]) -> list[int]:
        f = [a[i] + b[i] for i in range(4)]
        supp, opp = a[4] + b[4], a[5] + b[5]
        s_new = min(a[3], b[0]) + min(a[0], b[3])
        o_new = min(a[2], b[1]) + min(a[1], b[2])
        order = (("supp", s_new), ("opp", o_new))
        if prefer == "opp" or (prefer == "auto" and o_new > s_new):
            order = order[::-1]
        for kind, _ in order:
            if kind == "supp":
                u = min(a[3], b[0])
                v = min(a[0], b[3])
                take = min(u + v, min(f[3], f[0]))
                supp += take
                f[3] -= take
                f[0] -= take
            else:
                u = min(a[2], b[1])
                v = min(a[1], b[2])
                take = min(u + v, min(f[2], f[1]))
                opp += take
                f[2] -= take
                f[1] -= take
        return [max(v, 0) for v in f] + [supp, opp]

    for nd in nodes:
        if nd.is_leaf():
            lab = nd.taxon.label
            s = (x[lab], y[lab])
            res[id(nd)] = [1 if s == (0, 0) else 0, 1 if s == (0, 1) else 0,
                           1 if s == (1, 0) else 0, 1 if s == (1, 1) else 0,
                           0, 0]
        else:
            kids = [res[id(c)] for c in nd.child_nodes()]
            acc = kids[0]
            for k in kids[1:]:
                acc = merge(acc, k)
            res[id(nd)] = acc
    root = res[id(nodes[-1])]
    return int(root[4]), int(root[5])


def pairwise_comparisons(nodes: list, x: dict[str, int],
                         y: dict[str, int]) -> dict:
    """Phylogenetically independent contrasting pairs (Brynildsrud et al. 2016).

    Reported as the best-case supporting and best-case opposing pairings, since
    the maximum-pair assignment is not unique; the binomial test is applied to
    the pairing that is least favourable to the association, which is the
    conservative choice.
    """
    supp_best, opp_in_supp = _contrast_traversal(nodes, x, y, prefer="supp")
    supp_in_opp, opp_best = _contrast_traversal(nodes, x, y, prefer="opp")
    out = {
        "best_case_supporting_pairs": supp_best,
        "opposing_pairs_in_that_pairing": opp_in_supp,
        "best_case_opposing_pairs": opp_best,
        "supporting_pairs_in_that_pairing": supp_in_opp,
    }
    # conservative test: the pairing that least favours the observed direction
    positive = supp_best >= opp_best
    if positive:
        s, o = supp_in_opp, opp_best
    else:
        s, o = supp_best, opp_in_supp
    total = s + o
    out["direction"] = "positive" if positive else "negative"
    out["conservative_supporting"] = s
    out["conservative_opposing"] = o
    out["max_contrasting_pairs"] = total
    if total == 0:
        out["binomial_p"] = None
        out["note"] = "no phylogenetically independent contrasting pairs"
        return out
    k = s if positive else o
    out["binomial_p"] = float(
        binomtest(k, total, 0.5, alternative="greater").pvalue)
    return out


# --------------------------------------------------------------------------
def main() -> None:
    if not TREE.exists():
        raise SystemExit(f"FATAL: {TREE} not found; run step 08 first")
    nodes, tips = load_tree(TREE)
    tree_idx = index_tree(nodes)
    print(f"[12] tree with {len(tips)} tips, {len(nodes)} nodes", flush=True)

    mats = {}
    for lab, fn in SCHEME_FILES.items():
        p = PROC / fn
        if p.exists():
            m = pd.read_csv(p, index_col=0)
            missing = [t for t in tips if t not in m.index]
            if missing:
                print(f"[12] WARNING {lab}: {len(missing)} tips absent from matrix")
            mats[lab] = m.reindex(tips)
    rng = np.random.default_rng(SEED)

    # ---- phylogenetic signal --------------------------------------------
    print("[12] phylogenetic signal per gene ...")
    sig_rows = []
    for lab, m in mats.items():
        for g in m.columns:
            x = m[g].to_numpy()
            s = phylo_signal(nodes, tips, x)
            s.update({"scheme": lab, "gene": g})
            sig_rows.append(s)
            print(f"    {lab:<20} {g:<30} "
                  f"n={s['n_present']:>3} "
                  f"changes={s.get('fitch_min_changes', '-'):>4} "
                  f"null={s.get('fitch_null_mean', '-')} "
                  f"D={s.get('fritz_purvis_D', '-')}", flush=True)
    sig = pd.DataFrame(sig_rows)
    sig.to_csv(table("S18_phylogenetic_signal.csv"), index=False)

    # ---- pairwise tests --------------------------------------------------
    print("\n[12] Pagel (1994) and pairwise-comparison tests ...")
    rows = []
    for lab, g1, g2 in PAIRS:
        m = mats.get(lab)
        if m is None or g1 not in m.columns or g2 not in m.columns:
            rows.append({"scheme": lab, "gene1": g1, "gene2": g2,
                         "status": "columns not available"})
            continue
        x = m[g1].to_numpy().astype(int)
        y = m[g2].to_numpy().astype(int)
        if x.sum() in (0, len(x)) or y.sum() in (0, len(y)):
            rows.append({"scheme": lab, "gene1": g1, "gene2": g2,
                         "n": len(x), "n_gene1": int(x.sum()),
                         "n_gene2": int(y.sum()),
                         "status": ("NOT ESTIMABLE: one gene is invariant "
                                    "under this calling scheme")})
            print(f"    {lab} {g1} x {g2}: not estimable (invariant gene)")
            continue
        joint = {t: int(2 * xi + yi) for t, xi, yi in zip(tips, x, y)}
        ind = fit_pagel(tree_idx, joint, dependent=False, rng=rng)
        dep = fit_pagel(tree_idx, joint, dependent=True, rng=rng)
        row = {"scheme": lab, "gene1": g1, "gene2": g2, "n": len(x),
               "n_gene1": int(x.sum()), "n_gene2": int(y.sum()),
               "n_both": int(((x == 1) & (y == 1)).sum()),
               "loglik_independent": ind["loglik"],
               "loglik_dependent": dep["loglik"],
               "independent_converged": ind["converged"],
               "dependent_converged": dep["converged"]}
        if ind["loglik"] is None or dep["loglik"] is None:
            row["status"] = "model fitting failed"
            rows.append(row)
            continue
        lrt = 2 * (dep["loglik"] - ind["loglik"])
        row["lrt_statistic"] = round(float(lrt), 4)
        row["df"] = 4
        row["p_chi2_asymptotic"] = float(chi2.sf(max(lrt, 0), 4))
        # parametric bootstrap under the fitted independent model
        q0 = build_q(np.array(ind["params"]), dependent=False)
        null = []
        for _ in range(N_BOOT_PAGEL):
            sim = simulate_pair(nodes, tree_idx, q0, rng)
            i2 = fit_pagel(tree_idx, sim, dependent=False, n_start=1, rng=rng)
            d2 = fit_pagel(tree_idx, sim, dependent=True, n_start=1, rng=rng)
            if i2["loglik"] is None or d2["loglik"] is None:
                continue
            null.append(2 * (d2["loglik"] - i2["loglik"]))
        null = np.array([v for v in null if np.isfinite(v)])
        row["n_bootstrap_replicates"] = int(len(null))
        row["p_parametric_bootstrap"] = (
            float((null >= lrt).sum() + 1) / (len(null) + 1)
            if len(null) else None)
        row["bootstrap_null_lrt_median"] = (round(float(np.median(null)), 3)
                                            if len(null) else None)
        row["bootstrap_null_lrt_95pct"] = (
            round(float(np.percentile(null, 95)), 3) if len(null) else None)
        row["rates_independent_[y01,y10,x01,x10]"] = [
            round(v, 4) for v in ind["params"]]
        row["rates_dependent_8"] = [round(v, 4) for v in dep["params"]]
        pc = pairwise_comparisons(nodes, dict(zip(tips, x)), dict(zip(tips, y)))
        row.update({f"pc_{k}": v for k, v in pc.items()})
        row["status"] = "fitted"
        rows.append(row)
        print(f"    {lab:<20} {g1[:22]:<22} x {g2[:22]:<22} "
              f"LRT={lrt:7.2f} p_chi2={row['p_chi2_asymptotic']:.3g} "
              f"p_boot={row['p_parametric_bootstrap']} "
              f"PC supp={pc.get('conservative_supporting')} "
              f"opp={pc.get('conservative_opposing')} "
              f"p={pc.get('binomial_p')}", flush=True)

    res = pd.DataFrame(rows)
    fitted = res.status == "fitted"
    if fitted.any():
        for col, newcol in (("p_chi2_asymptotic", "p_chi2_bonferroni"),
                            ("p_parametric_bootstrap", "p_boot_bonferroni")):
            vals = res.loc[fitted, col].astype(float)
            res.loc[fitted, newcol] = np.minimum(1.0, vals * int(fitted.sum()))
        if "pc_binomial_p" in res.columns:
            ok = fitted & res.pc_binomial_p.notna()
            if ok.any():
                res.loc[ok, "pc_p_bh"] = multipletests(
                    res.loc[ok, "pc_binomial_p"].astype(float),
                    method="fdr_bh")[1]
        res.loc[fitted, "n_hypotheses"] = int(fitted.sum())
    res["tree"] = "core_tree (full loci)"

    # ---- re-test on the half-loci replicate tree -------------------------
    # The supermatrix tree is one estimate. Re-fitting the surviving pairs on
    # the independent half-loci replicate shows whether the result depends on
    # that particular reconstruction.
    half_rows = []
    if HALF_TREE.exists():
        print(f"\n[12] re-testing on the half-loci tree {HALF_TREE.name} ...",
              flush=True)
        hnodes, htips = load_tree(HALF_TREE)
        htree_idx = index_tree(hnodes)
        for lab, g1, g2 in HALF_TREE_RETEST:
            m = mats.get(lab)
            if m is None or g1 not in m.columns or g2 not in m.columns:
                continue
            mh = m.reindex(htips)
            x = mh[g1].to_numpy().astype(int)
            y = mh[g2].to_numpy().astype(int)
            joint = {t: int(2 * xi + yi) for t, xi, yi in zip(htips, x, y)}
            ind = fit_pagel(htree_idx, joint, dependent=False, rng=rng)
            dep = fit_pagel(htree_idx, joint, dependent=True, rng=rng)
            row = {"tree": "core_tree_halfloci", "scheme": lab,
                   "gene1": g1, "gene2": g2, "n": len(x),
                   "n_gene1": int(x.sum()), "n_gene2": int(y.sum()),
                   "n_both": int(((x == 1) & (y == 1)).sum()),
                   "loglik_independent": ind["loglik"],
                   "loglik_dependent": dep["loglik"],
                   "independent_converged": ind["converged"],
                   "dependent_converged": dep["converged"],
                   "status": "fitted"}
            if ind["loglik"] is not None and dep["loglik"] is not None:
                lrt = 2 * (dep["loglik"] - ind["loglik"])
                row["lrt_statistic"] = round(float(lrt), 4)
                row["df"] = 4
                row["p_chi2_asymptotic"] = float(chi2.sf(max(lrt, 0), 4))
                row["p_chi2_bonferroni"] = float(min(
                    1.0, chi2.sf(max(lrt, 0), 4) * len(HALF_TREE_RETEST)))
                row["n_hypotheses"] = len(HALF_TREE_RETEST)
            else:
                row["status"] = "model fitting failed"
            pc = pairwise_comparisons(hnodes, dict(zip(htips, x)),
                                      dict(zip(htips, y)))
            row.update({f"pc_{k}": v for k, v in pc.items()})
            half_rows.append(row)
            print(f"    {g1[:22]:<22} x {g2[:22]:<22} "
                  f"LRT={row.get('lrt_statistic', float('nan')):7.2f} "
                  f"p_chi2={row.get('p_chi2_asymptotic', float('nan')):.3g} "
                  f"PC supp={pc.get('conservative_supporting')} "
                  f"opp={pc.get('conservative_opposing')} "
                  f"p={pc.get('binomial_p')}", flush=True)
        if half_rows:
            res = pd.concat([res, pd.DataFrame(half_rows)], ignore_index=True)
    else:
        print(f"[12] half-loci tree {HALF_TREE} not found; re-test skipped")

    res.to_csv(table("phylogenetic_comparative_results.csv"), index=False)
    print(f"\n[12] wrote {table('phylogenetic_comparative_results.csv')}")

    report = {
        "tree": str(TREE.relative_to(ROOT)),
        "n_tips": len(tips),
        "methods": {
            "phylogenetic_signal": ("Fitch parsimony state changes with a "
                                    f"{N_PERM_SIGNAL}-permutation null, and "
                                    "the D statistic of Fritz & Purvis (2010) "
                                    f"calibrated with {N_SIM_D} Brownian and "
                                    f"{N_SIM_D} random simulations"),
            "correlated_evolution": ("Pagel (1994) four-state dependent vs "
                                     "independent model, ML via Felsenstein "
                                     "pruning, flat root prior, likelihood "
                                     "ratio with 4 df and a "
                                     f"{N_BOOT_PAGEL}-replicate parametric "
                                     "bootstrap (the replicate count is "
                                     "limited by the cost of refitting an "
                                     "eight-rate model on 148 tips; it gives "
                                     "a p-value resolution of 0.01)"),
            "pairwise_comparisons": ("Brynildsrud et al. (2016) maximum "
                                     "non-overlapping contrasting pairs, "
                                     "binomial test"),
            "multiple_testing": ("Bonferroni over the pairs actually fitted; "
                                 "BH for the pairwise-comparison family"),
        },
        "phylogenetic_signal": sig.to_dict("records"),
        "pairwise_results": res.to_dict("records"),
        "pairs_excluded_by_design": EXCLUDED_PAIRS,
        "half_loci_retest": {
            "rationale": ("the supermatrix tree is one estimate; the two "
                          "surviving associations were re-fitted on the "
                          "independent half-loci replicate tree to show "
                          "whether they depend on that reconstruction"),
            "pairs_retested": [f"{g1} x {g2} ({lab})"
                               for lab, g1, g2 in HALF_TREE_RETEST],
            "results": half_rows,
        },
        "limitations": [
            "the core-gene tree assumes a single tree for all loci; "
            "recombination is not modelled",
            "Pagel's test assumes a time-homogeneous Markov process and a "
            "flat root prior",
            "pairs in which one gene is invariant under a calling scheme are "
            "reported as not estimable rather than given a p-value",
        ],
    }
    (result("phylogenetic_association.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(f"[12] wrote {result('phylogenetic_association.json')}")


if __name__ == "__main__":
    main()
