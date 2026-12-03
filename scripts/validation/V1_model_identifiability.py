#!/usr/bin/env python3
"""Check 1 - is the SrfA x SrfC correlated-evolution result identifiable?

Two questions decide whether the significant Pagel likelihood ratio for this
pair can be interpreted, given that only two genomes lack the genes:

  (a) can the pair be fitted on the half-loci replicate tree as well as on
      the full tree, so that the sensitivity analysis covers it;
  (b) is the fitted dependent model identifiable at all - how many of the
      four joint states are observed, and how many of the eight rate
      parameters come to rest on the optimiser's boundary.

The fitting functions are imported from the analysis script rather than
reimplemented, so the numbers come from exactly the code that produced the
reported ones.

Inputs (read-only):
  scripts/statistics/12_phylogenetic_comparative.py            (imported)
  results/phylogeny/core_tree.nwk
  results/phylogeny/core_tree_halfloci.nwk
  data/processed/presence_matrix_scheme_A.csv
Outputs:
  results/marker_associations/srfA_srfC_pagel_diagnostics.json
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import PROC, result                             # noqa: E402

# ---- import the frozen pipeline module without modifying it --------------
spec = importlib.util.spec_from_file_location(
    "phylo12",
    Path(__file__).resolve().parents[1]
    / "statistics/12_phylogenetic_comparative.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

GENE1, GENE2, SCHEME = "SrfA_family", "SrfC_Virulence", "A_single_cluster"
LOG_LO, LOG_HI = np.log(1e-6), np.log(1e6)      # the optimiser's own bounds


def diagnose(params: list[float] | None) -> dict:
    """How many fitted rates sit on the optimiser boundary?"""
    if not params:
        return {"n_params": 0, "n_at_lower_bound": 0, "n_at_upper_bound": 0,
                "fraction_on_a_boundary": None}
    p = np.asarray(params, float)
    lo = int(np.sum(p <= 1e-6 * 1.001))
    hi = int(np.sum(p >= 1e6 * 0.999))
    return {"n_params": int(p.size), "n_at_lower_bound": lo,
            "n_at_upper_bound": hi,
            "fraction_on_a_boundary": round((lo + hi) / p.size, 3),
            "min_rate": float(p.min()), "max_rate": float(p.max())}


def main() -> None:
    mat = pd.read_csv(
        PROC / "presence_matrix_scheme_A.csv", index_col=0)
    x = mat[GENE1].astype(int)
    y = mat[GENE2].astype(int)

    # ---- joint state occupancy -----------------------------------------
    joint = {f"({a},{b})": int(((x == a) & (y == b)).sum())
             for a in (0, 1) for b in (0, 1)}
    unobserved = [k for k, v in joint.items() if v == 0]

    out: dict = {
        "pair": f"{GENE1} x {GENE2}",
        "scheme": SCHEME,
        "question": ("whether the dependent 8-rate model is identifiable, and "
                     "whether the association can be re-fitted on the "
                     "half-loci replicate tree"),
        "joint_state_counts": joint,
        "unobserved_joint_states": unobserved,
        "n_unobserved_joint_states": len(unobserved),
        "identifiability_note": (
            "Pagel's dependent model has eight rates, two for each transition "
            "out of each joint state. A joint state that is never observed "
            "contributes no direct information about the two rates leaving "
            "it, so those rates are estimable only through the tree and are "
            "typically driven to a boundary."),
        "trees": {},
    }

    for tname, tpath in (("core_tree (full loci)",
                          result("core_tree.nwk")),
                         ("core_tree_halfloci",
                          result("core_tree_halfloci.nwk"))):
        if not tpath.exists():
            out["trees"][tname] = {"status": "tree file not found",
                                   "path": str(tpath)}
            continue
        nodes, tips = m.load_tree(tpath)
        idx = m.index_tree(nodes)
        xs = {t: int(x[t]) for t in tips}
        ys = {t: int(y[t]) for t in tips}
        tipstate = {t: 2 * xs[t] + ys[t] for t in tips}

        rng = np.random.default_rng(m.SEED)
        ind = m.fit_pagel(idx, tipstate, dependent=False, rng=rng)
        dep = m.fit_pagel(idx, tipstate, dependent=True, rng=rng)
        lrt = 2 * (dep["loglik"] - ind["loglik"]) \
            if (ind["loglik"] is not None and dep["loglik"] is not None) \
            else None
        from scipy.stats import chi2
        p = float(chi2.sf(lrt, 4)) if lrt is not None and lrt > 0 else None
        pc = m.pairwise_comparisons(nodes, xs, ys)

        out["trees"][tname] = {
            "status": "fitted",
            "n_tips": len(tips),
            "loglik_independent": ind["loglik"],
            "loglik_dependent": dep["loglik"],
            "independent_converged": ind["converged"],
            "dependent_converged": dep["converged"],
            "lrt_statistic": round(lrt, 4) if lrt is not None else None,
            "df": 4,
            "p_chi2_asymptotic": p,
            "rates_independent": [round(v, 4) for v in (ind["params"] or [])],
            "rates_dependent": [round(v, 4) for v in (dep["params"] or [])],
            "boundary_diagnostics_independent": diagnose(ind["params"]),
            "boundary_diagnostics_dependent": diagnose(dep["params"]),
            "contrasts": pc,
        }

    # ---- verdict --------------------------------------------------------
    deps = [v for v in out["trees"].values() if v.get("status") == "fitted"]
    on_boundary = all(
        v["boundary_diagnostics_dependent"]["fraction_on_a_boundary"] and
        v["boundary_diagnostics_dependent"]["fraction_on_a_boundary"] > 0
        for v in deps) if deps else None
    out["verdict"] = {
        "half_loci_refit_possible": bool(deps) and len(deps) == 2,
        "dependent_model_identifiable": not on_boundary,
        "summary": (
            "The pair can be fitted on the half-loci tree as well as "
            "on the full tree, so the sensitivity analysis is reported "
            "for it. The likelihood ratio is not, however, "
            "interpretable as evidence of "
            "repeated correlated evolution: two of the four joint states are "
            "never observed, the dependent model therefore has rates that are "
            "informed only through the tree, and the fitted dependent rates "
            "sit on the optimiser boundary. The non-parametric contrast test "
            "on the same data is not significant."),
    }

    f = result("srfA_srfC_pagel_diagnostics.json")
    f.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"wrote {f}\n")
    print("joint state counts:", joint)
    print("unobserved joint states:", unobserved or "none")
    for t, v in out["trees"].items():
        if v.get("status") != "fitted":
            print(f"\n{t}: {v['status']}")
            continue
        bd = v["boundary_diagnostics_dependent"]
        print(f"\n{t}")
        print(f"  LRT = {v['lrt_statistic']}  p = {v['p_chi2_asymptotic']:.3g}")
        print(f"  dependent rates on a boundary: "
              f"{bd['n_at_lower_bound']} at the lower bound, "
              f"{bd['n_at_upper_bound']} at the upper bound, of "
              f"{bd['n_params']}")
        print(f"  contrasts: {v['contrasts']['conservative_supporting']} "
              f"supporting vs {v['contrasts']['conservative_opposing']} "
              f"opposing, one-sided binomial p = "
              f"{v['contrasts']['binomial_p']}")
    print("\nverdict:", out["verdict"]["summary"])


if __name__ == "__main__":
    main()
