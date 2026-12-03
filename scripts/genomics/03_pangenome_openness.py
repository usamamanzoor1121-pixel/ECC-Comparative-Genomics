#!/usr/bin/env python3
"""Stage 3 - pan-genome accumulation, Heaps' law and the new-gene decay.

  * recomputes the rarefaction curve (sampling without replacement, fixed
    seed, every sample size from 1 to 148, configurable permutation depth);
  * fits pan(n) = kappa * n^gamma three ways - non-linear least squares on
    the per-permutation observations, ordinary least squares on the log-log
    transform, and non-linear least squares on the per-sample-size means -
    so that the method dependence of gamma is visible rather than implicit;
  * reports gamma with an analytic 95% interval and a non-parametric
    bootstrap interval over permutation replicates;
  * reports goodness of fit (R^2 on the original scale, RMSE and residual
    structure) and a sensitivity analysis excluding the small-n region in
    which the power law is known to be poorly behaved;
  * fits the new-genes decay curve as an independent check of openness.

Inputs (read-only):
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/exports/
      gene_presence_absence.Rtab
Outputs:
  data/processed/pangenome_rarefaction.csv
  results/pan_genome/heaps_law.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result                       # noqa: E402

RTAB = (DATA / "output/pangenome/ppanggolin_148_results/exports/"
        "gene_presence_absence.Rtab")

SEED = 42
DEPTH = 500            # permutations per sample size
# point estimates of the initial fit (100 permutations, seed 42)
BASELINE = {"kappa": 3445.1485, "gamma": 0.3855}


def heaps(n, kappa, gamma):
    return kappa * np.power(n, gamma)


def r_squared(y, yhat):
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")


def fit_nls(n, y, p0):
    popt, pcov = curve_fit(heaps, n, y, p0=p0, maxfev=200_000)
    se = np.sqrt(np.diag(pcov))
    dof = max(len(n) - 2, 1)
    tcrit = stats.t.ppf(0.975, dof)
    yhat = heaps(n, *popt)
    return {
        "kappa": float(popt[0]), "gamma": float(popt[1]),
        "kappa_se": float(se[0]), "gamma_se": float(se[1]),
        "gamma_ci95": [float(popt[1] - tcrit * se[1]),
                       float(popt[1] + tcrit * se[1])],
        "kappa_ci95": [float(popt[0] - tcrit * se[0]),
                       float(popt[0] + tcrit * se[0])],
        "n_points": int(len(n)), "dof": int(dof),
        "r2": r_squared(y, yhat),
        "rmse": float(np.sqrt(np.mean((y - yhat) ** 2))),
    }


def main() -> None:
    print("[03] loading Rtab ...")
    rtab = pd.read_csv(RTAB, sep="\t", index_col=0)
    pres = (rtab.to_numpy() > 0).T          # genomes x families, bool
    n_genomes, n_families = pres.shape
    print(f"[03] {n_genomes} genomes x {n_families} families")

    rng = np.random.default_rng(SEED)
    sizes = np.arange(1, n_genomes + 1)
    # per-permutation accumulation: perm_curves[r, k] = families seen in the
    # first k+1 genomes of random permutation r (sampling without replacement)
    perm_curves = np.zeros((DEPTH, n_genomes), dtype=np.int32)
    for r in range(DEPTH):
        order = rng.permutation(n_genomes)
        seen = np.zeros(n_families, dtype=bool)
        for k, gi in enumerate(order):
            seen |= pres[gi]
            perm_curves[r, k] = seen.sum()
    new_genes = np.diff(perm_curves, axis=1, prepend=0)

    curve = pd.DataFrame({
        "n_genomes": sizes,
        "mean_families": perm_curves.mean(axis=0),
        "sd_families": perm_curves.std(axis=0, ddof=1),
        "ci_lo_families": np.percentile(perm_curves, 2.5, axis=0),
        "ci_hi_families": np.percentile(perm_curves, 97.5, axis=0),
        "mean_new_families": new_genes.mean(axis=0),
        "sd_new_families": new_genes.std(axis=0, ddof=1),
    })
    curve.to_csv(PROC / "pangenome_rarefaction.csv", index=False)
    print(f"[03] wrote {PROC / 'pangenome_rarefaction.csv'}")

    out: dict = {
        "method": {
            "sampling": "random permutations of genome order, without replacement",
            "permutations_per_sample_size": DEPTH,
            "sample_sizes": "1..148 (all)",
            "seed": SEED,
            "model": "pan(n) = kappa * n^gamma (Heaps' Law / Tettelin power law)",
        },
        "observed_total_families": int(n_families),
        "baseline_point_estimates": BASELINE,
    }

    # --- fit A: NLS on all per-permutation observations --------------------
    n_rep = np.tile(sizes, DEPTH).astype(float)
    y_rep = perm_curves.reshape(-1).astype(float)
    out["fit_nls_all_replicates"] = fit_nls(n_rep, y_rep, [3000.0, 0.3])

    # --- fit B: NLS on the per-sample-size means --------------------------
    out["fit_nls_on_means"] = fit_nls(
        sizes.astype(float), curve.mean_families.to_numpy(), [3000.0, 0.3])

    # --- fit C: OLS on log-log --------------------------------------------
    lx = np.log(n_rep)
    ly = np.log(y_rep)
    sl, ic, rv, pv, se = stats.linregress(lx, ly)
    dof = len(lx) - 2
    tcrit = stats.t.ppf(0.975, dof)
    # standard error of the intercept
    sxx = float(np.sum((lx - lx.mean()) ** 2))
    resid = ly - (ic + sl * lx)
    s2 = float(np.sum(resid ** 2) / dof)
    se_ic = float(np.sqrt(s2 * (1.0 / len(lx) + lx.mean() ** 2 / sxx)))
    out["fit_loglog_ols"] = {
        "gamma": float(sl), "gamma_se": float(se),
        "gamma_ci95": [float(sl - tcrit * se), float(sl + tcrit * se)],
        "kappa": float(np.exp(ic)),
        "kappa_ci95": [float(np.exp(ic - tcrit * se_ic)),
                       float(np.exp(ic + tcrit * se_ic))],
        "r2_log_scale": float(rv ** 2),
        "p_value_slope": float(pv),
        "note": ("log-log OLS assumes multiplicative error and weights small "
                 "n heavily; reported for comparability only"),
    }

    # --- bootstrap over permutation replicates ----------------------------
    boot_rng = np.random.default_rng(SEED + 1)
    gammas, kappas = [], []
    for _ in range(1000):
        idx = boot_rng.integers(0, DEPTH, DEPTH)
        ymean = perm_curves[idx].mean(axis=0).astype(float)
        try:
            popt, _ = curve_fit(heaps, sizes.astype(float), ymean,
                                p0=[3000.0, 0.3], maxfev=100_000)
            kappas.append(popt[0])
            gammas.append(popt[1])
        except Exception:
            continue
    out["bootstrap_over_permutations"] = {
        "n_successful": len(gammas),
        "gamma_mean": float(np.mean(gammas)),
        "gamma_sd": float(np.std(gammas, ddof=1)),
        "gamma_ci95_percentile": [float(np.percentile(gammas, 2.5)),
                                  float(np.percentile(gammas, 97.5))],
        "kappa_mean": float(np.mean(kappas)),
        "kappa_ci95_percentile": [float(np.percentile(kappas, 2.5)),
                                  float(np.percentile(kappas, 97.5))],
        "note": ("resamples the 500 genome-order permutations; reflects "
                 "sampling-order uncertainty, not uncertainty about the "
                 "underlying genome collection"),
    }

    # --- sensitivity: drop the small-n region -----------------------------
    sens = {}
    for nmin in (2, 5, 10, 20, 50):
        mask = n_rep >= nmin
        sens[f"n>={nmin}"] = fit_nls(n_rep[mask], y_rep[mask], [3000.0, 0.3])
    out["sensitivity_min_sample_size"] = sens

    # --- independent openness check: new-gene decay -----------------------
    # new(n) = A * n^(-alpha); alpha < 1 indicates a non-saturating pan-genome
    ng_mean = curve.mean_new_families.to_numpy()[1:]        # drop n=1
    ng_n = sizes[1:].astype(float)
    popt, pcov = curve_fit(lambda n, a, al: a * np.power(n, -al),
                           ng_n, ng_mean, p0=[1000.0, 0.5], maxfev=200_000)
    se = np.sqrt(np.diag(pcov))
    tcrit = stats.t.ppf(0.975, len(ng_n) - 2)
    out["new_gene_decay_fit"] = {
        "model": "new(n) = A * n^(-alpha)",
        "A": float(popt[0]), "alpha": float(popt[1]),
        "alpha_se": float(se[1]),
        "alpha_ci95": [float(popt[1] - tcrit * se[1]),
                       float(popt[1] + tcrit * se[1])],
        "r2": r_squared(ng_mean, popt[0] * np.power(ng_n, -popt[1])),
        "mean_new_families_at_n148": float(curve.mean_new_families.iloc[-1]),
        "interpretation": ("alpha < 1 implies the cumulative family count "
                           "diverges, i.e. an open pan-genome"),
    }

    # --- internal consistency check ------------------------------------------------
    orig = out["fit_nls_on_means"]
    out["reproduction_of_baseline_fit"] = {
        "baseline_gamma": BASELINE["gamma"],
        "recomputed_gamma_same_method": round(orig["gamma"], 4),
        "abs_difference": round(abs(orig["gamma"] - BASELINE["gamma"]), 4),
        "baseline_kappa": BASELINE["kappa"],
        "recomputed_kappa_same_method": round(orig["kappa"], 2),
        "note": ("the initial fit used 100 permutations and seed 42; this run "
                 f"uses {DEPTH} permutations, so small differences are "
                 "expected from Monte-Carlo error alone"),
    }

    (result("heaps_law.json")).write_text(json.dumps(out, indent=2),
                                        encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
