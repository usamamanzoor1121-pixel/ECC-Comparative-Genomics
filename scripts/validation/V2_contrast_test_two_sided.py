#!/usr/bin/env python3
"""Check 2 - the direction of the phylogenetic-contrast binomial test.

The contrast procedure chooses the direction of its test from the data
(`positive = supp_best >= opp_best`) and then applies a one-sided exact
binomial test in that direction. A one-sided test whose direction is
selected after seeing the data is anti-conservative: it is not a
prespecified directional hypothesis.

This script recomputes every contrast p-value two-sided from the stored
supporting and opposing counts, re-applies Benjamini-Hochberg within the
same testing family, and tabulates the two side by side. No model is
refitted: the contrast counts are inputs to the binomial test, not outputs
of it, so the two-sided value follows from them directly.

Inputs (read-only):
  results/marker_associations/phylogenetic_association.json
Outputs:
  tables/supplementary/S33_contrast_pvalues_one_vs_two_sided.csv
  results/marker_associations/contrast_pvalues.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import binomtest, false_discovery_control

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import result, table                            # noqa: E402


def main() -> None:
    pa = json.loads(result("phylogenetic_association.json")
                    .read_text(encoding="utf-8"))
    rows = []
    for r in pa["pairwise_results"]:
        s = int(r.get("pc_conservative_supporting") or 0)
        o = int(r.get("pc_conservative_opposing") or 0)
        n = s + o
        if n == 0:
            continue
        k = s if r.get("pc_direction") == "positive" else o
        one = float(binomtest(k, n, 0.5, alternative="greater").pvalue)
        two = float(binomtest(k, n, 0.5, alternative="two-sided").pvalue)
        rows.append({
            "tree": r["tree"],
            "scheme": r["scheme"],
            "gene1": r["gene1"],
            "gene2": r["gene2"],
            "direction_chosen_from_data": r.get("pc_direction"),
            "supporting_contrasts": s,
            "opposing_contrasts": o,
            "total_contrasts": n,
            "binomial_p_one_sided_as_implemented": one,
            "binomial_p_one_sided_stored": r.get("pc_binomial_p"),
            "binomial_p_two_sided_corrected": two,
            "bh_p_one_sided_as_implemented": r.get("pc_p_bh"),
        })
    df = pd.DataFrame(rows)

    # reproduce the stored one-sided values exactly before changing anything
    stored = df.binomial_p_one_sided_stored.astype(float)
    recomputed = df.binomial_p_one_sided_as_implemented.astype(float)
    max_dev = float((stored - recomputed).abs().max())

    # Benjamini-Hochberg within each tree, as the pipeline does
    df["bh_p_two_sided_corrected"] = pd.NA
    for tree, g in df.groupby("tree"):
        if tree != "core_tree (full loci)":
            continue          # the pipeline applies BH on the full-loci family
        adj = false_discovery_control(g.binomial_p_two_sided_corrected.to_numpy(),
                                      method="bh")
        df.loc[g.index, "bh_p_two_sided_corrected"] = adj

    out = table("S33_contrast_pvalues_one_vs_two_sided.csv")
    df.to_csv(out, index=False)

    summary = {
        "implemented_test": "scipy.stats.binomtest(k, n, 0.5, "
                            "alternative='greater')",
        "direction": "chosen from the data in pairwise_comparisons(): "
                     "positive if best-case supporting pairs >= best-case "
                     "opposing pairs",
        "prespecified": False,
        "consequence": "a one-sided test applied in a data-chosen direction "
                       "is anti-conservative; two-sided p-values are reported "
                       "as the primary result and the one-sided values "
                       "are retained in the supplementary table",
        "max_deviation_reproducing_stored_one_sided_p": max_dev,
        "n_tests": int(len(df)),
        "n_crossing_0.05_when_two_sided": int(
            ((df.binomial_p_one_sided_as_implemented < 0.05) &
             (df.binomial_p_two_sided_corrected >= 0.05)).sum()),
        "n_bh_crossing_0.05_when_two_sided": int(
            ((pd.to_numeric(df.bh_p_one_sided_as_implemented,
                            errors="coerce") < 0.05) &
             (pd.to_numeric(df.bh_p_two_sided_corrected,
                            errors="coerce") >= 0.05)).sum()),
    }
    result("contrast_pvalues.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")

    pd.set_option("display.width", 220)
    print(f"wrote {out}\n")
    print(f"stored one-sided p reproduced to within {max_dev:.3g}\n")
    cols = ["tree", "scheme", "gene1", "gene2", "supporting_contrasts",
            "opposing_contrasts", "binomial_p_one_sided_as_implemented",
            "binomial_p_two_sided_corrected", "bh_p_one_sided_as_implemented",
            "bh_p_two_sided_corrected"]
    print(df[cols].to_string(index=False))
    print()
    print("conclusions crossing 0.05 when made two-sided (uncorrected):",
          summary["n_crossing_0.05_when_two_sided"])
    print("conclusions crossing 0.05 when made two-sided (BH):",
          summary["n_bh_crossing_0.05_when_two_sided"])


if __name__ == "__main__":
    main()
