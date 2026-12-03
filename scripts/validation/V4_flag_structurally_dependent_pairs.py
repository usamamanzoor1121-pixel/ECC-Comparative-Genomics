#!/usr/bin/env python3
"""Check 4 - flag structurally dependent pairs in the all-pairs table.

Every pair within a scheme is tested and counted in that scheme's Bonferroni
denominator, which is the conservative choice. But some of those pairs are
dependent by construction - one target nested inside another, or two targets
sharing a gene family under closure - and a reader scanning the significant
rows could mistake such a row for a biological finding.

This script writes an annotated copy of the all-pairs table carrying the
dependence of each pair and the reason for it, and lists every
Bonferroni-significant row that is dependent by construction. The
unannotated table is left untouched.

Inputs (read-only):
  tables/supplementary/S10_pairwise_associations_all_schemes.csv
  tables/supplementary/S32_target_definition_overlap.csv
Outputs:
  tables/supplementary/S10_pairwise_associations_all_schemes_flagged.csv
  results/marker_associations/structural_pairs.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import result, table                            # noqa: E402

SIG = "significant_bonferroni_estimable_0.05"


def main() -> None:
    allp = pd.read_csv(
        table("S10_pairwise_associations_all_schemes.csv"))
    ov = pd.read_csv(table("S32_target_definition_overlap.csv"))
    genes, fams = {}, {}
    for _, r in ov.iterrows():
        k = frozenset((r.target1, r.target2))
        genes[k] = int(r.n_genes_matched_by_both)
        fams[k] = int(r.n_families_shared_under_D_closure)

    # the protein-domain scheme has one column that is the union of two
    # others, which is nesting by definition and is not in S32
    DOMAIN_UNIONS = {
        "TPS_or_haemagglutinin_repeat": {"TPS_domain",
                                         "Haemagglutinin_repeat_domain"},
    }

    def classify(row) -> tuple[str, str]:
        for union, parts in DOMAIN_UNIONS.items():
            if union in (row.gene1, row.gene2):
                other = row.gene2 if row.gene1 == union else row.gene1
                if other in parts:
                    return ("nested_or_overlapping_definitions",
                            f"{union} is defined as the union of "
                            f"{' and '.join(sorted(parts))}, so it contains "
                            f"{other} by construction")
        k = frozenset((row.gene1, row.gene2))
        g, f = genes.get(k, 0), fams.get(k, 0)
        if g > 0:
            return ("nested_or_overlapping_definitions",
                    f"the two definitions match {g} of the same genes, so "
                    "they are not independent characters")
        if f > 0 and str(row.scheme).startswith("D"):
            return ("shares_a_family_under_closure",
                    f"the two definitions share {f} gene family/families "
                    "under function-level closure, so an association between "
                    "them follows partly from the definitions")
        if f > 0:
            return ("independent_under_this_scheme",
                    "the definitions share a family under closure but this "
                    "scheme does not use closure, so the columns are "
                    "independent here")
        return ("independent", "")

    flags = allp.apply(classify, axis=1, result_type="expand")
    allp["structural_dependence"] = flags[0]
    allp["structural_dependence_reason"] = flags[1]
    allp["interpretable_as_a_finding"] = ~allp.structural_dependence.isin(
        ["nested_or_overlapping_definitions", "shares_a_family_under_closure"])

    out = table("S10_pairwise_associations_all_schemes_flagged.csv")
    allp.to_csv(out, index=False)

    sig = allp[allp[SIG].fillna(False)]
    bad = sig[~sig.interpretable_as_a_finding]
    rec = {
        "n_rows": int(len(allp)),
        "n_bonferroni_significant_estimable": int(len(sig)),
        "n_significant_but_dependent_by_construction": int(len(bad)),
        "dependent_significant_rows": bad[
            ["scheme", "gene1", "gene2", "or_conditional_mle",
             "p_bonferroni_estimable", "structural_dependence"]
        ].to_dict("records"),
        "note": (
            "These rows remain in the table and in the Bonferroni "
            "denominators, which is the conservative choice, but they are "
            "not independent tests and none of them is reported as a "
            "finding. The function-level hemagglutinin/TPS x "
            "CDI-effector row is one of them: the two targets share "
            "gene families under closure, so the row is retained for "
            "completeness only."),
    }
    result("structural_pairs.json").write_text(
        json.dumps(rec, indent=2, default=str), encoding="utf-8")

    pd.set_option("display.width", 200)
    print(f"wrote {out}\n")
    print(f"{rec['n_bonferroni_significant_estimable']} Bonferroni-significant "
          f"estimable pairs, of which "
          f"{rec['n_significant_but_dependent_by_construction']} are "
          f"dependent by construction:\n")
    print(bad[["scheme", "gene1", "gene2", "or_conditional_mle",
               "p_bonferroni_estimable", "structural_dependence"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
