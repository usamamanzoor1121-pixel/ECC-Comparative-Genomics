#!/usr/bin/env python3
"""Stage 5 - build the targeted gene panel and map it onto gene families.

A named determinant has to be mapped onto gene families before it can be
counted, and that mapping decides what a presence call means. This stage
builds the mapping explicitly and then builds alternatives to it.

1. MAPPING. The annotation-keyword rules defining each of the 17 targets are
   applied to the family annotation table and the single-cluster presence
   call (scheme A) is assembled from them. The result is checked against the
   stored presence/absence matrix, so that panel composition is traceable
   gene family by gene family.

2. VALIDATION. For every family a target maps onto, what its members are
   actually annotated as is tabulated. A keyword match on one member is
   enough to label a whole family, so family composition decides whether a
   presence call means what its name says.

3. ALTERNATIVE DEFINITIONS. Three further pre-specified calls are built:
     Scheme B  "curated single family": the one family whose members
               predominantly (>= 80%) carry the target annotation.
               Appropriate only where one family really is the orthologue
               group.
     Scheme C  "gene-annotation level": present if some gene in this genome
               is itself annotated with the target product. Sensitive to the
               fact that the 148 genomes carry 148 different RefSeq
               annotation releases.
     Scheme D  "function level with family closure": present if the genome
               carries a member of any family in which at least one gene
               anywhere in the pan-genome carries the target annotation.
               This is the call that a capability claim - adhesion,
               motility, competition - requires, and it is robust both to
               annotation-version drift and to family splitting.
   Scheme D-pure repeats the closure restricted to families in which at
   least half the members carry the annotation.

Inputs (read-only):
  $ECC_DATA_ROOT/intermediate/gene_table.csv.gz                   (stage 4)
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/exports/
      gene_presence_absence.Rtab
  $ECC_DATA_ROOT/output/matrix_final_148.csv           stored scheme-A matrix
  $ECC_DATA_ROOT/output/marker_gene_family_mapping.tsv keyword -> family map
  $ECC_DATA_ROOT/output/additional_virulence_genes_candidates.tsv
  $ECC_DATA_ROOT/output/additional_virulence_genes_v2.tsv
Outputs:
  tables/main/marker_panel_composition.csv
  tables/supplementary/S3_target_family_mapping.csv
  tables/supplementary/S4_candidate_screening.csv
  tables/supplementary/S5_prevalence_by_calling_scheme.csv
  tables/supplementary/S31_functional_target_families.csv
  tables/supplementary/S32_target_definition_overlap.csv
  data/processed/presence_matrix_scheme_{A,B,C,D,D_pure}.csv
  results/marker_distribution/panel_mapping_summary.json
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, PROC, result, table                # noqa: E402

GT = DATA / "intermediate/gene_table.csv.gz"
RTAB = (DATA / "output/pangenome/ppanggolin_148_results/exports/"
        "gene_presence_absence.Rtab")
REF_MATRIX = DATA / "output/matrix_final_148.csv"
PANEL_MAP = DATA / "output/marker_gene_family_mapping.tsv"
SCAN1 = DATA / "output/additional_virulence_genes_candidates.tsv"
SCAN2 = DATA / "output/additional_virulence_genes_v2.tsv"

MAX_FAMILIES_BROAD = 10          # ">10 families = broad domain" rule
PURITY = 0.50                    # scheme D-pure: minimum fraction of a family's
                                 # members that must carry the target annotation

# ---------------------------------------------------------------------------
# (1) the 16 keyword definitions of the panel, taken verbatim from
#     map_marker_genes_to_families.py so the reproduction is faithful
# ---------------------------------------------------------------------------
KEYWORD_TARGETS: dict[str, list[str]] = {
    "Ribonuclease_E": ["ribonuclease e", r"rnase\s*e"],
    "CTP_Synthase": ["ctp synthase", "ctp synthetase"],
    "Beta_N_acetylhexosaminidase": ["beta-n-acetylhexosaminidase",
                                    "n-acetylhexosaminidase", "hexosaminidase"],
    "SrfA_family": [r"\bsrfa\b", r"srf.?a family"],
    "SrfC_Virulence": [r"\bsrfc\b", r"srf.?c family", "virulence factor srf"],
    "CDI_Toxin": ["contact-dependent inhibition", r"\bcdi\b", r"cdia\b",
                  r"cdib\b", "contact dependent growth inhibition"],
    "TrmG_Methyltransferase": [r"\btrmg\b", r"\btrm7\b",
                               "adenosine.*c2.*methyltransferase",
                               r"trna.*methyltransferase.*trmg"],
    "Hemagglutinin": ["hemagglutinin"],
    "Tyrosine_Recombinase": ["tyrosine-type recombinase",
                             "tyrosine type recombinase",
                             r"tyrosine.*recombinase", r"tyrosine.*integrase"],
    "PFL_Activating_Protein": ["pyruvate formate lyase", r"pfl.?a\b", "pflA",
                               "formate lyase.*activat"],
    "AraC_Regulator": [r"arac family", r"\barac\b", "arac-family"],
    "HTH_Domain_Protein": ["helix-turn-helix", r"\bhth\b.*domain",
                           r"hth.*containing"],
    "TonB_Siderophore_Receptor": ["tonb-dependent", "tonb dependent",
                                  "siderophore receptor", "tonb.*receptor"],
    "Integrase_ARM_DNA_binding": ["integrase arm", "arm-type dna-binding",
                                  "arm.type dna.binding", "integrase.*arm"],
    "SrfB_Virulence": [r"\bsrfb\b", r"srf.?b family", "virulence factor srfb"],
    "FlhC_Flagellar_Regulator": [r"\bflhc\b",
                                 "flagellar transcriptional regulator flhc",
                                 "flagellar.*flhc", r"flhc.*flagellar"],
}

# targets carried into the quantitative matrix with
# OR logic over every matched, non-ambiguous family
OR_RULE_TARGETS = [
    "Ribonuclease_E", "CTP_Synthase", "Beta_N_acetylhexosaminidase",
    "TrmG_Methyltransferase", "PFL_Activating_Protein",
    "FlhC_Flagellar_Regulator", "Hemagglutinin", "CDI_Toxin",
    "SrfA_family", "SrfB_Virulence", "SrfC_Virulence",
]
# the five post-hoc additions, each hard-coded to chosen family id(s)
FIXED_FAMILY_TARGETS = {
    "T6SS_TssG": ["DR74_RS09860"],
    "Enterobactin_EntC": ["DR74_RS18600"],
    "AmpC_intrinsic": ["L8P05_RS20430"],
    "AmpC_acquired_ESBL": ["DD600_RS24445", "LGR88_RS25590"],
    "Flagellin_structural": ["CGQ17_RS18255"],
    "Fimbrial_FimA": ["DR74_RS19350"],
}

# ---------------------------------------------------------------------------
# (3) functional definitions for the annotation-exhaustive scheme C.
#     Each is a product-level regular expression describing the FUNCTION, with
#     an optional exclusion to keep accessory/immunity/regulatory partners out
#     of an effector definition.
# ---------------------------------------------------------------------------
FUNCTION_DEFS: dict[str, dict[str, str]] = {
    "Ribonuclease_E": {"include": r"ribonuclease e\b|rnase e\b"},
    "CTP_Synthase": {"include": r"ctp synth(?:ase|etase)"},
    "Beta_N_acetylhexosaminidase": {"include": r"hexosaminidase"},
    "TrmG_Methyltransferase": {"include": r"\btrmg\b|\btrm7\b|\brlmn\b"},
    "PFL_Activating_Protein": {
        "include": r"pyruvate formate.?lyase.*activat|formate.?lyase.*activat"},
    "FlhC_Flagellar_Regulator": {"include": r"\bflhc\b"},
    "Fimbrial_FimA": {"include": r"type 1 fimbrial major subunit|\bfima\b"},
    "Enterobactin_EntC": {"include": r"isochorismate synthase entc|\bentc\b"},
    "AmpC_chromosomal": {
        "include": (r"class c beta-lactamase|cephalosporin-hydrolyzing class c|"
                    r"\bampc\b"),
        "exclude": r"extended-spectrum class c|\bdha-|\bcmy-"},
    "AmpC_acquired": {"include": r"extended-spectrum class c beta-lactamase"},
    "Flagellin_structural": {
        "include": r"^flagellin$|flagellin flic|flic/fljb family flagellin|"
                   r"flagellin n-terminal helical domain",
        "exclude": r"methylase|chaperone|hook|export|biosynthesis"},
    "T6SS_core": {
        "include": r"type vi secretion system",
        "exclude": r"effector|immunity|amidase|adaptor"},
    "T6SS_TssG": {"include": r"type vi secretion system baseplate subunit tssg"},
    # CDI definitions are deliberately disjoint from the TPS/hemagglutinin
    # definition. The patterns are kept disjoint because including
    # "two-partner secretion" in CDI_effector, which is also the
    # Hemagglutinin_TPS pattern; any association between the two targets was
    # then true by construction. The overlap is removed here and the pair is
    # excluded from association testing (see 12_phylogenetic_association.py).
    "CDI_effector": {
        "include": (r"contact-dependent inhibition toxin|"
                    r"contact-dependent inhibition effector|"
                    r"contact-dependent growth inhibition.{0,30}(toxin|effector)|"
                    r"\bcdia\b|\bcdib\b"),
        "exclude": r"immunity"},
    "CDI_immunity": {
        "include": r"contact-dependent growth inhibition system immunity|"
                   r"cdi toxin immunity|\bcdii\b|toxin.?immunity protein system"},
    "CDI_system_any": {
        "include": r"contact-dependent|\bcdia\b|\bcdib\b|\bcdii\b|\bcdi\b"},
    "CdiA_toxin_named": {
        "include": r"contact-dependent inhibition toxin cdia|\bcdia\b",
        "exclude": r"immunity"},
    "Hemagglutinin_TPS": {
        "include": r"hemagglutinin|haemagglutinin|two-partner secretion"},
    "SrfA_family": {"include": r"srfa family|\bsrfa\b"},
    "SrfB_Virulence": {"include": r"virulence factor srfb|\bsrfb\b"},
    "SrfC_Virulence": {"include": r"srfc family|\bsrfc\b"},
}


def match_mask(products: pd.Series, patterns: list[str]) -> pd.Series:
    """True where any pattern matches, case-insensitively."""
    low = products.fillna("").str.lower()
    m = pd.Series(False, index=products.index)
    for pat in patterns:
        m |= low.str.contains(pat.lower(), regex=True, na=False)
    return m


def main() -> None:
    print("[05] loading gene table ...")
    gt = pd.read_csv(GT, usecols=["gene_id", "genome", "product", "family_id",
                                  "partition", "is_fragment"])
    genomes = sorted(gt.genome.unique())
    n_g = len(genomes)
    print(f"[05] {len(gt):,} genes, {n_g} genomes, {gt.family_id.nunique():,} families")

    rtab = pd.read_csv(RTAB, sep="\t", index_col=0)
    rtab = (rtab > 0).astype(np.int8)
    rtab = rtab[genomes]                       # column order == genome order

    # =====================================================================
    # 1. reproduce the keyword -> family mapping
    # =====================================================================
    print("[05] reproducing keyword -> family mapping ...")
    target_families: dict[str, list[str]] = {}
    fam_rows = []
    for target, pats in KEYWORD_TARGETS.items():
        hit = gt[match_mask(gt["product"], pats)]
        fams = sorted(hit.family_id.unique())
        target_families[target] = fams
        for f in fams:
            allmem = gt[gt.family_id == f]
            hitmem = hit[hit.family_id == f]
            vc = allmem["product"].value_counts()
            fam_rows.append({
                "target": target,
                "family_id": f,
                "partition": allmem.partition.iloc[0],
                "family_n_genes": len(allmem),
                "family_n_genomes": allmem.genome.nunique(),
                "family_prevalence_pct": round(100 * allmem.genome.nunique() / n_g, 2),
                "n_genes_matching_target": len(hitmem),
                "frac_family_matching_target": round(len(hitmem) / len(allmem), 3),
                "family_n_distinct_products": len(vc),
                "family_dominant_product": vc.index[0],
                "family_dominant_product_frac": round(vc.iloc[0] / len(allmem), 3),
                "family_all_products": " | ".join(
                    f"{p} (n={c})" for p, c in vc.items()),
            })
    fam_tab = pd.DataFrame(fam_rows)

    pubmap = pd.read_csv(PANEL_MAP, sep="\t")
    pub_counts = pubmap.groupby("target").family_id.nunique().to_dict()
    repro = {t: len(f) for t, f in target_families.items()}
    mapping_check = {t: {"baseline_n_families": pub_counts.get(t),
                         "recomputed_n_families": repro[t],
                         "match": pub_counts.get(t) == repro[t]}
                     for t in KEYWORD_TARGETS}
    print("[05] family-count reproduction:")
    for t, v in mapping_check.items():
        flag = "OK " if v["match"] else "DIFF"
        print(f"    {flag} {t:<30} baseline={v['baseline_n_families']} "
              f"recomputed={v['recomputed_n_families']}")

    # cross-target ambiguous families (the panel's exclusion rule)
    fam_target_n = (fam_tab.groupby("family_id").target.nunique())
    ambiguous = sorted(fam_target_n[fam_target_n > 1].index)
    amb_detail = []
    for f in ambiguous:
        sub = fam_tab[fam_tab.family_id == f]
        amb_detail.append({
            "family_id": f,
            "targets": "; ".join(sorted(sub.target)),
            "n_targets": int(sub.target.nunique()),
            "partition": sub.partition.iloc[0],
            "n_genes": int(sub.family_n_genes.iloc[0]),
            "n_genomes": int(sub.family_n_genomes.iloc[0]),
            "all_products": sub.family_all_products.iloc[0],
        })
    print(f"[05] cross-target ambiguous families: {len(ambiguous)}")

    # =====================================================================
    # 2. scheme A - single-cluster presence/absence matrix
    # =====================================================================
    print("[05] scheme A (single-cluster call) ...")
    amb_set = set(ambiguous)
    A = pd.DataFrame(index=genomes)
    schemeA_fams: dict[str, list[str]] = {}
    for t in OR_RULE_TARGETS:
        fams = [f for f in target_families[t]
                if f in rtab.index and f not in amb_set]
        schemeA_fams[t] = fams
        A[t] = ((rtab.loc[fams].sum(axis=0) > 0).astype(int).values
                if fams else 0)
    for t, fams in FIXED_FAMILY_TARGETS.items():
        fams = [f for f in fams if f in rtab.index]
        schemeA_fams[t] = fams
        A[t] = (rtab.loc[fams].sum(axis=0) > 0).astype(int).values
    A.index.name = "strain"

    pub = pd.read_csv(REF_MATRIX, index_col=0)
    shared = [c for c in pub.columns if c in A.columns]
    cmp_rows = []
    for c in shared:
        a = A.loc[pub.index, c].to_numpy()
        b = pub[c].to_numpy()
        cmp_rows.append({"gene": c, "baseline_n_present": int(b.sum()),
                         "reproduced_n_present": int(a.sum()),
                         "n_genomes_differing": int((a != b).sum())})
    cmp_tab = pd.DataFrame(cmp_rows)
    print(cmp_tab.to_string(index=False))
    A.to_csv(PROC / "presence_matrix_scheme_A.csv")

    # =====================================================================
    # 3. schemes B / C / D from the explicit functional definitions
    # =====================================================================
    print("[05] schemes B, C and D ...")
    low = gt["product"].fillna("").str.lower()
    fam_size = gt.groupby("family_id").size()
    fam_genomes = gt.groupby("family_id").genome.nunique()

    B = pd.DataFrame(index=genomes)   # curated single orthologous family
    C = pd.DataFrame(index=genomes)   # gene-annotation level
    D = pd.DataFrame(index=genomes)   # function level, family closure
    Dp = pd.DataFrame(index=genomes)  # D restricted to families of >=50% purity
    func_detail: dict[str, dict] = {}
    func_family_rows: list[dict] = []
    schemeB_choice: dict[str, dict | None] = {}
    # kept so that overlap between any two target definitions can be measured
    # directly, at the level of the gene, the family and the chosen family
    matched_genes: dict[str, set] = {}
    matched_fams_D: dict[str, set] = {}
    matched_products: dict[str, set] = {}

    for name, d in FUNCTION_DEFS.items():
        m = low.str.contains(d["include"], regex=True, na=False)
        if d.get("exclude"):
            m &= ~low.str.contains(d["exclude"], regex=True, na=False)
        hit = gt[m]

        matched_genes[name] = set(hit.index)
        matched_products[name] = set(hit["product"].fillna("").str.lower())

        # -- scheme C: this genome has a gene annotated as the target --------
        carriers_C = set(hit.genome.unique())
        C[name] = [1 if g in carriers_C else 0 for g in genomes]

        # -- scheme D: family closure over every matched family -------------
        fams_hit = sorted(hit.family_id.unique())
        fams_in_rtab = [f for f in fams_hit if f in rtab.index]
        if fams_in_rtab:
            D[name] = (rtab.loc[fams_in_rtab].sum(axis=0) > 0).astype(int).values
        else:
            D[name] = 0

        # -- scheme D-pure: closure restricted to families in which at least
        #    half the members carry the target annotation. Unrestricted
        #    closure counts a whole family on the strength of a minority of
        #    its genes, so scheme D is an upper bound and D-pure a lower one.
        matched_fams_D[name] = set(fams_in_rtab)
        pure = [f for f in fams_in_rtab
                if len(hit[hit.family_id == f]) / int(fam_size[f]) >= PURITY]
        if pure:
            Dp[name] = (rtab.loc[pure].sum(axis=0) > 0).astype(int).values
        else:
            Dp[name] = 0

        # -- scheme B: the single predominantly-annotated family ------------
        if hit.empty:
            B[name] = 0
            schemeB_choice[name] = None
        else:
            cand = [(f, len(sub) / int(fam_size[f]), int(fam_genomes[f]))
                    for f, sub in hit.groupby("family_id")]
            good = [c for c in cand if c[1] >= 0.80]
            pool = sorted(good or cand, key=lambda x: (-x[2], -x[1]))
            chosen, frac, ng = pool[0]
            schemeB_choice[name] = {
                "family_id": chosen,
                "frac_members_matching": round(frac, 3),
                "n_genomes": ng,
                "n_candidate_families": len(cand),
                "n_families_with_frac_ge_0.8": len(good),
                "fallback_used": not good,
            }
            B[name] = ((rtab.loc[chosen] > 0).astype(int).values
                       if chosen in rtab.index else 0)

        # -- per-target diagnostic ------------------------------------------
        fam_rows_t = []
        for f, sub in hit.groupby("family_id"):
            fam_rows_t.append({
                "family_id": f,
                "n_members_matching": int(len(sub)),
                "family_n_genes": int(fam_size[f]),
                "frac_members_matching": round(len(sub) / int(fam_size[f]), 3),
                "family_n_genomes": int(fam_genomes[f]),
            })
        fam_rows_t.sort(key=lambda r: -r["family_n_genomes"])
        for r in fam_rows_t:
            func_family_rows.append({
                "target": name,
                "family_id": r["family_id"],
                "n_members_matching": r["n_members_matching"],
                "family_n_genes": r["family_n_genes"],
                "frac_members_matching": r["frac_members_matching"],
                "family_n_genomes": r["family_n_genomes"],
                "counted_under_D_function_closure":
                    r["family_id"] in set(fams_in_rtab),
                "counted_under_Dpure_restricted_closure":
                    r["family_id"] in set(pure),
            })
        func_detail[name] = {
            "include_regex": d["include"],
            "exclude_regex": d.get("exclude"),
            "n_genes_annotated": int(len(hit)),
            "n_families_touched": int(len(fams_hit)),
            "n_genomes_gene_level_C": int(len(carriers_C)),
            "prevalence_pct_C": round(100 * len(carriers_C) / n_g, 2),
            "n_genomes_family_closure_D": int(D[name].sum()),
            "prevalence_pct_D": round(100 * D[name].mean(), 2),
            "n_families_passing_purity": len(pure),
            "n_genomes_family_closure_Dpure": int(Dp[name].sum()),
            "prevalence_pct_Dpure": round(100 * Dp[name].mean(), 2),
            "n_distinct_products": int(hit["product"].nunique()),
            "top_products": hit["product"].value_counts().head(8).to_dict(),
            "families_top10": fam_rows_t[:10],
            "single_family_accounts_for_pct_of_carriers": (
                round(100 * fam_rows_t[0]["family_n_genomes"] /
                      max(int(D[name].sum()), 1), 1) if fam_rows_t else None),
        }

    # ---- how much any two target definitions overlap ------------------
    import itertools as _it
    ov_rows = []
    for t1, t2 in _it.combinations(sorted(matched_genes), 2):
        g1, g2 = matched_genes[t1], matched_genes[t2]
        f1, f2 = matched_fams_D.get(t1, set()), matched_fams_D.get(t2, set())
        p1, p2 = matched_products[t1], matched_products[t2]
        b1 = (schemeB_choice.get(t1) or {}).get("family_id")
        b2 = (schemeB_choice.get(t2) or {}).get("family_id")
        ov_rows.append({
            "target1": t1, "target2": t2,
            "n_genes_matched_by_both": len(g1 & g2),
            "n_products_matched_by_both": len(p1 & p2),
            "n_families_shared_under_D_closure": len(f1 & f2),
            "jaccard_families_under_D_closure": (
                round(len(f1 & f2) / len(f1 | f2), 4) if (f1 | f2) else None),
            "schemeB_family_target1": b1,
            "schemeB_family_target2": b2,
            "schemeB_same_family": bool(b1) and b1 == b2,
            "shared_families_under_D_closure": "; ".join(sorted(f1 & f2)),
        })
    ov = pd.DataFrame(ov_rows)
    ov.to_csv(table("S32_target_definition_overlap.csv"), index=False)
    n_gene_ov = int((ov.n_genes_matched_by_both > 0).sum())
    print(f"[05] wrote {table('S32_target_definition_overlap.csv')} "
          f"({len(ov)} target pairs; {n_gene_ov} share at least one gene, "
          f"{int((ov.n_families_shared_under_D_closure > 0).sum())} share at "
          f"least one family under closure)")

    ffam = pd.DataFrame(func_family_rows)
    ffam.to_csv(table("S31_functional_target_families.csv"), index=False)
    print(f"[05] wrote {table('S31_functional_target_families.csv')} "
          f"({len(ffam)} target-family assignments)")

    for frame, fname in ((B, "presence_matrix_scheme_B.csv"),
                         (C, "presence_matrix_scheme_C.csv"),
                         (D, "presence_matrix_scheme_D.csv"),
                         (Dp, "presence_matrix_scheme_D_pure.csv")):
        frame.index.name = "strain"
        frame.to_csv(PROC / fname)

    # =====================================================================
    # 5. panel accounting
    # =====================================================================
    print("[05] building panel accounting ...")
    acc_rows = []
    for t in KEYWORD_TARGETS:
        nf = repro[t]
        broad = nf > MAX_FAMILIES_BROAD
        in_pub = t in OR_RULE_TARGETS
        kept_f = schemeA_fams.get(t, [])
        lost_amb = [f for f in target_families[t] if f in amb_set]
        acc_rows.append({
            "target": t,
            "origin": "initial 16-target keyword panel",
            "n_families_matched": nf,
            "exceeds_broad_domain_threshold(>10)": broad,
            "n_families_excluded_as_cross_target_ambiguous": len(lost_amb),
            "families_excluded_as_ambiguous": "; ".join(lost_amb),
            "n_families_used_in_single_cluster_matrix": len(kept_f) if in_pub else 0,
            "in_quantitative_panel": in_pub,
            "panel_disposition": (
                "retained" if in_pub else
                ("excluded: broad domain category (>10 non-orthologous families)"
                 if broad else "DROPPED WITHOUT STATED REASON")),
        })
    for t, fams in FIXED_FAMILY_TARGETS.items():
        acc_rows.append({
            "target": t,
            "origin": "post-hoc addition from pan-genome annotation scan",
            "n_families_matched": len(fams),
            "exceeds_broad_domain_threshold(>10)": False,
            "n_families_excluded_as_cross_target_ambiguous": 0,
            "families_excluded_as_ambiguous": "",
            "n_families_used_in_single_cluster_matrix": len(fams),
            "in_quantitative_panel": True,
            "panel_disposition": "retained (single hand-picked family)",
        })
    acc = pd.DataFrame(acc_rows)
    acc.to_csv(table("marker_panel_composition.csv"), index=False)
    fam_tab.to_csv(table("S3_target_family_mapping.csv"), index=False)

    # candidate screening table for the five post-hoc additions
    s1 = pd.read_csv(SCAN1, sep="\t")
    s2 = pd.read_csv(SCAN2, sep="\t")
    carried = {"Type_VI_secretion_system": "T6SS_TssG",
               "Enterobactin_biosynthesis": "Enterobactin_EntC",
               "AmpC_beta_lactamase": "AmpC_intrinsic + AmpC_acquired_ESBL",
               "Fimbrial_adhesin": "Fimbrial_FimA",
               "Flagellin_FliC": "Flagellin_structural"}
    s1["carried_into_panel"] = s1.candidate.map(carried).notna()
    s1["panel_target"] = s1.candidate.map(carried).fillna("")
    chosen_fams = {f for fl in FIXED_FAMILY_TARGETS.values() for f in fl}
    s2["selected_for_panel"] = s2.top_family_id.isin(chosen_fams)
    s2["is_most_prevalent_in_its_category"] = (
        s2.groupby("category").prevalence_pct.transform("max")
        == s2.prevalence_pct)
    scr = pd.concat([
        s1.assign(scan="scan1_category_level"),
        s2.assign(scan="scan2_family_level")], ignore_index=True)
    scr.to_csv(table("S4_candidate_screening.csv"), index=False)

    # =====================================================================
    # 6. report
    # =====================================================================
    prev = pd.DataFrame({"A_single_cluster_n": A.sum(),
                         "A_pct": (100 * A.mean()).round(2)})
    prevB = pd.DataFrame({"B_curatedfam_n": B.sum(),
                          "B_pct": (100 * B.mean()).round(2)})
    prevC = pd.DataFrame({"C_geneannot_n": C.sum(),
                          "C_pct": (100 * C.mean()).round(2)})
    prevD = pd.DataFrame({"D_famclosure_n": D.sum(),
                          "D_pct": (100 * D.mean()).round(2)})
    prevDp = pd.DataFrame({"Dpure_famclosure_n": Dp.sum(),
                           "Dpure_pct": (100 * Dp.mean()).round(2)})
    allprev = (prev.join(prevB, how="outer").join(prevC, how="outer")
                   .join(prevD, how="outer").join(prevDp, how="outer"))
    allprev.to_csv(table("S5_prevalence_by_calling_scheme.csv"))
    print("\n--- prevalence by calling scheme ---")
    print(allprev.to_string())

    report = {
        "n_genomes": n_g,
        "n_keyword_targets": len(KEYWORD_TARGETS),
        "mapping_reproduction": mapping_check,
        "cross_target_ambiguous_families": amb_detail,
        "single_cluster_matrix_reproduction": cmp_tab.to_dict("records"),
        "single_cluster_matrix_reproduced_exactly": bool(
            (cmp_tab.n_genomes_differing == 0).all()),
        "targets_dropped_without_stated_reason": [
            r["target"] for r in acc_rows
            if r["panel_disposition"] == "DROPPED WITHOUT STATED REASON"],
        "broad_domain_targets": {t: repro[t] for t in KEYWORD_TARGETS
                                 if repro[t] > MAX_FAMILIES_BROAD},
        "scheme_prevalence": allprev.to_dict("index"),
        "schemeB_family_choices": schemeB_choice,
        "functional_definition_diagnostics": func_detail,
        "candidate_screening": {
            "scan1_categories_screened": int(len(s1)),
            "scan1_categories_carried_into_panel": int(s1.carried_into_panel.sum()),
            "scan1_categories_screened_then_dropped": sorted(
                s1.loc[~s1.carried_into_panel, "candidate"].tolist()),
            "scan2_families_listed": int(len(s2)),
            "scan2_families_selected": int(s2.selected_for_panel.sum()),
            "selected_families_that_were_NOT_most_prevalent_in_category":
                s2.loc[s2.selected_for_panel
                       & ~s2.is_most_prevalent_in_its_category,
                       ["category", "top_family_id", "prevalence_pct",
                        "example_product"]].to_dict("records"),
        },
    }
    (result("panel_mapping_summary.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(f"\n[05] wrote {result('panel_mapping_summary.json')}")
    print(f"[05] wrote {table('marker_panel_composition.csv')}")
    print(f"[05] wrote {table('S3_target_family_mapping.csv')}")
    print(f"[05] wrote {table('S4_candidate_screening.csv')}")


if __name__ == "__main__":
    main()
