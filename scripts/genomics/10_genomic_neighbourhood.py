#!/usr/bin/env python3
"""Stage 10 - genomic-neighbourhood analysis of the targeted determinants.

Tests whether determinants whose co-occurrence is statistically detectable
are also physically linked, and does the same for the srfABC genes and for
the acquired class C beta-lactamases.

For every genome carrying at least two members of a target set the script
recovers contig, start, stop and strand from the pan-genome annotation,
computes the real intergenic distance and the number of intervening coding
sequences, and classifies each pair as same-contig/clustered
(<= NEIGHBOURHOOD_BP), same-contig/distant, or different-contig. Assembly
fragmentation is handled explicitly: a pair on different contigs is reported
as UNRESOLVED rather than unlinked whenever either gene lies within
CONTIG_EDGE_BP of a contig end, so that a limit of the assembly is never
read as a biological separation.

Flanking regions are screened for mobile-genetic-element signatures, so that
island or plasmid context is reported as evidence rather than assumed.

Inputs (read-only):
  $ECC_DATA_ROOT/intermediate/gene_table.csv.gz
  $ECC_DATA_ROOT/intermediate/protein_domain_hits.csv.gz
Outputs:
  tables/main/genomic_neighbourhoods.csv
  tables/supplementary/S13_neighbourhood_gene_loci.csv
  tables/supplementary/S14_mobile_element_context.csv
  tables/supplementary/S24_cdi_locus_architecture.csv
  results/genomic_neighbourhood/neighbourhood_analysis.json
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, result, table                      # noqa: E402

GT = DATA / "intermediate/gene_table.csv.gz"
DOM = DATA / "intermediate/protein_domain_hits.csv.gz"

NEIGHBOURHOOD_BP = 20_000     # pre-specified clustering criterion
CONTIG_EDGE_BP = 5_000        # a gene this close to a contig end may be split
CDI_LOCUS_BP = 10_000         # immunity-to-TPS distance defining a candidate CDI locus
FLANK_GENES = 10              # CDS on each side screened for MGE signatures

MGE_PATTERNS = (r"transposase|insertion sequence|\bIS[0-9]|integrase|"
                r"recombinase|\bphage\b|prophage|conjugal transfer|\btra[A-Z]\b|"
                r"relaxase|mobilization|plasmid|replication initiat|"
                r"type IV secretion|\bparA\b|\bparB\b|toxin-antitoxin|"
                r"resolvase|site-specific")

# gene sets analysed; families taken from the panel mapping of stage 5
TARGET_FAMILIES = {
    "Hemagglutinin_single_cluster": ["YA49_RS07295", "YA49_RS24100", "DP202_RS05770",
                                "DP202_RS24475", "SG72_RS04870",
                                "H9Q89_RS25290", "LWU68_RS18245",
                                "LWU68_RS09455"],
    "TPS_ambiguous_family": ["ABR32_RS12825"],
    "Flagellin_single_cluster": ["CGQ17_RS18255"],
    "TssG_single_cluster": ["DR74_RS09860"],
    "TssG_second_locus": ["DR74_RS13740"],
    "SrfA": ["P698_RS0104865", "HWQ17_RS10935"],
    "SrfB": ["P698_RS0104860", "HWQ17_RS10940"],
    "SrfC": ["DR74_RS13555", "HWQ17_RS10945"],
    "AmpC_chromosomal": ["L8P05_RS20430"],
    "AmpC_acquired_DHA1": ["DD600_RS24445"],
    "AmpC_acquired_CMY": ["LGR88_RS25590"],
    "CdiA_toxin_family": ["P698_RS23625"],
}

PAIR_SETS = {
    "module_hypothesis": ["Hemagglutinin_single_cluster", "Flagellin_single_cluster",
                          "TssG_single_cluster"],
    "srf_cluster": ["SrfA", "SrfB", "SrfC"],
    "ampc": ["AmpC_chromosomal", "AmpC_acquired_DHA1", "AmpC_acquired_CMY"],
    "tps_vs_module": ["TPS_ambiguous_family", "Flagellin_single_cluster",
                      "TssG_single_cluster"],
}


def main() -> None:
    print("[10] loading gene table ...")
    gt = pd.read_csv(GT)
    gt = gt.sort_values(["genome", "contig", "start"]).reset_index(drop=True)
    gt["idx_on_contig"] = gt.groupby(["genome", "contig"]).cumcount()
    fam_to_target = {f: t for t, fl in TARGET_FAMILIES.items() for f in fl}
    gt["target"] = gt.family_id.map(fam_to_target)
    hits = gt[gt.target.notna()].copy()
    print(f"[10] {len(hits)} target gene instances across "
          f"{hits.genome.nunique()} genomes")

    # ---- locus table -----------------------------------------------------
    loci = hits[["genome", "target", "family_id", "gene_id", "protein_name",
                 "contig", "contig_len", "contig_is_circular", "start", "stop",
                 "strand", "idx_on_contig", "product", "is_fragment",
                 "partition"]].copy()
    loci["dist_to_contig_start"] = loci.start
    loci["dist_to_contig_end"] = loci.contig_len - loci.stop
    loci["near_contig_edge"] = (
        (loci.dist_to_contig_start <= CONTIG_EDGE_BP)
        | (loci.dist_to_contig_end <= CONTIG_EDGE_BP))
    loci.sort_values(["genome", "target"]).to_csv(
        table("S13_neighbourhood_gene_loci.csv"), index=False)
    print(f"[10] wrote {table('S13_neighbourhood_gene_loci.csv')}")

    # ---- pairwise neighbourhood ------------------------------------------
    rows = []
    for gen, sub in hits.groupby("genome"):
        by_t = {t: s for t, s in sub.groupby("target")}
        for setname, targets in PAIR_SETS.items():
            present = [t for t in targets if t in by_t]
            for t1, t2 in itertools.combinations(present, 2):
                best = None
                for r1 in by_t[t1].itertuples():
                    for r2 in by_t[t2].itertuples():
                        same = r1.contig == r2.contig
                        if same:
                            gap = max(r2.start - r1.stop, r1.start - r2.stop, 0)
                            n_between = abs(r1.idx_on_contig
                                            - r2.idx_on_contig) - 1
                        else:
                            gap = np.nan
                            n_between = np.nan
                        cand = (0 if same else 1,
                                gap if same else float("inf"))
                        if best is None or cand < best[0]:
                            best = (cand, dict(
                                genome=gen, gene_set=setname,
                                target1=t1, target2=t2,
                                gene1=r1.gene_id, gene2=r2.gene_id,
                                family1=r1.family_id, family2=r2.family_id,
                                contig1=r1.contig, contig2=r2.contig,
                                contig1_len=r1.contig_len,
                                contig2_len=r2.contig_len,
                                start1=r1.start, stop1=r1.stop,
                                strand1=r1.strand,
                                start2=r2.start, stop2=r2.stop,
                                strand2=r2.strand,
                                same_contig=bool(same),
                                intergenic_distance_bp=gap,
                                n_intervening_cds=n_between,
                                same_strand=(r1.strand == r2.strand),
                                gene1_near_contig_edge=bool(
                                    min(r1.start,
                                        r1.contig_len - r1.stop) <= CONTIG_EDGE_BP),
                                gene2_near_contig_edge=bool(
                                    min(r2.start,
                                        r2.contig_len - r2.stop) <= CONTIG_EDGE_BP),
                            ))
                if best:
                    rows.append(best[1])

    nb = pd.DataFrame(rows)

    # For a pair on two contigs, the genes can only be within the
    # neighbourhood distance if the two contigs abut and both genes lie near
    # the join. The minimum separation consistent with the assembly is
    # therefore the sum of each gene's distance to its nearest contig end.
    # Anything less than NEIGHBOURHOOD_BP leaves the question open; the
    # a fixed edge rule would not bound the separation correctly, which
    # not bound the separation and so overstated what the data resolve.
    nb["gene1_dist_to_nearest_contig_end"] = nb.apply(
        lambda r: min(r.start1, r.contig1_len - r.stop1), axis=1)
    nb["gene2_dist_to_nearest_contig_end"] = nb.apply(
        lambda r: min(r.start2, r.contig2_len - r.stop2), axis=1)
    nb["min_possible_separation_bp"] = np.where(
        nb.same_contig, nb.intergenic_distance_bp,
        nb.gene1_dist_to_nearest_contig_end
        + nb.gene2_dist_to_nearest_contig_end)

    def classify(r) -> str:
        if r.same_contig:
            return ("same_contig_within_neighbourhood"
                    if r.intergenic_distance_bp <= NEIGHBOURHOOD_BP
                    else "same_contig_beyond_neighbourhood")
        if r.min_possible_separation_bp < NEIGHBOURHOOD_BP:
            return "different_contig_UNRESOLVED_could_be_within"
        return "different_contig_RESOLVED_beyond_neighbourhood"

    nb["linkage_class"] = nb.apply(classify, axis=1)
    nb["question_resolvable"] = nb.linkage_class != \
        "different_contig_UNRESOLVED_could_be_within"
    nb.to_csv(table("genomic_neighbourhoods.csv"), index=False)
    print(f"[10] wrote {table('genomic_neighbourhoods.csv')} ({len(nb)} pairs)")

    # ---- mobile-element context ------------------------------------------
    print("[10] screening flanking regions for MGE signatures ...")
    mge_rows = []
    for r in hits.itertuples():
        same = gt[(gt.genome == r.genome) & (gt.contig == r.contig)]
        lo = max(0, r.idx_on_contig - FLANK_GENES)
        hi = r.idx_on_contig + FLANK_GENES + 1
        win = same[(same.idx_on_contig >= lo) & (same.idx_on_contig < hi)]
        win = win[win.gene_id != r.gene_id]
        mge = win[win["product"].str.contains(MGE_PATTERNS, case=False,
                                              na=False, regex=True)]
        mge_rows.append({
            "genome": r.genome, "target": r.target, "gene_id": r.gene_id,
            "family_id": r.family_id, "contig": r.contig,
            "contig_len": r.contig_len,
            "n_flanking_cds_examined": int(len(win)),
            "n_mge_signature_cds": int(len(mge)),
            "mge_products": "; ".join(sorted(set(mge["product"]))[:6]),
            "on_short_contig_lt50kb": bool(r.contig_len < 50_000),
            "near_contig_edge": bool(min(r.start, r.contig_len - r.stop)
                                     <= CONTIG_EDGE_BP),
        })
    mg = pd.DataFrame(mge_rows)
    mg.to_csv(table("S14_mobile_element_context.csv"), index=False)
    print(f"[10] wrote {table('S14_mobile_element_context.csv')}")

    # ---- summary ---------------------------------------------------------
    summary = {}
    for setname, grp in nb.groupby("gene_set"):
        per_pair = {}
        for (t1, t2), g in grp.groupby(["target1", "target2"]):
            same = g[g.same_contig]
            n_res = int(g.question_resolvable.sum())
            n_unres = int((~g.question_resolvable).sum())
            n_within = int((g.linkage_class
                            == "same_contig_within_neighbourhood").sum())
            per_pair[f"{t1} x {t2}"] = {
                "n_genomes_with_both": int(len(g)),
                "n_same_contig": int(g.same_contig.sum()),
                "pct_same_contig": round(100 * g.same_contig.mean(), 1),
                "n_resolvable": n_res,
                "n_unresolved_by_assembly": n_unres,
                "pct_unresolved_by_assembly": round(100 * n_unres / len(g), 1),
                "n_within_20kb_among_resolvable": n_within,
                "pct_within_20kb_among_resolvable": round(
                    100 * n_within / n_res, 1) if n_res else None,
                "n_different_contig_resolved_beyond": int(
                    (g.linkage_class
                     == "different_contig_RESOLVED_beyond_neighbourhood").sum()),
                "min_possible_separation_bp_unresolved": {
                    "min": int(g.loc[~g.question_resolvable,
                                     "min_possible_separation_bp"].min()),
                    "max": int(g.loc[~g.question_resolvable,
                                     "min_possible_separation_bp"].max()),
                } if n_unres else None,
                "intergenic_distance_bp_same_contig": {
                    "min": int(same.intergenic_distance_bp.min()),
                    "median": float(same.intergenic_distance_bp.median()),
                    "max": int(same.intergenic_distance_bp.max()),
                } if len(same) else None,
                "n_intervening_cds_same_contig_median": float(
                    same.n_intervening_cds.median()) if len(same) else None,
                "pct_same_strand_when_within_20kb": round(
                    100 * g.loc[g.linkage_class
                                == "same_contig_within_neighbourhood",
                                "same_strand"].mean(), 1) if n_within else None,
            }
        summary[setname] = per_pair

    mge_summary = {}
    for t, g in mg.groupby("target"):
        mge_summary[t] = {
            "n_gene_instances": int(len(g)),
            "n_with_mge_signature_within_10_cds": int(
                (g.n_mge_signature_cds > 0).sum()),
            "pct_with_mge_signature": round(
                100 * (g.n_mge_signature_cds > 0).mean(), 1),
            "median_mge_cds_in_window": float(g.n_mge_signature_cds.median()),
            "n_on_contig_shorter_than_50kb": int(g.on_short_contig_lt50kb.sum()),
            "n_near_contig_edge": int(g.near_contig_edge.sum()),
            "median_contig_len": float(g.contig_len.median()),
        }

    # ---- CDI locus architecture ------------------------------------------
    # A functional CDI system needs a CdiB-like outer-membrane transporter, a
    # CdiA-like TPS exotoxin and a cognate CdiI immunity protein, encoded
    # together. Counting CDI-annotated families says nothing about whether
    # such a locus exists, so the co-location is checked directly: a genome is
    # scored as carrying a candidate CDI-like locus when an immunity-protein
    # gene lies within CDI_LOCUS_BP of a two-partner-secretion gene on the
    # same contig. This is a necessary, not a sufficient, condition.
    print("[10] checking CDI locus architecture ...")
    low = gt["product"].fillna("").str.lower()
    imm = gt[low.str.contains(
        r"contact-dependent growth inhibition system immunity|"
        r"cdi toxin immunity|\bcdii\b|toxin.?immunity protein system",
        regex=True, na=False)]
    tps = gt[low.str.contains(
        r"two-partner secretion|hemagglutinin|haemagglutinin|"
        r"contact-dependent inhibition", regex=True, na=False)]
    cdi_rows = []
    for gen in sorted(gt.genome.unique()):
        gi = imm[imm.genome == gen]
        gtps = tps[tps.genome == gen]
        best = None
        for r in gi.itertuples():
            same = gtps[gtps.contig == r.contig]
            for s in same.itertuples():
                d = max(s.start - r.stop, r.start - s.stop, 0)
                if best is None or d < best[0]:
                    best = (d, r.gene_id, s.gene_id, s.product)
        cdi_rows.append({
            "genome": gen,
            "n_immunity_genes": int(len(gi)),
            "n_tps_or_cdi_genes": int(len(gtps)),
            "min_immunity_to_tps_distance_bp": best[0] if best else None,
            "immunity_gene": best[1] if best else "",
            "partner_gene": best[2] if best else "",
            "partner_product": best[3] if best else "",
            "candidate_cdi_locus": bool(best is not None
                                        and best[0] <= CDI_LOCUS_BP),
        })
    cdi = pd.DataFrame(cdi_rows)
    cdi.to_csv(table("S24_cdi_locus_architecture.csv"), index=False)
    print(f"[10] wrote {table('S24_cdi_locus_architecture.csv')}")

    report = {
        "criteria": {
            "neighbourhood_bp": NEIGHBOURHOOD_BP,
            "cdi_locus_bp": CDI_LOCUS_BP,
            "contig_edge_bp": CONTIG_EDGE_BP,
            "flanking_cds_each_side": FLANK_GENES,
            "mge_regex": MGE_PATTERNS,
            "fragmentation_handling": (
                "for a pair on different contigs the minimum separation "
                "consistent with the assembly is the sum of each gene's "
                "distance to its nearest contig end; the pair is classed "
                "UNRESOLVED when that sum is below the neighbourhood "
                "distance, and RESOLVED beyond the neighbourhood otherwise. "
                "Separate contigs are never treated as evidence of distance"),
        },
        "assembly_context": {
            "n_genomes": int(gt.genome.nunique()),
            "median_contigs_per_genome": float(
                gt.groupby("genome").contig.nunique().median()),
            "max_contigs_per_genome": int(
                gt.groupby("genome").contig.nunique().max()),
            "n_genomes_single_contig": int(
                (gt.groupby("genome").contig.nunique() == 1).sum()),
        },
        "pairwise_linkage": summary,
        "mobile_element_context": mge_summary,
        "cdi_locus_architecture": {
            "definition": (
                "a CDI immunity-protein gene within "
                f"{CDI_LOCUS_BP:,} bp of a two-partner-secretion or "
                "CDI-annotated gene on the same contig; necessary but not "
                "sufficient for a functional CDI system"),
            "n_genomes_with_an_immunity_gene": int((cdi.n_immunity_genes > 0).sum()),
            "n_genomes_with_candidate_cdi_locus": int(cdi.candidate_cdi_locus.sum()),
            "pct_genomes_with_candidate_cdi_locus": round(
                100 * cdi.candidate_cdi_locus.mean(), 1),
            "median_immunity_to_tps_distance_bp": float(
                cdi.min_immunity_to_tps_distance_bp.median()),
            "caveat": ("CdiB was not required because no protein in the "
                       "pan-genome matches the CdiB/TpsB Pfam model PF12545, "
                       "so transporter presence could not be verified; "
                       "completeness of these loci is therefore unproven"),
        },
    }
    (result("neighbourhood_analysis.json")).write_text(
        json.dumps(report, indent=2, default=str), encoding="utf-8")
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    main()
