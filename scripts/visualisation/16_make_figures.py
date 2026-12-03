#!/usr/bin/env python3
"""Generate every figure from the stored results.

Design rules applied throughout (light print surface, no dual axes):
  * magnitude is encoded with a single-hue ordinal ramp, never a rainbow;
  * categorical hues are taken in a fixed, colour-vision-deficiency-checked
    order and are never cycled;
  * every series is identified by a direct label or a legend, so identity is
    never carried by colour alone;
  * grid lines and axes are recessive, marks are thin, and values are
    labelled selectively rather than on every mark.

Each figure is written as 300 dpi PNG and as vector PDF and SVG, and a
manifest records every figure with its caption and its source files.

Inputs (read-only): the tables and JSON written by stages 1 to 22.
Outputs:
  figures/main/*.png, *.svg, *.pdf
  figures/supplementary/*.png, *.svg, *.pdf
  figures/figure_manifest.csv
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import DATA, FIGURES, PROC, figure_path, result, table  # noqa: E402

INT = DATA / "intermediate"

# ---- design tokens -------------------------------------------------------
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
BLUE = {100: "#cde2fb", 250: "#86b6ef", 350: "#5598e7", 450: "#2a78d6",
        550: "#1c5cab", 650: "#104281"}
DIVERGE = ("#2a78d6", "#f0efec", "#d03b3b")
ORDINAL3 = [BLUE[250], BLUE[450], BLUE[650]]       # rare -> shell -> core

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "font.family": "sans-serif",
    "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"],
    "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.7,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.labelcolor": INK, "text.color": INK,
    "grid.color": GRID, "grid.linewidth": 0.6,
    "legend.frameon": False, "axes.spines.top": False,
    "axes.spines.right": False, "lines.linewidth": 1.6,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.04,
})

MANIFEST: list[dict] = []


def save(fig, name: str, caption: str, sources: str) -> None:
    for ext in ("png", "svg", "pdf"):
        fig.savefig(figure_path(name, ext), dpi=300)
    plt.close(fig)
    MANIFEST.append({"figure": name, "caption": caption,
                     "data_sources": sources,
                     "files": f"{name}.png; {name}.svg; {name}.pdf"})
    print(f"[16] {name}")


def tidy(ax, ygrid: bool = True) -> None:
    ax.grid(axis="y" if ygrid else "x", alpha=1.0, zorder=0)
    ax.set_axisbelow(True)


# =========================================================================
def fig1_rarefaction() -> None:
    c = pd.read_csv(PROC / "pangenome_rarefaction.csv")
    h = json.loads((result("heaps_law.json")).read_text())
    f = h["fit_nls_all_replicates"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))

    ax = axes[0]
    ax.fill_between(c.n_genomes, c.ci_lo_families, c.ci_hi_families,
                    color=BLUE[100], lw=0, zorder=1,
                    label="95% range of 500 genome orders")
    ax.plot(c.n_genomes, c.mean_families, color=BLUE[450], zorder=3,
            label="observed mean")
    n = c.n_genomes.to_numpy(float)
    ax.plot(n, f["kappa"] * n ** f["gamma"], color=CAT[1], ls="--", lw=1.4,
            zorder=4, label="Heaps' law fit")
    ax.set_xlabel("Number of genomes sampled")
    ax.set_ylabel("Cumulative gene families")
    ax.set_title("A  Pan-genome accumulation", loc="left", color=INK)
    ax.annotate(
        f"$\\gamma$ = {f['gamma']:.3f}  (95% CI "
        f"{f['gamma_ci95'][0]:.3f}–{f['gamma_ci95'][1]:.3f})\n"
        f"$\\kappa$ = {f['kappa']:.0f}   $R^2$ = {f['r2']:.3f}\n"
        f"{int(c.mean_families.iloc[-1]):,} families at n = 148",
        xy=(0.04, 0.96), xycoords="axes fraction", va="top", ha="left",
        fontsize=8, color=INK2)
    ax.legend(loc="lower right")
    tidy(ax)

    ax = axes[1]
    nd = h["new_gene_decay_fit"]
    ax.fill_between(c.n_genomes,
                    np.maximum(c.mean_new_families - c.sd_new_families, 0),
                    c.mean_new_families + c.sd_new_families,
                    color=BLUE[100], lw=0, zorder=1, label="$\\pm$1 SD")
    ax.plot(c.n_genomes, c.mean_new_families, color=BLUE[450], zorder=3,
            label="new families per added genome")
    m = c.n_genomes >= 2
    ax.plot(c.n_genomes[m], nd["A"] * c.n_genomes[m] ** (-nd["alpha"]),
            color=CAT[1], ls="--", lw=1.4, zorder=4, label="power-law fit")
    ax.set_xlabel("Number of genomes sampled")
    ax.set_ylabel("New gene families added")
    ax.set_yscale("log")
    ax.set_title("B  New-family decay", loc="left", color=INK)
    ax.annotate(
        f"$\\alpha$ = {nd['alpha']:.3f} (95% CI "
        f"{nd['alpha_ci95'][0]:.3f}–{nd['alpha_ci95'][1]:.3f})\n"
        f"$\\alpha$ < 1 $\\Rightarrow$ open pan-genome\n"
        f"{nd['mean_new_families_at_n148']:.0f} new families at the 148th genome",
        xy=(0.96, 0.96), xycoords="axes fraction", va="top", ha="right",
        fontsize=8, color=INK2)
    ax.legend(loc="lower left")
    tidy(ax)
    fig.tight_layout()
    save(fig, "pan_genome_accumulation",
         ("Pan-genome accumulation across 148 Enterobacter cloacae genomes. "
          "(A) Cumulative gene families against the number of genomes sampled "
          "(500 random genome orders, sampling without replacement); the band "
          "is the 2.5-97.5 percentile range across orders and the dashed line "
          "is the Heaps' law fit to all replicate observations. (B) Families "
          "added by each additional genome, with a power-law fit; an exponent "
          "below 1 implies a non-saturating pan-genome."),
         "pangenome_rarefaction.csv; heaps_law.json")


# =========================================================================
def fig2_composition() -> None:
    a = json.loads((result("pangenome_partition_summary.json")).read_text())
    pc = a["partition_file_counts"]
    prof = a["partition_frequency_profile"]
    sens_dir = INT / "partition_sensitivity"

    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9),
                             gridspec_kw={"width_ratios": [1.0, 1.25, 1.1]})

    ax = axes[0]
    names = ["cloud", "shell", "persistent"]
    vals = [pc[n] for n in names]
    total = sum(vals)
    bars = ax.barh(names, vals, color=ORDINAL3, height=0.62, zorder=3)
    for b, v in zip(bars, vals):
        ax.text(v + total * 0.015, b.get_y() + b.get_height() / 2,
                f"{v:,}  ({100 * v / total:.1f}%)", va="center",
                fontsize=8, color=INK)
    ax.set_xlim(0, total * 1.32)
    ax.set_xlabel("Gene families")
    ax.set_title(f"A  Partitions (n = {total:,})", loc="left", color=INK)
    ax.set_yticks(range(3))
    ax.set_yticklabels(["Cloud", "Shell", "Persistent"], color=INK)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)

    ax = axes[1]
    ff = pd.read_csv(PROC / "family_frequency.csv")
    for i, name in enumerate(["persistent", "shell", "cloud"]):
        sub = ff[ff.partition == name]
        ax.hist(100 * sub.frequency, bins=np.arange(0, 102, 2),
                color=ORDINAL3[2 - i], alpha=1.0,
                label=name.capitalize(), zorder=3 - i * 0.1)
    ax.set_yscale("log")
    ax.set_xlabel("Genomes carrying the family (%)")
    ax.set_ylabel("Gene families")
    ax.set_title("B  Occupancy by partition", loc="left", color=INK)
    ax.annotate(
        "the persistent partition spans "
        f"{100 * prof['persistent']['freq_min']:.0f}–100% occupancy;\n"
        f"{prof['persistent']['n_below_95pct']:,} of its families are in "
        "fewer than 95% of genomes",
        xy=(0.98, 0.62), xycoords="axes fraction", va="top", ha="right",
        fontsize=7.0, color=INK2)
    ax.legend(loc="upper center", ncol=3, columnspacing=0.9,
              handletextpad=0.4, fontsize=7.2)
    tidy(ax)

    ax = axes[2]
    labels, pers, shel, clou = [], [], [], []
    for lab in ["K2_b0", "K3_b0", "K4_b0", "K5_b0", "K6_b0",
                "K3_b2.5", "Kauto_b0", "Kauto_b2.5"]:
        d = sens_dir / lab / "partitions"
        if not (d / "persistent.txt").exists():
            continue
        def cnt(f):
            p = d / f"{f}.txt"
            return sum(1 for _ in p.open()) if p.exists() else 0
        labels.append(lab.replace("_b", ", $\\beta$="))
        pers.append(cnt("persistent"))
        shel.append(cnt("shell"))
        clou.append(cnt("cloud"))
    tot = np.array(pers) + np.array(shel) + np.array(clou)
    x = np.arange(len(labels))
    bp = 100 * np.array(pers) / tot
    bs = 100 * np.array(shel) / tot
    bc = 100 * np.array(clou) / tot
    ax.bar(x, bp, color=ORDINAL3[2], label="Persistent", zorder=3, width=0.72)
    ax.bar(x, bs, bottom=bp + 0.6, color=ORDINAL3[1], label="Shell",
           zorder=3, width=0.72)
    ax.bar(x, bc, bottom=bp + bs + 1.2, color=ORDINAL3[0], label="Cloud",
           zorder=3, width=0.72)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=6.8, color=INK, rotation=60,
                       ha="right", rotation_mode="anchor")
    ax.set_ylabel("Share of gene families (%)")
    ax.set_ylim(0, 106)
    ax.set_title("C  Partition sensitivity", loc="left", color=INK)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.38), fontsize=7,
              ncol=3, columnspacing=0.8, handletextpad=0.35)
    tidy(ax)
    fig.tight_layout()
    save(fig, "pan_genome_composition",
         ("Pan-genome composition and its stability. (A) Family counts in the "
          "partition at K = 3, beta = 0. (B) Occupancy distribution of "
          "each partition, showing that the persistent partition is not a "
          "fixed occupancy threshold. (C) The same partition recomputed on "
          "copies of the pan-genome under alternative numbers of partitions "
          "and with graph smoothing enabled; automatic model selection "
          "returns K = 3."),
         "pangenome_partition_summary.json; family_frequency.csv; partition_sensitivity/")


# =========================================================================
def fig3_prevalence_by_scheme() -> None:
    prev = pd.read_csv(table("marker_prevalence_by_scheme.csv"))
    order = ["Ribonuclease_E", "CTP_Synthase", "Beta_N_acetylhexosaminidase",
             "TrmG_Methyltransferase", "PFL_Activating_Protein",
             "Fimbrial_FimA", "Enterobactin_EntC",
             "FlhC_Flagellar_Regulator", "SrfA_family", "SrfC_Virulence",
             "SrfB_Virulence", "T6SS_TssG", "Flagellin_structural",
             "Hemagglutinin", "AmpC_intrinsic", "AmpC_acquired_ESBL",
             "CDI_Toxin"]
    pretty = {
        "Ribonuclease_E": "Ribonuclease E", "CTP_Synthase": "CTP synthase",
        "Beta_N_acetylhexosaminidase": "$\\beta$-N-acetylhexosaminidase",
        "TrmG_Methyltransferase": "TrmG/RlmN methyltransferase",
        "PFL_Activating_Protein": "PFL-activating protein",
        "Fimbrial_FimA": "FimA", "Enterobactin_EntC": "EntC",
        "FlhC_Flagellar_Regulator": "FlhC", "SrfA_family": "SrfA",
        "SrfC_Virulence": "SrfC", "SrfB_Virulence": "SrfB",
        "T6SS_TssG": "T6SS TssG", "Flagellin_structural": "Flagellin",
        "Hemagglutinin": "Hemagglutinin / TPS",
        "AmpC_intrinsic": "AmpC, chromosomal",
        "AmpC_acquired_ESBL": "AmpC, acquired", "CDI_Toxin": "CDI"}
    alias = {
        "Hemagglutinin": ["Hemagglutinin", "Hemagglutinin_TPS",
                          "TPS_or_haemagglutinin_repeat"],
        "Flagellin_structural": ["Flagellin_structural", "Flagellin_domain"],
        "T6SS_TssG": ["T6SS_TssG", "TssG_domain"],
        "AmpC_intrinsic": ["AmpC_intrinsic", "AmpC_chromosomal",
                           "Beta_lactamase_domain"],
        "AmpC_acquired_ESBL": ["AmpC_acquired_ESBL", "AmpC_acquired"],
        "CDI_Toxin": ["CDI_Toxin", "CDI_system_any"],
        "SrfB_Virulence": ["SrfB_Virulence", "SrfB_domain"],
        "Fimbrial_FimA": ["Fimbrial_FimA", "Fimbrial_domain"],
    }
    schemes = ["A_single_cluster", "B_curated_family", "C_gene_annotation",
               "D_function_closure", "E_protein_domain"]
    sch_label = {"A_single_cluster": "A  single cluster",
                 "B_curated_family": "B  curated family",
                 "C_gene_annotation": "C  gene annotation",
                 "D_function_closure": "D  function level",
                 "E_protein_domain": "E  protein domain"}

    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    y = np.arange(len(order))[::-1]
    off = np.linspace(-0.3, 0.3, len(schemes))
    for si, s in enumerate(schemes):
        sub = prev[prev.scheme == s].set_index("gene")
        xs, ys, lo, hi = [], [], [], []
        for gi, g in enumerate(order):
            cand = [g] + alias.get(g, [])
            col = next((c for c in cand if c in sub.index), None)
            if col is None:
                continue
            r = sub.loc[col]
            xs.append(r.prevalence_pct)
            ys.append(y[gi] + off[si])
            lo.append(r.prevalence_pct - r.wilson_ci_low_pct)
            hi.append(r.wilson_ci_high_pct - r.prevalence_pct)
        ax.errorbar(xs, ys, xerr=[lo, hi], fmt="o", ms=3.6, lw=0,
                    elinewidth=1.0, color=CAT[si], ecolor=CAT[si],
                    capsize=0, zorder=3, label=sch_label[s])
    ax.axvline(97, color=AXIS, ls=":", lw=0.9, zorder=1)
    ax.axvline(15, color=AXIS, ls=":", lw=0.9, zorder=1)
    ax.text(97, len(order) - 0.2, "97%", color=MUTED, fontsize=7, ha="center")
    ax.text(15, len(order) - 0.2, "15%", color=MUTED, fontsize=7, ha="center")
    for gi, g in enumerate(order):
        if g in ("SrfB_Virulence", "Flagellin_structural", "CDI_Toxin",
                 "Hemagglutinin"):
            ax.axhspan(y[gi] - 0.46, y[gi] + 0.46, color="#f4f3ef",
                       zorder=0)
    ax.set_yticks(y)
    ax.set_yticklabels([pretty[g] for g in order], color=INK)
    ax.set_xlim(-3, 108)
    ax.set_xlabel("Prevalence across 148 genomes (%)  with 95% Wilson interval")
    ax.set_title("Gene prevalence depends on how presence is called",
                 loc="left", color=INK)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=5,
              columnspacing=1.1, handletextpad=0.4)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save(fig, "marker_distribution",
         ("Prevalence of each panel target under five of the six "
          "presence-calling schemes, with 95% Wilson intervals. The sixth, "
          "the restricted function-level closure (D-pure), is reported in "
          "Table 3 and, for the CDI targets it matters most to, in Figure 6C. "
          "A: the single-cluster call (one or "
          "more keyword-matched MMseqs2 families, cross-target-ambiguous "
          "families removed). B: a single curated family whose members "
          "predominantly carry the target annotation. C: the genome has a gene "
          "annotated as the target. D: the genome carries a member of any "
          "family in which the target annotation occurs. E: the genome encodes "
          "the corresponding Pfam domain, from a search of all 148 proteomes. "
          "Shaded rows mark the four targets whose prevalence changes "
          "materially between schemes."),
         "marker_prevalence_by_scheme.csv")


# =========================================================================
def fig4_forest() -> None:
    prio = pd.read_csv(table("priority_associations_all_schemes.csv"))
    pairs = ["Hemagglutinin x Flagellin_structural",
             "T6SS_TssG x Flagellin_structural",
             "SrfA_family x SrfC_Virulence",
             "Hemagglutinin x CDI_Toxin"]
    nice = {pairs[0]: "Hemagglutinin / TPS  ×  flagellin",
            pairs[1]: "T6SS TssG  ×  flagellin",
            pairs[2]: "SrfA  ×  SrfC",
            pairs[3]: "Hemagglutinin / TPS  ×  CDI"}
    sch = ["A_single_cluster", "B_curated_family", "C_gene_annotation",
           "D_function_closure", "Dpure_function_closure", "E_protein_domain"]
    sl = {"A_single_cluster": "A single cluster", "B_curated_family": "B curated",
          "C_gene_annotation": "C gene annot.", "D_function_closure": "D function",
          "Dpure_function_closure": "D-pure function",
          "E_protein_domain": "E domain"}
    fig, (ax, axt) = plt.subplots(
        1, 2, figsize=(7.4, 8.2), gridspec_kw={"width_ratios": [2.6, 0.9],
                                               "wspace": 0.02})
    ypos, ylab = [], []
    y = 0.0
    for p in pairs:
        sub = prio[prio.priority_pair == p]
        y -= 1.4
        ax.text(0.0, y, nice[p], transform=ax.get_yaxis_transform(),
                fontsize=8.4, color=INK, fontweight="bold", va="center",
                ha="left", clip_on=False)
        for s in sch:
            r = sub[sub.scheme == s]
            if r.empty:
                continue
            r = r.iloc[0]
            y -= 1.6
            ypos.append(y)
            ylab.append(sl[s])
            if not r.estimable:
                note = str(r.get("estimability_note", ""))
                excluded = note.startswith("EXCLUDED BY DESIGN")
                ax.plot([1], [y], marker="x", ms=6, color=MUTED, zorder=3)
                axt.text(0.02, y,
                         ("not reported: overlapping\ntarget definitions"
                          if excluded else
                          "not estimable:\none gene is invariant"),
                         va="center", fontsize=6.8, color=INK2,
                         linespacing=1.2)
                continue
            orv, lo, hi = r.or_conditional_mle, r.or_ci_low, r.or_ci_high
            lo = max(lo, 1e-3) if np.isfinite(lo) and lo > 0 else 1e-3
            hi = min(hi, 1e5) if np.isfinite(hi) else 1e5
            unbounded = not np.isfinite(orv)
            xx = min(max(orv, 1e-3), 1e5) if not unbounded else 1e5
            variant = s == "Dpure_function_closure"
            ci = sch.index("D_function_closure") if variant else sch.index(s)
            ax.plot([lo, hi], [y, y], color=CAT[ci], lw=1.5, zorder=3,
                    solid_capstyle="butt",
                    ls=(0, (3, 1.6)) if variant else "-")
            ax.plot([xx], [y], marker=">" if unbounded else "o", ms=4.5,
                    color=CAT[ci], zorder=4,
                    markerfacecolor="white" if variant else CAT[ci],
                    markeredgewidth=1.4 if variant else 0)
            lbl = ("unbounded" if unbounded else f"{orv:,.1f}")
            axt.text(0.02, y, f"OR {lbl}\np = {r.fisher_p:.2g}", va="center",
                     fontsize=6.8, color=INK2, linespacing=1.2)
        y -= 1.0
    ax.axvline(1, color=AXIS, lw=0.9, zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(8e-4, 3e5)
    ax.set_ylim(y, 0)
    ax.set_yticks(ypos)
    ax.set_yticklabels(ylab, color=INK, fontsize=7.6)
    ax.set_xlabel("Conditional maximum-likelihood odds ratio\n"
                  "(95% exact interval), log scale")
    ax.set_title("Priority associations under each calling scheme",
                 loc="left", color=INK)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    axt.set_ylim(y, 0)
    axt.set_xlim(0, 1)
    axt.axis("off")
    fig.tight_layout()
    save(fig, "marker_association_forest",
         ("Conditional maximum-likelihood odds ratios with exact 95% "
          "intervals for the four associations of interest, repeated under "
          "each presence-calling scheme. The restricted closure (D-pure) is "
          "drawn in the same colour as the function-level call with a dashed "
          "interval and an open marker, because it is the same call with a "
          "purity requirement rather than a separate scheme. A "
          "right-pointing arrow marks an "
          "estimate that is unbounded because a cell of the table is zero; a "
          "cross marks a pair for which no association is estimable because "
          "one gene is invariant under that scheme, or, in the two function-"
          "level rows of the bottom panel, because the two target "
          "definitions share a gene family and no independent association "
          "between them is measurable. Each scheme resolves a target to its "
          "own column, so the CDI row is the single-cluster CDI call under A, any "
          "CDI annotation under B and C, and the CdiA-CT domain under E; the "
          "columns used are given in Supplementary Table S10. Fisher exact "
          "p-values are uncorrected; corrected values and testing families "
          "are in Table 4 and Supplementary Table S10."),
         "priority_associations_all_schemes.csv")


# =========================================================================
def fig5_neighbourhoods() -> None:
    nb = pd.read_csv(table("genomic_neighbourhoods.csv"))
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1),
                             gridspec_kw={"width_ratios": [1.35, 1.0]})

    ax = axes[0]
    groups = [("Hemagglutinin_single_cluster", "Flagellin_single_cluster",
               "hemagglutinin × flagellin"),
              ("Hemagglutinin_single_cluster", "TssG_single_cluster",
               "hemagglutinin × TssG"),
              ("Flagellin_single_cluster", "TssG_single_cluster",
               "flagellin × TssG"),
              ("SrfA", "SrfB", "srfA × srfB"),
              ("SrfB", "SrfC", "srfB × srfC")]
    nb = nb.drop_duplicates(subset=["genome", "target1", "target2"])
    for i, (t1, t2, lab) in enumerate(groups):
        pair = nb[((nb.target1 == t1) & (nb.target2 == t2))
                  | ((nb.target1 == t2) & (nb.target2 == t1))]
        sub = pair[pair.same_contig]
        d = np.maximum(sub.intergenic_distance_bp.to_numpy(float), 1.0)
        if len(d) == 0:
            continue
        xj = np.random.default_rng(1 + i).normal(0, 0.05, len(d))
        ax.scatter(d, np.full(len(d), -i) + xj, s=9,
                   color=CAT[i % len(CAT)], alpha=0.75, lw=0, zorder=3)
        n_unres = int((~pair.question_resolvable).sum())             if "question_resolvable" in pair else 0
        ax.text(1.0, -i + 0.22,
                f"{lab}" + "\n"
                + f"{len(d)}/{len(pair)} same contig  ·  "
                + f"{n_unres} unresolved",
                fontsize=6.6, color=INK, va="bottom", linespacing=1.25)
    ax.axvline(20_000, color=DIVERGE[2], ls="--", lw=1.1, zorder=2)
    ax.text(20_000 * 1.3, -len(groups) + 0.6, "20 kb criterion",
            color=DIVERGE[2], fontsize=7, va="bottom", rotation=90)
    ax.set_xscale("log")
    ax.set_xlim(0.7, 2e7)
    ax.set_ylim(-len(groups) + 0.55, 1.1)
    ax.set_yticks([])
    ax.set_xlabel("Intergenic distance on the same contig\n"
                  "(bp, log scale; 0 bp plotted at 1)")
    ax.set_title("A  Physical distance between target genes", loc="left",
                 color=INK)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)

    ax = axes[1]
    mg = pd.read_csv(table("S14_mobile_element_context.csv"))
    order = ["AmpC_acquired_DHA1", "AmpC_acquired_CMY", "TPS_ambiguous_family",
             "Flagellin_single_cluster", "Hemagglutinin_single_cluster", "SrfA",
             "TssG_single_cluster", "AmpC_chromosomal"]
    pretty = {"AmpC_acquired_DHA1": "AmpC DHA-1 (acquired)",
              "AmpC_acquired_CMY": "AmpC CMY (acquired)",
              "TPS_ambiguous_family": "TPS/CdiA family",
              "Flagellin_single_cluster": "Flagellin",
              "Hemagglutinin_single_cluster": "Hemagglutinin",
              "SrfA": "SrfA", "TssG_single_cluster": "T6SS TssG",
              "AmpC_chromosomal": "AmpC, chromosomal"}
    pcts, labs, ns = [], [], []
    for t in order:
        s = mg[mg.target == t]
        if s.empty:
            continue
        pcts.append(100 * (s.n_mge_signature_cds > 0).mean())
        labs.append(pretty[t])
        ns.append(len(s))
    yy = np.arange(len(labs))[::-1]
    ax.barh(yy, pcts, color=BLUE[450], height=0.6, zorder=3)
    for y_, p_, n_ in zip(yy, pcts, ns):
        ax.text(p_ + 2, y_, f"{p_:.0f}%  (n = {n_})", va="center",
                fontsize=7.4, color=INK)
    ax.set_yticks(yy)
    ax.set_yticklabels(labs, color=INK, fontsize=7.6)
    ax.set_xlim(0, 122)
    ax.set_xlabel("Gene copies with a mobile-element signature\n"
                  "within 10 flanking CDS (%)")
    ax.set_title("B  Mobile-element context", loc="left", color=INK)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save(fig, "genomic_neighbourhood_analysis",
         ("Physical organisation of the target genes. (A) Intergenic distance "
          "between each pair of targets in the genomes that carry both and in "
          "which both lie on the same contig; each point is one genome. Each "
          "row also states how many genomes the assembly leaves unresolved, "
          "meaning the two genes lie on different contigs whose ends are "
          "close enough that the true separation could still be below 20 kb; "
          "separate contigs are never treated as evidence of distance. Among "
          "the genomes in which the question is resolvable, the srfA-srfB "
          "and srfB-srfC pairs are separated by 5 bp and 0 bp respectively "
          "in every genome, and no genome places hemagglutinin, flagellin or "
          "TssG within the pre-specified 20 kb neighbourhood. (B) Proportion "
          "of gene copies with a transposase, integrase, phage, plasmid or "
          "conjugal-transfer annotation among the ten flanking coding "
          "sequences on either side."),
         "genomic_neighbourhoods.csv; S14_mobile_element_context.csv")


# =========================================================================
def fig6_clustering_jaccard() -> None:
    cv = pd.read_csv(table("S15_cluster_validation.csv"))
    cj = json.loads((result("clustering_jaccard.json")).read_text())
    js = pd.read_csv(table("S16_jaccard_summary.csv"))

    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9),
                             gridspec_kw={"width_ratios": [1.05, 1.0, 1.25]})

    ax = axes[0]
    sub = cv[cv.matrix == "schemeA_full_panel"]
    series = [("silhouette_euclidean_kmeans", "K-means, Euclidean"),
              ("silhouette_jaccard_kmeans", "K-means, scored on Jaccard"),
              ("silhouette_jaccard_hclust", "Hierarchical, Jaccard"),
              ("silhouette_hamming_hclust", "Hierarchical, Hamming")]
    for i, (col, lab) in enumerate(series):
        ax.plot(sub.k, sub[col], marker="o", ms=4, color=CAT[i], label=lab,
                zorder=3)
    ax.axvline(3, color=AXIS, ls=":", lw=0.9, zorder=1)
    ax.annotate("selected\nK = 3", xy=(3, 0.98), xycoords=("data", "axes fraction"),
                color=MUTED, fontsize=7, va="top", ha="center")
    ax.set_xlabel("Number of clusters, K")
    ax.set_ylabel("Mean silhouette width")
    ax.set_xticks([2, 3, 4, 5, 6])
    ax.set_title("A  No optimum at K = 3", loc="left", color=INK)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), fontsize=6.6,
              ncol=1, handletextpad=0.4)
    tidy(ax)

    ax = axes[1]
    ct = pd.DataFrame(cj["circularity"]["k3_cluster_by_driver_profile_crosstab"])
    ct = ct.fillna(0).astype(int)
    im = ax.imshow(ct.to_numpy(), cmap="Blues", aspect="auto",
                   vmin=0, vmax=ct.to_numpy().max())
    for i in range(ct.shape[0]):
        for j in range(ct.shape[1]):
            v = ct.iat[i, j]
            if v:
                ax.text(j, i, str(v), ha="center", va="center", fontsize=7.5,
                        color="white" if v > ct.to_numpy().max() * 0.55
                        else INK)
    ax.set_xticks(range(ct.shape[1]))
    ax.set_xticklabels(ct.columns, fontsize=7, color=INK)
    ax.set_yticks(range(ct.shape[0]))
    ax.set_yticklabels([f"cluster {i}" for i in ct.index], fontsize=7.4,
                       color=INK)
    ax.set_xlabel("Hemagglutinin / flagellin / TssG profile")
    ax.set_title("B  Clusters re-encode three genes", loc="left", color=INK)
    ax.grid(False)

    ax = axes[2]
    want = ["17-target panel", "variable panel genes only (9)",
            "three driver genes only", "whole pan-genome (23,657 families)",
            "persistent families (3958)",
            "accessory = shell + cloud (19699)", "cloud families (17961)"]
    short = ["17-gene panel", "variable panel genes", "three driver genes",
             "whole pan-genome", "persistent families", "accessory families",
             "cloud families"]
    sub = js.set_index("set")
    yy = np.arange(len(want))[::-1]
    for y_, w, s_ in zip(yy, want, short):
        if w not in sub.index:
            continue
        r = sub.loc[w]
        ax.plot([r["q25"], r["q75"]], [y_, y_], color=BLUE[250], lw=4,
                solid_capstyle="butt", zorder=3)
        ax.plot([r["min"], r["max"]], [y_, y_], color=BLUE[250], lw=1,
                zorder=2)
        ax.plot([r["mean"]], [y_], marker="o", ms=5, color=BLUE[650], zorder=4)
        ax.text(1.02, y_, f"{r['mean']:.2f}", va="center", fontsize=7.4,
                color=INK)
    ax.set_yticks(yy)
    ax.set_yticklabels(short, fontsize=7.4, color=INK)
    ax.set_xlim(-0.03, 1.16)
    ax.set_xlabel("Pairwise Jaccard similarity\n(mean, IQR, range)")
    ax.set_title("C  Similarity depends on the feature set", loc="left",
                 color=INK)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save(fig, "accessory_genome_structure",
         ("Accessory-genome structure and the limits of marker-panel similarity. "
          "(A) Mean silhouette width against K for K-means on Euclidean "
          "distances and for hierarchical clustering on binary "
          "distances; no criterion identifies K = 3 as optimal. (B) The "
          "three-group K-means assignment cross-tabulated against the "
          "hemagglutinin/flagellin/TssG presence profile: the clusters are a "
          "re-encoding of those three genes, so testing them for differences "
          "between the clusters is circular. (C) Pairwise Jaccard similarity "
          "computed on different feature sets; the panel mean of 0.91 is "
          "a property of a panel dominated by invariant genes."),
         "S15_cluster_validation.csv; clustering_jaccard.json; "
         "S16_jaccard_summary.csv")


# =========================================================================
def fig7_cdi_validation() -> None:
    cdi = pd.read_csv(table("CDI_family_validation.csv"))
    sens = pd.read_csv(table("S11_cdi_sensitivity_simulation.csv"))
    stats = json.loads((result("statistics.json")).read_text())
    prev = pd.read_csv(table("S5_prevalence_by_calling_scheme.csv"),
                       index_col=0)
    fig, axes = plt.subplots(1, 3, figsize=(10.4, 3.4),
                             gridspec_kw={"width_ratios":
                                          [1.30, 0.95, 1.05]})

    ax = axes[0]
    fams = ["P698_RS23625", "ABR32_RS12825", "SG72_RS04870", "YA49_RS24100",
            "DR74_RS25060", "DR74_RS03450", "HV357_RS12330", "M8N56_RS06445"]
    lab = {"P698_RS23625": "CdiA toxin (1 genome)",
           "ABR32_RS12825": "CDI effector / hemagglutinin\n(ambiguous, 116 genomes)",
           "SG72_RS04870": "TPS protein\n(drives the hemagglutinin call, 86)",
           "YA49_RS24100": "Hemagglutinin repeat (8)",
           "DR74_RS25060": "CDI immunity protein (75)",
           "DR74_RS03450": "CdiI immunity protein (32)",
           "HV357_RS12330": "CDI immunity protein (3)",
           "M8N56_RS06445": "CDI immunity protein (1)"}
    yy = np.arange(len(fams))[::-1]
    for y_, f in zip(yy, fams):
        sub = cdi[cdi.family_id == f]
        if sub.empty:
            continue
        L = sub.protein_length_aa.to_numpy(float)
        tps = sub.has_TPS_PF05860.astype(bool).mean()
        col = CAT[0] if tps > 0.5 else CAT[2]
        lo, hi = L.min(), L.max()
        if hi / lo < 1.06:                       # a single length: show a dot
            ax.plot([np.median(L)], [y_], marker="o", ms=6, color=col,
                    zorder=3, alpha=0.9)
        else:
            ax.plot([lo, hi], [y_, y_], color=col, lw=5,
                    solid_capstyle="butt", alpha=0.85, zorder=3)
            ax.plot([np.median(L)], [y_], marker="|", ms=11, color="white",
                    mew=1.6, zorder=4)
        ax.text(hi * 1.18, y_,
                f"{int(np.median(L)):,} aa"
                + (f"  (n = {len(L)})" if len(L) > 1 else ""),
                va="center", fontsize=7.2, color=INK)
    ax.set_xscale("log")
    ax.set_xlim(30, 2.2e4)
    ax.set_yticks(yy)
    ax.set_yticklabels([lab[f] for f in fams], fontsize=7.0, color=INK)
    ax.set_xlabel("Member protein length (aa, log scale)")
    ax.set_title("A  CDI-related families are two things", loc="left",
                 color=INK)
    ax.legend(handles=[
        Patch(facecolor=CAT[0], label="TPS secretion domain (PF05860) detected"),
        Patch(facecolor=CAT[2], label="no TPS domain: small immunity protein")],
        loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=1, fontsize=7.0)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)

    ax = axes[1]
    ax.plot(sens.true_odds_ratio, 100 * sens["power_nominal_alpha_0.05"],
            marker="o", ms=4, color=CAT[0], zorder=3,
            label="nominal $\\alpha$ = 0.05")
    ax.plot(sens.true_odds_ratio, 100 * sens["power_bonferroni_136_tests"],
            marker="s", ms=4, color=CAT[1], zorder=3,
            label="Bonferroni, 136 tests")
    ax.axvline(0.2, color=AXIS, ls=":", lw=0.9, zorder=1)
    ax.text(0.2, 13, " observed\n OR = 0.20", fontsize=7, color=MUTED)
    ax.set_xscale("log")
    ax.set_ylim(-4, 104)
    ax.set_xlabel("True odds ratio simulated")
    ax.set_ylabel("Probability of a significant result (%)")
    ax.set_title("B  The CDI test cannot reach significance", loc="left",
                 color=INK)
    mp = stats["cdi_minimum_attainable_p"]["min_two_sided_fisher_p"]
    ax.annotate(f"smallest attainable p = {mp:.3f}\n"
                f"Bonferroni threshold = {0.05 / 136:.1e}",
                xy=(0.97, 0.36), xycoords="axes fraction", fontsize=7.4,
                color=INK2, ha="right")
    ax.legend(loc="upper right", fontsize=7, bbox_to_anchor=(1.0, 0.86))
    tidy(ax)

    # ---- C: the CDI question has no single prevalence ----------------
    ax = axes[2]
    levels = [
        ("CdiA toxin, named", "CdiA_toxin_named"),
        ("CDI effector candidates", "CDI_effector"),
        ("CDI immunity proteins", "CDI_immunity"),
        ("any CDI annotation", "CDI_system_any"),
    ]
    yy = np.arange(len(levels))[::-1]
    for y_, (label, key) in zip(yy, levels):
        if key not in prev.index:
            continue
        r = prev.loc[key]
        lo = float(r.get("Dpure_pct", np.nan))
        hi = float(r.get("D_pct", np.nan))
        if not np.isfinite(lo) or not np.isfinite(hi):
            continue
        lo, hi = min(lo, hi), max(lo, hi)
        wide = (hi - lo) > 1.0
        col = CAT[1] if wide else CAT[2]
        if wide:
            ax.plot([lo, hi], [y_, y_], color=col, lw=7,
                    solid_capstyle="butt", alpha=0.85, zorder=3)
            ax.text(hi + 2.0, y_, f"{lo:.1f}-{hi:.1f}%", va="center",
                    fontsize=7.2, color=INK)
        else:
            ax.plot([hi], [y_], marker="o", ms=6, color=col, zorder=3)
            ax.text(hi + 2.0, y_, f"{hi:.2f}%", va="center",
                    fontsize=7.2, color=INK)
    pub = float(prev.loc["CDI_Toxin", "A_pct"]) \
        if "CDI_Toxin" in prev.index else np.nan
    if np.isfinite(pub):
        ax.axvline(pub, color=AXIS, ls=":", lw=0.9, zorder=1)
        ax.text(pub + 1.5, yy[0] + 0.55,
                f"single-cluster call: {pub:.2f}%", fontsize=6.8,
                color=MUTED, va="center")
    ax.set_yticks(yy)
    ax.set_yticklabels([lab for lab, _ in levels], fontsize=7.2,
                       color=INK)
    ax.set_xlim(-2, 118)
    ax.set_ylim(yy.min() - 0.7, yy.max() + 1.0)
    ax.set_xlabel("Genomes called positive (%)")
    ax.set_title("C  No single number is a CDI prevalence", loc="left",
                 color=INK)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)

    fig.tight_layout()
    save(fig, "cdi_locus_characterisation",
         ("Reassessment of the contact-dependent inhibition signal. (A) Length "
          "range of the member proteins of each CDI- or hemagglutinin-related "
          "gene family, coloured by whether a two-partner secretion domain "
          "was detected; the vertical mark is the median. Families annotated "
          "as CDI immunity proteins are small and carry no TPS domain, while "
          "the one family annotated as a CdiA toxin and the ambiguous family "
          "with mixed CDI and haemagglutinin annotation are large TPS proteins. (B) "
          "Simulation-based sensitivity analysis for the CDI-hemagglutinin "
          "test with four CDI-positive genomes: no true effect size reaches "
          "Bonferroni-corrected significance, and the smallest two-sided "
          "Fisher p attainable with the observed margins is 0.021. "
          "(C) Prevalence of each distinct CDI-related quantity under "
          "function-level family closure. Bars span the restricted "
          "closure, in which at least half of a family's members carry "
          "the annotation, and the permissive closure, which counts the "
          "whole of an ambiguous family and is therefore an upper bound. "
          "A named CdiA toxin is present in one genome; CDI immunity "
          "proteins are common; CDI effector candidates span almost the "
          "whole range and are not usefully estimable. None of these is "
          "the prevalence of a functional CDI system, for which no "
          "transporter domain was detectable."),
         "CDI_family_validation.csv; S11_cdi_sensitivity_simulation.csv; "
         "S5_prevalence_by_calling_scheme.csv; statistics.json")


# =========================================================================
def fig8_panel_flow() -> None:
    """How the 17-target panel maps onto pan-genome gene families."""
    acc = pd.read_csv(table("marker_panel_composition.csv"))
    broad = acc[acc.panel_disposition.str.contains("broad domain",
                                                       na=False)]
    scan = acc[acc.origin.str.startswith("post-hoc")]
    keyword_kept = acc[(~acc.origin.str.startswith("post-hoc"))
                       & (~acc.panel_disposition.str.contains(
                           "broad domain", na=False))]

    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.axis("off")

    def box(x, y, w, h, text, fc, tc, fs=8.2, weight="normal"):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                                    boxstyle="round,pad=0.012,rounding_size=0.02",
                                    linewidth=0, facecolor=fc, zorder=2))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, color=tc, zorder=3, linespacing=1.35,
                fontweight=weight)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>", color=AXIS, lw=1.1,
                                    shrinkA=2, shrinkB=2), zorder=1)

    box(0.20, 0.84, 0.60, 0.12,
        "16 keyword definitions screened against the pan-genome",
        CAT[0], "white", 8.6, "bold")
    arrow(0.50, 0.84, 0.50, 0.745)

    box(0.06, 0.615, 0.88, 0.13,
        "Each definition mapped to gene families\n"
        "(helix-turn-helix 581 \u00b7 tyrosine recombinase 157 \u00b7 "
        "AraC 43 \u00b7 TonB receptor 28 \u00b7 others 1\u20139)",
        "#cde2fb", INK, 8.0)
    arrow(0.30, 0.615, 0.24, 0.535)
    arrow(0.68, 0.615, 0.72, 0.535)

    box(0.01, 0.40, 0.46, 0.13,
        f"{len(broad)} excluded as broad domain categories\n"
        "(>10 non-orthologous families each);\n"
        "1 further definition excluded (8 families)",
        "#f0efec", INK, 7.9)
    box(0.51, 0.40, 0.47, 0.13,
        "11 definitions resolved to a\ntractable family set and retained",
        "#f0efec", INK, 7.9)
    arrow(0.745, 0.40, 0.745, 0.315)

    box(0.30, 0.19, 0.66, 0.12,
        "Families matching more than one definition\n"
        "removed from every definition involved (14 families)",
        "#86b6ef", INK, 8.0)
    box(0.02, 0.19, 0.24, 0.12,
        f"{len(scan)} further targets added\nfrom an annotation scan\n"
        "of the pan-genome",
        "#f0efec", INK, 7.9)
    arrow(0.63, 0.19, 0.55, 0.115)
    arrow(0.14, 0.19, 0.42, 0.115)

    box(0.22, 0.00, 0.56, 0.105,
        "Panel: 17 targets, 136 unordered pairs",
        CAT[0], "white", 8.6, "bold")

    ax.set_xlim(0, 1)
    ax.set_ylim(-0.03, 1.0)
    ax.set_title("Construction of the 17-target panel", loc="left", color=INK,
                 fontsize=10.5)
    fig.tight_layout()
    save(fig, "marker_panel_construction",
         ("Construction of the targeted panel and its mapping onto "
          "pan-genome gene families. Sixteen keyword definitions were "
          "screened against the product annotations of all 692,602 coding "
          "sequences. Four matched more than ten non-orthologous gene "
          "families each and were treated as broad domain categories rather "
          "than specific determinants, and one further definition was "
          "excluded, leaving eleven; the number of families matched by the "
          "largest categories is given. Fourteen families satisfied more "
          "than one "
          "definition and were removed from every definition involved, which "
          "is why the SrfB definition retains no families under the "
          "single-cluster call. Six further targets were added from a "
          "systematic annotation scan of the pan-genome, giving a final "
          "panel of 17 targets and 136 unordered pairs."),
         "marker_panel_composition.csv")


def fig9_phylo_heatmap() -> None:
    tree_path = result("core_tree.nwk")
    if not tree_path.exists() or tree_path.stat().st_size < 50:
        print("[16] Fig9 skipped: core tree not available")
        return
    import dendropy
    t = dendropy.Tree.get(path=str(tree_path), schema="newick",
                          preserve_underscores=True)
    t.reroot_at_midpoint(update_bipartitions=False)
    order = [n.taxon.label for n in t.leaf_node_iter()]

    A = pd.read_csv(PROC / "presence_matrix_scheme_A.csv", index_col=0)
    D = pd.read_csv(PROC / "presence_matrix_scheme_D.csv", index_col=0)
    cols_a = ["Hemagglutinin", "Flagellin_structural", "T6SS_TssG",
              "CDI_Toxin", "SrfB_Virulence", "AmpC_acquired_ESBL"]
    cols_d = ["Hemagglutinin_TPS", "Flagellin_structural", "T6SS_TssG",
              "CDI_system_any", "SrfB_Virulence", "AmpC_acquired"]
    labels = ["Hemagglutinin /\nTPS", "Flagellin", "T6SS TssG", "CDI",
              "SrfB", "AmpC, acquired"]
    M = pd.concat([A.reindex(order)[cols_a].rename(
        columns=dict(zip(cols_a, [f"A: {l}" for l in labels]))),
        D.reindex(order)[cols_d].rename(
            columns=dict(zip(cols_d, [f"D: {l}" for l in labels])))], axis=1)

    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.55], wspace=0.02)
    axt = fig.add_subplot(gs[0, 0])
    axh = fig.add_subplot(gs[0, 1])

    # draw the tree
    ypos = {lab: i for i, lab in enumerate(order)}
    xcoord: dict[int, float] = {}
    for nd in t.preorder_node_iter():
        p = nd.parent_node
        xcoord[id(nd)] = (0.0 if p is None else
                          xcoord[id(p)] + (nd.edge.length or 0.0))
    ycoord: dict[int, float] = {}
    for nd in t.postorder_node_iter():
        if nd.is_leaf():
            ycoord[id(nd)] = ypos[nd.taxon.label]
        else:
            ys = [ycoord[id(c)] for c in nd.child_nodes()]
            ycoord[id(nd)] = float(np.mean(ys))
    for nd in t.preorder_node_iter():
        p = nd.parent_node
        if p is None:
            continue
        axt.plot([xcoord[id(p)], xcoord[id(nd)]],
                 [ycoord[id(nd)], ycoord[id(nd)]], color=INK2, lw=0.45,
                 solid_capstyle="butt")
        axt.plot([xcoord[id(p)], xcoord[id(p)]],
                 [ycoord[id(p)], ycoord[id(nd)]], color=INK2, lw=0.45)
    axt.set_ylim(len(order) - 0.5, -0.5)
    axt.invert_xaxis()
    axt.axis("off")
    pb = json.loads((result("phylogeny_build.json")).read_text())
    axt.set_title(
        f"Core-gene ML phylogeny\n({pb['locus_selection']['n_loci_kept']:,} "
        f"single-copy loci, "
        f"{pb['alignment']['tree_alignment_length_aa']:,} variable sites)",
        loc="left", fontsize=8, color=INK)

    axh.imshow(M.to_numpy(), aspect="auto", cmap="Blues", vmin=0, vmax=1.35,
               interpolation="nearest")
    axh.set_yticks([])
    axh.set_xticks(range(M.shape[1]))
    axh.set_xticklabels([f"{c}  ({int(M[c].sum())})" for c in M.columns],
                        rotation=90, fontsize=6.6, color=INK)
    axh.axvline(len(labels) - 0.5, color=SURFACE, lw=3.0)
    axh.set_ylim(len(order) - 0.5, -0.5)
    axh.set_title("Presence (filled) / absence (empty); the number of "
                  "positive genomes\nis given after each label. Left block: "
                  "single-cluster call (A). Right: function level (D).",
                  loc="left", fontsize=8, color=INK)
    axh.legend(handles=[Patch(facecolor=BLUE[450], label="present"),
                        Patch(facecolor="#f3f6fd", edgecolor=AXIS,
                              label="absent")],
               loc="upper left", bbox_to_anchor=(0.0, -0.30), ncol=2,
               fontsize=7.4)
    fig.tight_layout()
    save(fig, "core_genome_phylogeny",
         ("Maximum-likelihood core-gene phylogeny of the 148 genomes beside "
          f"the presence and absence of six variable targets. The tree uses "
          f"{pb['locus_selection']['n_loci_kept']:,} single-copy core loci "
          f"({pb['alignment']['tree_alignment_length_aa']:,} variable "
          "amino-acid positions from a "
          f"{pb['alignment']['supermatrix_length_aa']:,}-position "
          "supermatrix), LG+CAT, SH-like local support, midpoint-rooted; "
          "branch lengths are substitutions per variable site. The left "
          "block uses the single-cluster presence calls and the right block the "
          "function-level calls. Flagellin, CDI and SrfB are patchy or "
          "wholly absent on the left and near-universal on the right; the "
          "left-hand pattern tracks lineage, which is why "
          "co-occurrence tests on single-cluster calls require "
          "phylogenetic correction."),
         "core_tree.nwk; phylogeny_build.json; "
         "presence_matrix_scheme_A.csv; presence_matrix_scheme_D.csv")


# =========================================================================
def fig10_threshold_sweep() -> None:
    """Clustering-threshold sensitivity."""
    pg = pd.read_csv(table("S29_threshold_sweep_pangenome.csv"))
    tg = pd.read_csv(table("S30_threshold_sweep_targets.csv"))
    sw = json.loads((result("threshold_sweep.json")).read_text())
    pg = pg[pg.status == "ok"]
    ident = pg[pg.coverage == 0.80].sort_values("identity")
    cover = pg[pg.identity == 0.80].sort_values("coverage")

    fig, axes = plt.subplots(1, 3, figsize=(7.4, 3.0),
                             gridspec_kw={"width_ratios": [1.0, 1.0, 1.35]})

    ax = axes[0]
    ax.plot(ident.identity, ident.n_gene_families, marker="o", ms=4.5,
            color=BLUE[450], zorder=3, label="varying identity\n(coverage 0.80)")
    ax.plot(cover.coverage, cover.n_gene_families, marker="s", ms=4.5,
            color=CAT[1], zorder=3, label="varying coverage\n(identity 0.80)")
    ax.axhline(sw["recorded_build_rerun_vs_primary_run"]["primary_run"]
                 ["families"],
               color=AXIS, ls=":", lw=0.9, zorder=1)
    ax.annotate("baseline\n23,657", xy=(0.52, 23657), fontsize=7,
                color=MUTED, va="bottom")
    ax.set_xlabel("MMseqs2 threshold")
    ax.set_ylabel("Gene families")
    ax.set_title("A  Family count", loc="left", color=INK)
    ax.legend(loc="upper left", fontsize=6.8)
    tidy(ax)

    ax = axes[1]
    for df, mk, lab, col in ((ident, "o", "identity", BLUE[450]),
                             (cover, "s", "coverage", CAT[1])):
        xx = df.identity if lab == "identity" else df.coverage
        ax.plot(xx, df.persistent_pct, marker=mk, ms=4.5, color=col, zorder=3)
        ax.plot(xx, df.cloud_pct, marker=mk, ms=4.5, color=col, ls="--",
                zorder=3)
    ax.set_xlabel("MMseqs2 threshold")
    ax.set_ylabel("Share of gene families (%)")
    ax.set_title("B  Partition shares", loc="left", color=INK)
    ax.annotate("cloud", xy=(0.52, 80), fontsize=7.5, color=INK2)
    ax.annotate("persistent", xy=(0.52, 16), fontsize=7.5, color=INK2)
    ax.legend(handles=[
        Line2D([], [], color=BLUE[450], marker="o", ms=4, label="identity"),
        Line2D([], [], color=CAT[1], marker="s", ms=4, label="coverage")],
        loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2, fontsize=6.8)
    tidy(ax)

    ax = axes[2]
    show = ["Flagellin_structural", "Hemagglutinin_TPS", "CDI_system_any",
            "T6SS_TssG", "SrfB_Virulence", "AmpC_acquired"]
    pretty = {"Flagellin_structural": "Flagellin",
              "Hemagglutinin_TPS": "Hemagglutinin / TPS",
              "CDI_system_any": "CDI (any annotation)", "T6SS_TssG": "T6SS TssG",
              "SrfB_Virulence": "SrfB", "AmpC_acquired": "AmpC, acquired"}
    yy = np.arange(len(show))[::-1]
    for y_, t in zip(yy, show):
        g = tg[tg.target == t]
        if g.empty:
            continue
        for col, off, c, lab in ((("function_level_pct"), 0.17, BLUE[450],
                                  "function level"),
                                 (("single_family_pct"), -0.17, CAT[1],
                                  "single family")):
            lo, hi = g[col].min(), g[col].max()
            base = g.loc[g.run == "id0.80_cov0.80", col].iloc[0]
            if hi - lo < 1.0:                   # invariant across settings
                ax.plot([base], [y_ + off], marker="o", ms=5.5, color=c,
                        alpha=0.9, zorder=3)
                ax.text(hi + 2.0, y_ + off, f"{lo:.0f}% (invariant)",
                        va="center", fontsize=6.6, color=INK)
            else:
                ax.plot([lo, hi], [y_ + off, y_ + off], color=c, lw=4,
                        solid_capstyle="butt", alpha=0.85, zorder=3)
                ax.plot([base], [y_ + off], marker="|", ms=10, color="white",
                        mew=1.5, zorder=4)
                ax.text(hi + 2.0, y_ + off, f"{lo:.0f}–{hi:.0f}%",
                        va="center", fontsize=6.6, color=INK)
    ax.set_yticks(yy)
    ax.set_yticklabels([pretty[t] for t in show], fontsize=7.4, color=INK)
    ax.set_xlim(0, 150)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Prevalence across ten threshold settings (%)")
    ax.set_title("C  Target prevalence", loc="left", color=INK)
    ax.legend(handles=[Patch(facecolor=BLUE[450], label="function level"),
                       Patch(facecolor=CAT[1], label="single family")],
              loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2,
              fontsize=7)
    ax.grid(axis="x", zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save(fig, "clustering_threshold_sensitivity",
         ("Sensitivity of the pan-genome and of the targeted panel to the "
          "MMseqs2 clustering thresholds. Ten pan-genomes were rebuilt from "
          "the same annotation inputs with one recorded MMseqs2 build, "
          "varying identity and coverage one at a time about the 80%/80% "
          "baseline and holding every other parameter constant. (A) Gene-"
          "family count at each setting. (B) Persistent (solid) and "
          "cloud (dashed) shares; the pan-genome is cloud-dominated at every "
          "setting. (C) Prevalence of six targets, as the range across all "
          "ten settings, under the function-level call and under a "
          "single-most-prevalent-family call; "
          "the white mark is the baseline value. "
          "Function-level calls are near-invariant; single-family calls are "
          "not, and flagellin in particular rises from 67% to 100% as the "
          "identity threshold is relaxed."),
         "S29_threshold_sweep_pangenome.csv; S30_threshold_sweep_targets.csv; "
         "threshold_sweep.json")


def main() -> None:
    # emitted in the order they are first cited in the Results
    fig2_composition()            # Figure 1
    fig1_rarefaction()            # Figure 2
    fig10_threshold_sweep()       # Figure 3
    fig8_panel_flow()             # Figure 4
    fig3_prevalence_by_scheme()   # Figure 5
    fig7_cdi_validation()         # Figure 6
    fig4_forest()                 # Figure 7
    fig9_phylo_heatmap()          # Figure 8
    fig5_neighbourhoods()         # Figure 9
    fig6_clustering_jaccard()     # Figure 10
    pd.DataFrame(MANIFEST).to_csv(FIGURES / "figure_manifest.csv",
                                  index=False)
    print(f"[16] wrote {FIGURES / 'figure_manifest.csv'} "
          f"({len(MANIFEST)} figures)")


if __name__ == "__main__":
    main()
