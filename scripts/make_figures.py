#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Regenerate Figures 1–3 for the ERO1A–TXNDC16 6-BT fine-mapping preprint.

Requires numpy + matplotlib.  Reads results/verified_numbers.json and compact extracts in data/extracts/.
Run:  python3 scripts/make_figures.py
"""
from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "extracts"
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

NAVY = "#1B2A41"
NAVY2 = "#2C4360"
TERRA = "#B05A3C"
GOLD = "#B08A3C"
GREEN = "#2B6654"
SLATE = "#54657A"
MUTED = "#7F8C9A"
LIGHT = "#C7D0DA"
BG = "#FBFAF7"
GRID = "#E4E9EF"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7.2,
    "axes.titlesize": 8.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.4,
    "axes.edgecolor": "#6D7A89",
    "axes.linewidth": 0.8,
    "xtick.color": "#435161",
    "ytick.color": "#435161",
    "text.color": "#1F2937",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
})

V = json.load(open(RES / "verified_numbers.json"))

# Genomic annotation (GRCh38)
GENES = [
    ("TXNDC16", 52_429_472, 52_553_563, "-", NAVY),
    ("GPR137C", 52_552_823, 52_637_713, "+", GOLD),
    ("ERO1A", 52_639_915, 52_696_025, "-", TERRA),
    ("PSMC6", 52_707_156, 52_728_605, "+", SLATE),
]
VARIANTS = {
    "rs61744423": (52_457_102, "D564G", "TXNDC16"),
    "rs117463339": (52_514_946, "A180G", "TXNDC16"),
    "rs141268117": (52_514_929, "T186P", "TXNDC16"),
    "rs7155490": (52_470_537, "E486K", "TXNDC16"),
    "rs113569986": (52_595_817, "rs113569986", "eQTL"),
    "rs74520652": (52_634_212, "rs74520652", "proxy"),
    "rs145600547": (52_648_632, "rs145600547", "ERO1A"),
    "rs1570255": (52_684_427, "rs1570255", "ERO1A"),
    "rs4901294": (52_697_146, "rs4901294", "eQTL lead"),
}


def load_clsa():
    xs, ys, ps = [], [], []
    with gzip.open(DATA / "loc_GCST90200201.tsv.gz", "rt") as fh:
        for line in fh:
            r = line.rstrip("\n").split("\t")
            try:
                pos = int(r[1]) / 1e6
                p = float(r[7])
            except (ValueError, IndexError):
                continue
            if 52.38 <= pos <= 52.72 and p > 0:
                xs.append(pos); ys.append(-np.log10(p)); ps.append(p)
    return np.array(xs), np.array(ys), np.array(ps)


def gene_at(pos_mb: float):
    bp = pos_mb * 1e6
    for g, s, e, strand, col in GENES:
        if s <= bp <= e:
            return g, col
    return "intergenic", "#AAB4BF"


# ============================================================================ Fig 1
def fig1():
    x, y, p = load_clsa()
    metsim = json.load(open(DATA / "metsim_manhattan_C100020414.json"))["unbinned_variants"]
    mx, my, ml = [], [], []
    for rec in metsim:
        if rec.get("chrom") != "14":
            continue
        pos = rec["pos"] / 1e6
        if 52.38 <= pos <= 52.72:
            mx.append(pos); my.append(-np.log10(rec["pval"]))
            ml.append(rec)
    mx, my = np.array(mx), np.array(my)

    fig = plt.figure(figsize=(7.6, 7.85), dpi=300)
    gs = fig.add_gridspec(3, 1, height_ratios=[3.15, 2.25, 1.45], hspace=0.14)
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1], sharex=ax1)
    ax3 = fig.add_subplot(gs[2], sharex=ax1)

    def scatter_regional(ax, xv, yv, s=13, base_alpha=0.55):
        for g, s0, e0, strand, col in GENES:
            mask = (xv >= s0 / 1e6) & (xv <= e0 / 1e6)
            if mask.any():
                ax.scatter(xv[mask], yv[mask], s=s, color=col, alpha=base_alpha, lw=0, zorder=3)
        known = (xv >= 52.38) & (xv <= 52.72)
        # light points outside genes
        covered = np.zeros_like(xv, dtype=bool)
        for g, s0, e0, strand, col in GENES:
            covered |= (xv >= s0 / 1e6) & (xv <= e0 / 1e6)
        other = known & ~covered
        ax.scatter(xv[other], yv[other], s=s * 0.8, color="#B7C0CB", alpha=0.45, lw=0, zorder=2)

    # panel A
    scatter_regional(ax1, x, y)
    ax1.axhline(-np.log10(5e-8), color="#9AA6B3", lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax1.text(52.393, 8.3, "genome-wide 5×10⁻⁸", color=MUTED, fontsize=6.1, ha="left", zorder=9,
             bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.82))
    ax1.set_ylim(0, 108)
    ax1.set_ylabel("CLSA 6-BT  −log₁₀(P)")
    ax1.set_title("A   Regional signal, CLSA (N = 8,214; European ancestry)", loc="left", pad=6)

    # Select CLSA values for annotations
    def y_at(pos_mb):
        j = int(np.argmin(abs(x - pos_mb)))
        return y[j]

    ann1 = [
        (52.514946, "rs117463339\nAla180Gly", (-92, 14), NAVY),
        (52.458102, "rs61744423\nAsp564Gly", (-12, 28), NAVY),
        (52.595817, "rs113569986\nTXNDC16 eQTL", (-20, 36), NAVY2),
        (52.634212, "rs74520652", (-66, 20), TERRA),
        (52.648632, "rs145600547\nERO1A indel", (24, -20), TERRA),
        (52.684427, "rs1570255", (8, 28), TERRA),
    ]
    for pos, lab, off, col in ann1:
        yy = y_at(pos)
        ax1.annotate(lab, xy=(pos, yy), xytext=off, textcoords="offset points",
                     fontsize=5.9, color=col, ha="left" if off[0] >= 0 else "right",
                     va="bottom" if off[1] >= 0 else "top",
                     arrowprops=dict(arrowstyle="-", color=col, alpha=0.55, lw=0.7),
                     bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.78), zorder=8)

    # panel B
    scatter_regional(ax2, mx, my, s=19, base_alpha=0.78)
    ax2.axhline(-np.log10(5e-8), color="#9AA6B3", lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax2.set_ylim(0, 108)
    ax2.set_ylabel("METSIM 6-BT  −log₁₀(P)")
    ax2.set_title("B   Regional signal, METSIM PheWeb (n ≈ 6,135; Finnish)", loc="left", pad=6)

    # Use record rsids to annotate METSIM
    def rec_at(rs):
        for rec in ml:
            if rec.get("rsids") == rs:
                return rec
        return None
    ann2 = [
        ("rs117463339", "rs117463339\n−log₁₀P = 100", (-10, -8), NAVY, "right", "top"),
        ("rs145600547", "rs145600547\nERO1A indel", (18, -28), TERRA, "left", "top"),
        ("rs74520652", "rs74520652", (-42, 2), TERRA, "right", "bottom"),
        ("rs113569986", None, (0, 0), NAVY2, "left", "bottom"),
    ]
    for rs, lab, off, col, ha, va in ann2:
        rec = rec_at(rs)
        if rec is None:
            continue
        xx, yy = rec["pos"] / 1e6, -np.log10(rec["pval"])
        if lab is not None:
            ax2.annotate(lab, xy=(xx, yy), xytext=off, textcoords="offset points", fontsize=5.9,
                         color=col, ha=ha, va=va,
                         arrowprops=dict(arrowstyle="-", color=col, alpha=0.55, lw=0.7),
                         bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.78), zorder=8)
    ax2.text(0.995, 0.04, "224 variants with P < 5×10⁻⁸ (52.3–52.9 Mb)",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=5.8, color=SLATE)


    # panel C gene track
    ax3.set_xlim(52.38, 52.735)
    ax3.set_ylim(-0.58, 3.1)
    ax3.axhline(0, color="#C9D1DA", lw=0.5)
    for i, (g, s0, e0, strand, col) in enumerate(GENES):
        y0 = 2.65 - i * 0.72
        start, end = s0 / 1e6, e0 / 1e6
        ax3.add_patch(Rectangle((start, y0 - 0.13), end - start, 0.26,
                                facecolor=col, edgecolor=col, alpha=0.88, lw=0.6, zorder=3))
        # direction arrow: draw a small marker at the 5' end
        if strand == "+":
            ax3.annotate("", xy=(end, y0), xytext=(end - 0.010, y0),
                         arrowprops=dict(arrowstyle="->", color=col, lw=1.2))
        else:
            ax3.annotate("", xy=(start, y0), xytext=(start + 0.010, y0),
                         arrowprops=dict(arrowstyle="->", color=col, lw=1.2))
        ax3.text((start + end) / 2, y0 + 0.22, f"{g} ({strand})", ha="center", va="bottom",
                 fontsize=6.2, color=col, fontweight="bold")
    # variant ticks along bottom (tiered labels keep the 15-kb-span pair readable)
    shown = [
        ("rs61744423", 52.457102, "D564G", -0.16, 0.0, "center", NAVY),
        ("rs117463339/rs141268117", 52.514939, "A180G / T186P", -0.16, 0.0, "center", NAVY),
        ("rs113569986", 52.595817, "eQTL", -0.16, 0.0, "center", NAVY2),
        ("rs74520652", 52.634212, "proxy", -0.37, -0.004, "right", TERRA),
        ("rs145600547", 52.648632, "ERO1A", -0.16, 0.004, "left", TERRA),
        ("rs1570255", 52.684427, "", -0.16, 0.0, "center", TERRA),
    ]
    for rs, pos, tag, ty, dx, ha, col in shown:
        ax3.plot([pos, pos], [-0.06, 0.22], color=col, lw=1.3)
        ax3.plot(pos, 0.23, marker="v", ms=4.5, color=col)
        txt = f"{tag}\n{rs}" if tag else rs
        ax3.text(pos + dx, ty, txt, ha=ha, va="top", fontsize=4.7, color=col, linespacing=1.02)
    ax3.set_yticks([])
    ax3.set_xlabel("chr14 position (Mb, GRCh38) — 600 kb window")
    ax3.set_xticks(np.arange(52.40, 52.701, 0.05))
    ax3.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
    for ax in (ax1, ax2):
        ax.set_xlim(52.38, 52.72)
        ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(labelbottom=False)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    ax3.spines["left"].set_visible(False)

    # shared legend
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=NAVY, markersize=5.5, label="TXNDC16"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=GOLD, markersize=5.5, label="GPR137C"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=TERRA, markersize=5.5, label="ERO1A"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=SLATE, markersize=5.5, label="PSMC6"),
    ]
    ax1.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 0.99), ncol=4,
               frameon=False, fontsize=5.9, handletextpad=0.22, columnspacing=0.8)
    fig.subplots_adjust(left=0.095, right=0.985, top=0.965, bottom=0.095)
    fig.savefig(FIG / "fig1_locus_comparison.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ============================================================================ Fig 2
def fig2():
    rows = []
    with open(RES / "conditional_results.csv") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    clsa = [r for r in rows if r["study"] == "GCST90200201" and r["direction"] == "forward"]
    clsa_cond = {r["variant"]: r for r in clsa}
    rev = next(r for r in rows if r["study"] == "GCST90200201" and r["direction"] == "reverse")
    order = ["rs145600547", "rs74520652", "rs1570255", "rs7155490",
             "rs61744423", "rs113569986", "rs141268117"]
    pretty = {
        "rs145600547": "rs145600547 · ERO1A indel",
        "rs74520652": "rs74520652 · GPR137C proxy",
        "rs1570255": "rs1570255 · ERO1A intron",
        "rs7155490": "rs7155490 · TXNDC16 E486K",
        "rs61744423": "rs61744423 · TXNDC16 D564G",
        "rs113569986": "rs113569986 · TXNDC16 eQTL",
        "rs141268117": "rs141268117 · TXNDC16 T186P",
    }
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.6, 4.25), dpi=300,
                                   gridspec_kw={"width_ratios": [1.48, 1.0], "wspace": 0.38})

    # Panel A dumbbells
    yy = np.arange(len(order))[::-1]
    for idx, rs in enumerate(order):
        r = clsa_cond[rs]
        y0 = yy[idx]
        zu, zc = float(r["z_uncond"]), float(r["z_cond"])
        col = TERRA if ("ERO1A" in pretty[rs] or "proxy" in pretty[rs]) else NAVY
        axA.plot([zu, zc], [y0, y0], color=col, lw=1.4, alpha=0.65, zorder=2)
        axA.scatter([zu], [y0], s=40, facecolor="white", edgecolor="#8D99A8", lw=1.0, zorder=3)
        axA.scatter([zc], [y0], s=54, color=col, edgecolor="white", lw=0.7, zorder=4)
        axA.text(zu - 0.35, y0, f"{zu:+.2f}", ha="right", va="center", fontsize=6.2, color="#667585")
        off = 0.45 if zc >= zu else -0.45
        axA.text(zc + off, y0, f"{zc:+.2f}", ha="left" if off > 0 else "right", va="center",
                 fontsize=6.2, color=col, fontweight="bold")
    # reverse conditional row
    yr = yy[-1] - 1.05
    zu, zc = float(rev["z_uncond"]), float(rev["z_cond"])
    axA.plot([zu, zc], [yr, yr], color=GREEN, lw=1.8, alpha=0.85, zorder=2)
    axA.scatter([zu], [yr], s=40, facecolor="white", edgecolor="#8D99A8", lw=1.0, zorder=3)
    axA.scatter([zc], [yr], s=62, color=GREEN, edgecolor="white", lw=0.7, zorder=4)
    axA.text(zu + 0.25, yr + 0.18, f"{zu:+.2f}", ha="left", va="bottom", fontsize=6.2, color="#667585")
    axA.text(zc - 0.5, yr, f"{zc:+.2f}\nP=5.2×10⁻³³", ha="right", va="center", fontsize=5.9,
             color=GREEN, fontweight="bold", linespacing=1.12)
    axA.axvline(0, color="#8C99A8", lw=0.8)
    axA.axvline(5.45, color="#C5CED8", lw=0.8, ls=(0, (3, 3)))
    axA.axvline(-5.45, color="#C5CED8", lw=0.8, ls=(0, (3, 3)))
    axA.text(5.45, len(order) + 0.1, "|z|=5.45", fontsize=5.7, color=MUTED, ha="center")
    axA.set_yticks(list(yy) + [yr])
    axA.set_yticklabels([pretty[r] for r in order] + ["rs117463339 | rs145600547\n(reverse conditioning)"],
                        fontsize=6.1)
    for tick, rs in zip(axA.get_yticklabels(), order + ["rev"]):
        tick.set_color(TERRA if ("ERO1A" in tick.get_text() or "proxy" in tick.get_text()) else
                       (GREEN if rs == "rev" else NAVY))
    axA.set_xlim(-24.0, 10.5)
    axA.set_ylim(-1.75, len(order) + 0.35)
    axA.set_xlabel("Z-score (CLSA 6-BT; unadjusted → conditioned on rs117463339)", fontsize=6.8)
    axA.set_title("A   Conditional collapse of ERO1A signal", loc="left", pad=7, fontsize=7.9)
    axA.grid(axis="x", color=GRID, lw=0.55, zorder=0)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.text(0.985, 0.04, "open: unadjusted   ● filled: conditioned\nLD reference: 1000G 30× EUR",
             transform=axA.transAxes, ha="right", va="bottom", fontsize=5.7, color=SLATE,
             bbox=dict(boxstyle="round,pad=0.35", fc="#F6F8FB", ec="#D9E0E8", lw=0.6))

    # Panel B stepwise
    datasets = [
        ("CLSA\nN=8,214", V["stepwise"]["CLSA"]["signals"], NAVY),
        ("GCKD plasma\nN=4,956", V["stepwise"]["GCKD_plasma"]["signals"], TERRA),
        ("Yang EUR\nN=2,392", V["stepwise"]["Yang_EUR"]["signals"], GREEN),
    ]
    x0 = np.arange(len(datasets))
    for i, (lab, sigs, col) in enumerate(datasets):
        for s in sigs:
            xoff = (s["step"] - 2.5) * 0.20
            z = abs(s["z"])
            axB.plot([i + xoff, i + xoff], [0, z], color=col, lw=1.3, alpha=0.55, zorder=2)
            axB.scatter([i + xoff], [z], s=48, color=col, edgecolor="white", lw=0.7, zorder=4)
            name = {
                "rs117463339": "A180G", "rs61744423": "D564G", "rs113569986": "eQTL",
                "rs141268117": "T186P", "chr14:52,431,949": "3′UTR", "NA": "—",
            }.get(s.get("variant_label", s["rsid"]), s.get("variant_label", s["rsid"]))
            # stagger dense middle-step labels so text does not touch
            dy = {1: 0.5, 2: 0.5, 3: 2.1, 4: 0.5}.get(s["step"], 0.5)
            axB.text(i + xoff, z + dy, f"{name}\n|{s['z']:.1f}|", ha="center", va="bottom",
                     fontsize=5.5, color=col, linespacing=1.04)
    axB.axhline(5.45, color="#9AA6B3", lw=0.8, ls=(0, (4, 3)), zorder=1)
    axB.text(2.44, 5.68, "5×10⁻⁸", fontsize=5.5, color=MUTED, ha="right")
    axB.set_xticks(x0)
    axB.set_xticklabels([d[0] for d in datasets], fontsize=6.1)
    axB.set_ylim(0, 23.5)
    axB.set_ylabel("|Z| of independent signal", fontsize=7.0)
    axB.set_title("B   Stepwise: all TXNDC16-side", loc="left", pad=7, fontsize=7.9)
    axB.grid(axis="y", color=GRID, lw=0.55, zorder=0)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.text(0.985, 0.955, "No ERO1A variant remains\nat any step", transform=axB.transAxes,
             ha="right", va="top", fontsize=5.7, color=TERRA,
             bbox=dict(boxstyle="round,pad=0.32", fc="#FCF4EF", ec="#E8C7B6", lw=0.6))

    fig.subplots_adjust(left=0.255, right=0.985, top=0.89, bottom=0.17)
    fig.savefig(FIG / "fig2_conditional_collapse.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ============================================================================ Fig 3
def fig3():
    eq = V["eqtl_interval"]
    gnomad = list(csv.DictReader(open(RES / "gnomad_frequencies.csv")))
    ld = V["ld"]["rs117463339_rs145600547"]

    fig = plt.figure(figsize=(7.6, 6.45), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0], height_ratios=[1.1, 1.0],
                          hspace=0.42, wspace=0.34)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 0])
    axD = fig.add_subplot(gs[1, 1])

    # ---- Panel A: eQTL effect sizes (INTERVAL)
    vlist = ["rs117463339", "rs145600547", "rs74520652", "rs1570255",
             "rs113569986", "rs7155490", "rs4901294"]
    labels = ["rs117463339\nA180G", "rs145600547\nERO1A indel", "rs74520652\nproxy",
              "rs1570255\nERO1A intron", "rs113569986\nTXNDC16 eQTL", "rs7155490\nE486K",
              "rs4901294\nERO1A eQTL L1"]
    yv = np.arange(len(vlist))[::-1]
    for k, (rs, lab) in enumerate(zip(vlist, labels)):
        d = eq.get(rs, {})
        for gene, dx, col in [("ERO1A", -0.14, TERRA), ("TXNDC16", 0.14, NAVY)]:
            info = d.get(gene)
            if not info:
                continue
            b, se = info["beta"], None
            # use beta and derive SE from beta / z; z from p sign; easier read eqtl csv for SE
            se = SE_LOOKUP.get((rs, gene))
            if se is None:
                continue
            y0 = yv[k] + dx
            axA.errorbar(b, y0, xerr=1.96 * se, fmt="o", ms=4.6, color=col, ecolor=col,
                         elinewidth=1.0, capsize=2.0, alpha=0.95, zorder=4)
            # significance star
            pv = info["p"]
            star = "***" if pv < 1e-10 else ("**" if pv < 1e-5 else ("*" if pv < 1e-3 else ""))
            if star:
                axA.text(b + (0.075 if b >= 0 else -0.075), y0, star, fontsize=5.9, color=col,
                         ha="left" if b >= 0 else "right", va="center")
    axA.axvline(0, color="#8592A0", lw=0.8, ls=(0, (2, 2)))
    axA.set_yticks(yv)
    axA.set_yticklabels(labels, fontsize=5.9)
    axA.set_xlabel("eQTL effect on expression (β ± 95% CI, INTERVAL whole blood)", fontsize=6.6)
    axA.set_title("A   Blood eQTL: same variants, opposite gene attribution", loc="left", pad=7, fontsize=7.8)
    axA.set_xlim(-1.29, 0.56)
    axA.set_ylim(-0.58, 7.85)
    axA.grid(axis="x", color=GRID, lw=0.55, zorder=0)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    from matplotlib.lines import Line2D
    h = [Line2D([0], [0], marker="o", color="none", markerfacecolor=TERRA, ms=5, label="ERO1A (ENSG00000197930)"),
         Line2D([0], [0], marker="o", color="none", markerfacecolor=NAVY, ms=5, label="TXNDC16 (ENSG00000087301)")]
    axA.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, 0.995), ncol=2, fontsize=5.4,
               frameon=False, handletextpad=0.3, columnspacing=0.8)

    # ---- Panel B: coloc
    genes = ["ERO1A", "TXNDC16"]
    H3 = [V["coloc"][g]["H3"] for g in genes]
    H4 = [V["coloc"][g]["H4"] for g in genes]
    yb = np.arange(len(genes))[::-1]
    axB.barh(yb, [1.0, 1.0], height=0.36, color="#EDF1F6", edgecolor="#D8E0E8", lw=0.6, zorder=1)
    axB.barh(yb, H3, height=0.36, color=NAVY, zorder=2)
    for i, g in enumerate(genes):
        axB.text(0.015, yb[i], f"H3 = {H3[i]:.2f}", va="center", ha="left", fontsize=6.9,
                 color="white", fontweight="bold", zorder=5)
        axB.text(0.98, yb[i] - 0.30, f"H4 = {H4[i]:.1e} (≈0)", va="top", ha="right",
                 fontsize=5.8, color=TERRA if H4[i] < 1e-50 else SLATE)
    axB.set_yticks(yb)
    axB.set_yticklabels(genes, fontsize=7.0, fontweight="bold")
    axB.set_xlim(0, 1.08)
    axB.set_ylim(-0.55, 1.55)
    axB.set_xlabel("Posterior probability")
    axB.set_title("B   Colocalisation: distinct signals (H3 → 1)", loc="left", pad=7, fontsize=7.8)
    axB.grid(axis="x", color=GRID, lw=0.55, zorder=0)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.text(0.01, 0.98, "871 variants · CLSA 6-BT × INTERVAL whole-blood eQTL\ncoloc.abf (p1=p2=1×10⁻⁴)",
             transform=axB.transAxes, ha="left", va="top", fontsize=5.4, color=SLATE)

    # ---- Panel C: gnomADg frequencies
    gsel = ["rs117463339", "rs61744423", "rs141268117", "rs7155490", "rs113569986",
            "rs74520652", "rs145600547", "rs1570255"]
    glab = ["A180G", "D564G", "T186P", "E486K", "eQTL", "rs74520652", "ERO1A indel", "rs1570255"]
    gmap = {r["rsid"]: r for r in gnomad}
    xg = np.arange(len(gsel))
    w = 0.26
    popcols = [("gnomADg_NFE", "NFE", SLATE), ("gnomADg_EAS", "EAS", TERRA), ("gnomADg_AFR", "AFR", GREEN)]
    for j, (key, lab, col) in enumerate(popcols):
        vals = []
        for rs in gsel:
            v = gmap.get(rs, {}).get(key, "")
            vals.append(float(v) * 100 if v not in ("", None) else np.nan)
        axC.bar(xg + (j - 1) * w, vals, width=w, color=col, alpha=0.88, label=lab, zorder=3)
    # annotate EAS above the group's tallest bar (keeps labels off the bars)
    for i, rs in enumerate(gsel):
        v = gmap.get(rs, {}).get("gnomADg_EAS", "")
        if v in ("", None):
            continue
        val = float(v) * 100
        allvals = [float(gmap[rs][k]) * 100 for k, _, _ in popcols if gmap[rs].get(k)]
        ylab = max(allvals) + 0.75 if allvals else val + 0.75
        axC.text(i, ylab, f"EAS {val:.2f}%".rstrip("0%").rstrip(".") + "%" if val else "EAS 0%",
                 ha="center", va="bottom", fontsize=4.8, color=TERRA, fontweight="bold", zorder=8)
    axC.set_xticks(xg)
    axC.set_xticklabels(glab, rotation=32, ha="right", fontsize=5.8)
    axC.set_ylabel("gnomAD v4 allele frequency (%)", fontsize=6.6)
    axC.set_ylim(0, 38)
    axC.set_title("C   Population allele frequencies: EAS is informative for ERO1A", loc="left", pad=7, fontsize=7.7)
    axC.grid(axis="y", color=GRID, lw=0.55, zorder=0)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)
    axC.legend(loc="upper left", fontsize=5.7, frameon=False, ncol=3, handlelength=1.0, columnspacing=0.8)

    # ---- Panel D: LD bar chart
    categories = ["Ensembl\n1000G Phase 3", "1000G 30×\n(high-coverage)"]
    eur = [ld["phase3_EUR_r2"], ld["EUR_r2"]]
    eas = [ld["phase3_EAS_r2"], ld["EAS_r2"]]
    xd = np.arange(len(categories))
    wd = 0.30
    b1 = axD.bar(xd - wd / 2, eur, width=wd, color=NAVY, label="EUR", zorder=3)
    b2 = axD.bar(xd + wd / 2, eas, width=wd, color=TERRA, label="EAS", zorder=3)
    for bars in (b1, b2):
        for bar in bars:
            hh = bar.get_height()
            axD.text(bar.get_x() + bar.get_width() / 2, hh + 0.015, f"{hh:.3f}",
                     ha="center", va="bottom", fontsize=6.0)
    axD.set_xticks(xd)
    axD.set_xticklabels(categories, fontsize=6.2)
    axD.set_ylim(0, 0.98)
    axD.set_ylabel("LD r²  (rs117463339 – rs145600547)", fontsize=6.4)
    axD.set_title("D   1000G LD: strong in EUR, weak in EAS", loc="left", pad=7, fontsize=7.7)
    axD.grid(axis="y", color=GRID, lw=0.55, zorder=0)
    axD.spines["top"].set_visible(False)
    axD.spines["right"].set_visible(False)
    axD.legend(loc="upper right", fontsize=5.9, frameon=False)
    axD.text(0.015, 0.975, "EUR r 95% CI: 0.761–0.943 (bootstrap, n=525, 30×)\n"
                         "EAS r=0.400 (30×; n=512); EAS r²=0.098 in Phase 3",
             transform=axD.transAxes, ha="left", va="top", fontsize=5.2, color=SLATE,
             bbox=dict(boxstyle="round,pad=0.28", fc="#F6F8FB", ec="#D9E0E8", lw=0.6))

    fig.subplots_adjust(left=0.115, right=0.985, top=0.945, bottom=0.115)
    fig.savefig(FIG / "fig3_eqtl_coloc_and_eas.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# eQTL SE lookup from CSV (used in panel A)
SE_LOOKUP = {}
with open(DATA / "eqtl_part1.csv") as fh:
    for r in csv.DictReader(fh):
        if r["ds"] == "QTS000053/QTD001000":
            gene = "ERO1A" if r["gene_id"] == "ENSG00000197930" else "TXNDC16"
            SE_LOOKUP[(r["rsid"], gene)] = float(r["se"])
with open(DATA / "eqtl_region_QTD001000.csv") as fh:
    for r in csv.DictReader(fh):
        if r["rsid"] == "rs4901294" and (r["rsid"], "ERO1A" if r["gene_id"] == "ENSG00000197930" else "TXNDC16") not in SE_LOOKUP:
            gene = "ERO1A" if r["gene_id"] == "ENSG00000197930" else "TXNDC16"
            SE_LOOKUP[(r["rsid"], gene)] = float(r["se"])

if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    print("Wrote figures to", FIG)
