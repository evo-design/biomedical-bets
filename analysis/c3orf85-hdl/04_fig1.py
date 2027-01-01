#!/usr/bin/env python3
"""Step 4: Figure 1. Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, gene, audit_text, save  # noqa: E402

RES = A / "results"
N = json.loads((A / "numbers.json").read_text())
COL = {"C3orf85": PAL["blue"], "LINC00488": PAL["sage"], "MORC1": PAL["magenta"], "gwas": PAL["violet"]}
SITE = A.parents[1] / "site" / "assets" / "figures" / "c3orf85-hdl"


def lollipops(ax, pos, pip, base, color, scale=0.8):
    for x, p in zip(pos, pip):
        ax.plot([x, x], [base, base + p * scale], color=color, lw=0.6, solid_capstyle="butt", zorder=2)
    ax.scatter(pos, base + np.asarray(pip) * scale, s=4, color=color, zorder=3, linewidths=0)
    ax.axhline(base, color=PAL["mid"], lw=0.4, zorder=1)


def main():
    pips = pd.read_csv(RES / "locus_pips.tsv", sep="\t")
    genes = pd.read_csv(RES / "locus_genes.tsv", sep="\t")
    hpa = pd.read_csv(RES / "hpa_cells.tsv", sep="\t")
    cg = pd.read_csv(RES / "clpp_gene_max.tsv", sep="\t").set_index("qtlGene")
    h4 = pd.read_csv(RES / "ot_coloc_gene_by_set.tsv", sep="\t")
    gk = pd.read_csv(RES / "gwas_sets.tsv", sep="\t")
    morc1_q = json.loads((RES / "ot_locus.json").read_text())["best_pair_MORC1"]["credibleSetId_q"]

    fig = new_figure(height_mm=126)

    # ---------------------------------------------------------------- A: locus overview and zoom
    ax = mm_axes(fig, 34, 99, 80, 21)
    style_axes(ax)
    x0, x1 = 108.90e6, 109.26e6
    show = genes[genes.biotype.isin(["protein_coding"]) | (genes.approvedSymbol == "LINC00488")]
    show = show[(show.end > x0) & (show.start < x1)]
    for i, g in enumerate(show.itertuples()):
        c = COL.get(g.approvedSymbol, PAL["mid"])
        ax.plot([max(g.start, x0), min(g.end, x1)], [0, 0], color=c, lw=3, solid_capstyle="butt")
        ax.text((max(g.start, x0) + min(g.end, x1)) / 2, -0.32, gene(g.approvedSymbol), ha="center", va="top", fontsize=6)
    gw = pips[pips.track == "gwas"]
    mq = pips[pips.track == "MORC1"]
    lollipops(ax, gw.position, gw.posteriorProbability, 1.0, COL["gwas"])
    lollipops(ax, mq.position, mq.posteriorProbability * 4, 2.0, COL["MORC1"])
    z0, z1 = 109.1455e6, 109.1530e6
    ax.axvspan(z0 - 1500, z1 + 1500, color=PAL["faint"], zorder=0)
    ax.set_xlim(x0, x1)
    ax.set_ylim(-1.0, 2.95)
    ax.set_yticks([1.0, 2.0])
    ax.set_yticklabels(["HDL-C GWAS", f"{gene('MORC1')} eQTL, brain"])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xticks([108.9e6, 109.0e6, 109.1e6, 109.2e6])
    ax.set_xticklabels(["108.9", "109.0", "109.1", "109.2"])
    ax.set_xlabel("Chromosome 3 position (Mb, GRCh38)", labelpad=1)
    panel_letter(fig, ax, "A", dx_mm=-32)

    az = mm_axes(fig, 34, 70, 80, 20)
    style_axes(az)
    tracks = [("gwas", "HDL-C GWAS", 3.0), ("C3orf85", f"{gene('C3orf85')} exon eQTL, colon", 2.0),
              ("LINC00488", f"{gene('LINC00488')} eQTL, enterocytes", 1.0)]
    for key, lab, base in tracks:
        t = pips[pips.track == key]
        lollipops(az, t.position, t.posteriorProbability, base, COL[key], scale=2.6)
    az.axvspan(N["exon_start"], N["exon_end"], color=PAL["blue_light"], alpha=0.6, zorder=0, lw=0)
    az.axvline(N["lead_position"], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0)
    az.set_xlim(z0, z1)
    az.set_ylim(0.6, 3.95)
    az.set_yticks([b for _, _, b in tracks])
    az.set_yticklabels([lab for _, lab, _ in tracks])
    az.tick_params(axis="y", length=0)
    az.spines["left"].set_visible(False)
    ticks = np.arange(109.146e6, 109.1531e6, 0.002e6)
    az.set_xticks(ticks)
    az.set_xticklabels([f"{t / 1e6:.3f}" for t in ticks])
    az.set_xlabel(f"Position within {gene('C3orf85')} (Mb)", labelpad=1)

    # ---------------------------------------------------------------- B: HPA cell types
    ab = mm_axes(fig, 149, 70, 21, 50)
    style_axes(ab)
    c3 = hpa[(hpa.gene == "C3orf85") & ~hpa.germ_cell].sort_values(["ncpm", "cell_type"], ascending=[False, True]).head(8)
    labels = [s[0].upper() + s[1:] for s in c3.cell_type]
    labels = [lab.replace("Epididymal efferent duct absorptive cells", "Efferent duct cells") for lab in labels]
    vals = list(c3.ncpm)
    m1 = hpa[(hpa.gene == "MORC1") & (hpa.cell_type == "enterocytes")].ncpm.iloc[0]
    y = np.arange(len(vals) + 1)[::-1]
    ab.barh(y[:-1], vals, color=COL["C3orf85"], height=0.7)
    ab.barh(y[-1], [m1], color=COL["MORC1"], height=0.7)
    ab.set_yticks(y)
    ab.set_yticklabels(labels + [f"{gene('MORC1')}, enterocytes"], fontsize=6)
    ab.set_xlim(0, 1050)
    ab.set_xticks([0, 500, 1000])
    ab.set_xlabel(f"{gene('C3orf85')} RNA (nCPM)", labelpad=1)
    ab.text(m1 + 25, y[-1], f"{N['hpa_morc1_enterocytes']:g}", va="center", fontsize=6)
    panel_letter(fig, ab, "B", dx_mm=-30)

    # ---------------------------------------------------------------- C: maximum CLPP per gene
    ac = mm_axes(fig, 14, 19, 22, 35)
    style_axes(ac)
    order = ["C3orf85", "LINC00488", "MORC1"]
    v = [cg.loc[g, "max_clpp"] for g in order]
    ac.bar(range(3), v, color=[COL[g] for g in order], width=0.65)
    ac.set_yscale("log")
    ac.set_ylim(3e-4, 0.1)
    ac.axhline(N["clpp_threshold"], color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
    ac.set_xticks(range(3))
    ac.set_xticklabels([gene(g) for g in order], rotation=35, ha="right", fontsize=6)
    ac.set_ylabel("Maximum CLPP")
    panel_letter(fig, ac, "C", dx_mm=-11)

    # ---------------------------------------------------------------- D: OT COLOC H4 per GWAS set
    ad = mm_axes(fig, 50, 19, 24, 35)
    style_axes(ad)
    rng = np.random.default_rng(1)
    for i, g in enumerate(order):
        x = h4[h4.gene == g].sort_values("gwas").h4.values
        ad.scatter(i + rng.uniform(-0.22, 0.22, len(x)), x, s=5, color=COL[g], linewidths=0, alpha=0.8)
    ad.axhline(N["h4_threshold"], color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
    ad.set_ylim(0, 1.02)
    ad.set_xlim(-0.6, 2.6)
    ad.set_xticks(range(3))
    ad.set_xticklabels([gene(g) for g in order], rotation=35, ha="right", fontsize=6)
    ad.set_ylabel("Colocalization H4")
    panel_letter(fig, ad, "D", dx_mm=-11)

    # ---------------------------------------------------------------- E: effects of the lead variant's A allele
    lv = pd.read_csv(RES / "lead_variant_effects.tsv", sep="\t")
    lg = lv[(lv.studyType == "gwas") & lv.reportedBeta.notna()]
    ratio = lg.traitFromSource.str.contains("percentage", case=False)
    ae = mm_axes(fig, 89, 19, 17, 35)
    style_axes(ae)
    ae.axhline(0, color=PAL["mid"], lw=0.4)
    rng2 = np.random.default_rng(2)
    b0 = lg.sort_values("credibleSetId").reportedBeta[~ratio].values
    b1 = lg.sort_values("credibleSetId").reportedBeta[ratio].values
    ae.scatter(rng2.uniform(-0.2, 0.2, len(b0)), b0, s=5, color=COL["gwas"], linewidths=0, alpha=0.8)
    ae.scatter(1 + rng2.uniform(-0.12, 0.12, len(b1)), b1, s=7, facecolors="none", edgecolors=COL["gwas"], linewidths=0.6)
    ae.set_xlim(-0.6, 1.5)
    ae.set_ylim(-0.025, 0.025)
    ae.set_yticks([-0.02, 0, 0.02])
    ae.set_xticks([0, 1])
    ae.set_xticklabels(["HDL or apoA-I", "Phospholipid share"], rotation=35, ha="right", fontsize=6)
    ae.set_ylabel("Lipid effect per A allele\n(units as reported)")
    panel_letter(fig, ae, "E", dx_mm=-12)
    ae2 = mm_axes(fig, 119, 19, 13, 35)
    style_axes(ae2)
    ae2.axhline(0, color=PAL["mid"], lw=0.4)
    ev = [N["lead_beta_c3orf85_exon"], N["lead_beta_linc00488"]]
    ae2.bar([0, 1], ev, color=[COL["C3orf85"], COL["LINC00488"]], width=0.65)
    ae2.set_xlim(-0.6, 1.6)
    ae2.set_ylim(-0.6, 0.1)
    ae2.set_xticks([0, 1])
    ae2.set_xticklabels([gene("C3orf85"), gene("LINC00488")], rotation=35, ha="right", fontsize=6)
    ae2.set_ylabel("eQTL effect per A allele", labelpad=1)

    # ---------------------------------------------------------------- F: L2G scores in each set
    af = mm_axes(fig, 151, 19, 19, 35)
    style_axes(af)
    gs = gk.sort_values("id")
    for a, b in zip(gs.L2G_C3orf85, gs.L2G_MORC1):
        af.plot([0, 1], [a, b], color=PAL["light"], lw=0.4, zorder=1)
    af.scatter(np.zeros(len(gs)), gs.L2G_C3orf85, s=5, color=COL["C3orf85"], linewidths=0, zorder=2)
    af.scatter(np.ones(len(gs)), gs.L2G_MORC1, s=5, color=COL["MORC1"], linewidths=0, zorder=2)
    af.set_xlim(-0.4, 1.4)
    af.set_ylim(0, 0.8)
    af.set_xticks([0, 1])
    af.set_xticklabels([gene("C3orf85"), gene("MORC1")], rotation=35, ha="right", fontsize=6)
    af.set_ylabel("Locus-to-gene score")
    panel_letter(fig, af, "F", dx_mm=-11)

    audit_text(fig)
    save(fig, str(A / "figures" / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(A / "figures" / "fig1.png", SITE / "fig1.png")


if __name__ == "__main__":
    main()
