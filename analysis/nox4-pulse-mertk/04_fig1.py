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
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, gene, audit_text, save  # noqa: E402

RES = A / "results"
N = json.loads((A / "numbers.json").read_text())
SITE = A.parents[1] / "site" / "assets" / "figures" / "nox4-pulse-mertk"
C1, C2 = PAL["blue"], PAL["magenta"]
FLIP = {1: -1.0, 2: 1.0}


def lollipops(ax, pos, pip, base, color, scale=0.8):
    for x, p in zip(pos, pip):
        ax.plot([x, x], [base, base + p * scale], color=color, lw=0.6, solid_capstyle="butt", zorder=2)
    ax.scatter(pos, base + np.asarray(pip) * scale, s=4, color=color, zorder=3, linewidths=0)


def main():
    ot = json.loads((RES / "ot_nox4.json").read_text())
    pips = pd.read_csv(RES / "locus_pips.tsv", sep="\t")
    genes = pd.read_csv(RES / "locus_genes.tsv", sep="\t")
    prot = pd.read_csv(RES / "ukbppp_proteins.tsv", sep="\t")
    co = pd.read_csv(RES / "pp_coloc_ot.tsv", sep="\t")
    nq = pd.read_csv(RES / "nox4_qtl_sets.tsv", sep="\t")
    ld = pd.read_csv(RES / "ld.tsv", sep="\t")
    pos = ot["lead_positions"]

    fig = new_figure(height_mm=118)

    # ---------------------------------------------------------------- A: locus overview and zoom
    ax = mm_axes(fig, 30, 103, 92, 9)
    x0, x1 = 89.15e6, 89.72e6
    show = genes[(genes.biotype == "protein_coding") & (genes.end > x0) & (genes.start < x1)]
    show = show.drop_duplicates("approvedSymbol")
    for g in show.itertuples():
        c = PAL["violet"] if g.approvedSymbol == "NOX4" else PAL["mid"]
        a, b = max(g.start, x0), min(g.end, x1)
        ax.plot([a, b], [0, 0], color=c, lw=3, solid_capstyle="butt")
        ax.text((a + b) / 2, -0.9, gene(g.approvedSymbol), ha="center", va="top", fontsize=6)
    # zoom window: at least 89.455 to 89.502 Mb, widened to hold every plotted credible-set variant
    zoom_tracks = [f"s{s}_{k}" for k in ("pp", "mertk") for s in (1, 2)] + ["nox4_eqtl"]
    zpos = pips[pips.track.isin(zoom_tracks)].position
    z0 = min(89.455e6, np.floor((zpos.min() - 1500) / 1e3) * 1e3)
    z1 = max(89.502e6, np.ceil((zpos.max() + 1500) / 1e3) * 1e3)
    ax.axvspan(z0, z1, color=PAL["faint"], zorder=0)
    ax.set_xlim(x0, x1)
    ax.set_ylim(-2.6, 1.0)
    ax.set_yticks([])
    for s in ("left", "top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xticks([89.2e6, 89.4e6, 89.6e6])
    ax.set_xticklabels(["89.2", "89.4", "89.6"])
    ax.tick_params(axis="x", pad=1)
    ax.set_xlabel("Chromosome 11 position (Mb, GRCh38)", labelpad=1)
    panel_letter(fig, ax, "A", dx_mm=-28, dy_mm=2)

    az = mm_axes(fig, 30, 66, 92, 26)
    style_axes(az)
    tracks = [("pp", "Pulse pressure GWAS", 3.0), ("mertk", "Plasma MERTK pQTL", 2.0)]
    for key, lab, base in tracks:
        for s, c in ((1, C1), (2, C2)):
            t = pips[pips.track == f"s{s}_{key}"]
            lollipops(az, t.position, t.posteriorProbability, base, c)
        az.axhline(base, color=PAL["mid"], lw=0.4, zorder=1)
    t = pips[pips.track == "nox4_eqtl"]
    lollipops(az, t.position, t.posteriorProbability, 1.0, PAL["sage"])  # usage QTL: same color as in D
    az.axhline(1.0, color=PAL["mid"], lw=0.4, zorder=1)
    nx = ot["nox4_location"]
    az.plot([z0, min(nx[2], z1)], [0.3, 0.3], color=PAL["violet"], lw=3, solid_capstyle="butt")
    az.text(z0 + 400, 0.55, gene("NOX4"), ha="left", va="bottom", fontsize=6)
    for rs, s in (("rs494144", 1), ("rs2289125", 2)):
        az.text(pos[rs], 3.98, rs, ha="center", va="bottom", fontsize=6)
    az.set_xlim(z0, z1)
    az.set_ylim(0.0, 4.25)
    az.set_yticks([3.0, 2.0, 1.0])
    az.set_yticklabels(["Pulse pressure GWAS", "Plasma MERTK pQTL", f"{gene('NOX4')} usage QTL, tibial artery"])
    az.tick_params(axis="y", length=0)
    az.spines["left"].set_visible(False)
    ticks = np.arange(np.ceil(z0 / 1e4) * 1e4, z1 + 1, 1e4)
    az.set_xticks(ticks)
    az.set_xticklabels([f"{x / 1e6:.2f}" for x in ticks])
    az.set_xlabel("Position (Mb)", labelpad=1)

    # ---------------------------------------------------------------- B: aligned z-scores
    ab = mm_axes(fig, 145, 69, 24, 41)
    style_axes(ab)
    rows = ["Pulse pressure", "MERTK", "SEMA3F", "SEMA4C", "CLEC4G", "VSNL1"]
    y = np.arange(len(rows))[::-1]
    h = 0.36
    for s, c, off in ((1, C1, h / 2), (2, C2, -h / 2)):
        vals = [N[f"s{s}_pp_z_aligned"]]
        rs = "rs494144" if s == 1 else "rs2289125"
        for p_ in rows[1:]:
            x = prot[(prot.rsid == rs) & (prot.protein == p_)]
            vals.append(float(FLIP[s] * x.reportedBeta.iloc[0] / x.reportedStandardError.iloc[0]) if len(x) else np.nan)
        vv = np.array(vals)
        ok = ~np.isnan(vv)
        ab.barh(y[ok] + off, vv[ok], height=h, color=c, label=f"Signal {s}")
    ab.set_yticks(y)
    ab.set_yticklabels(rows)
    ab.set_xlim(0, 18)
    ab.set_xticks([0, 5, 10, 15])
    ab.set_xlabel("z, allele raising\npulse pressure", labelpad=1)
    ab.legend(loc="lower right", fontsize=6, bbox_to_anchor=(1.02, 0.0))
    panel_letter(fig, ab, "B", dx_mm=-20)

    # ---------------------------------------------------------------- C: colocalization with pulse pressure
    ac = mm_axes(fig, 15, 16, 34, 34)
    style_axes(ac)
    cats = ["MERTK", "SEMA3F", "SEMA4C", "CLEC4G", "VSNL1"]
    for s, c, off in ((1, C1, -0.12), (2, C2, 0.12)):
        y_ = co[(co.signal == s) & (co.projectId == "UKB_PPP_EUR")].copy()
        y_["p"] = y_.traitFromSource.str.split(":").str[0]
        for i, p_ in enumerate(cats):
            x = y_[y_.p == p_]
            if len(x):
                ac.scatter(i + off, x.h4.iloc[0], s=12, color=c, linewidths=0, zorder=3)
        z = co[(co.signal == s) & (co.gene == "NOX4")]
        if len(z):
            ac.scatter(np.full(len(z), len(cats)) + off, z.h4, s=12, color=c, linewidths=0, zorder=3)
    ac.axhline(0.8, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
    ac.set_ylim(0.75, 1.01)
    ac.set_yticks([0.8, 0.9, 1.0])
    ac.set_xlim(-0.6, len(cats) + 0.6)
    ac.set_xticks(range(len(cats) + 1))
    ac.set_xticklabels(cats + [gene("NOX4") + " QTL"], rotation=40, ha="right", fontsize=6)
    ac.set_ylabel("Colocalization H4 with pulse pressure")
    panel_letter(fig, ac, "C", dx_mm=-12)

    # ---------------------------------------------------------------- D: rs2289125 C allele in NOX4 QTLs
    ad = mm_axes(fig, 92, 16, 26, 34)
    style_axes(ad)
    nr = nq[nq.beta_rs2289125.notna()].copy()

    def label(sid):
        tissue = "Aorta" if "aorta" in sid else ("Tibial artery" if "tibial" in sid else "Adipose")
        if "txrev" in sid:
            feat = "5′ start usage"  # txrevise "upstream" event group: alternative transcript starts
        elif "_exon_" in sid:
            feat = "exon"
        else:
            feat = "transcript 393282"
        return f"{tissue}, {feat}"
    nr["label"] = nr.studyId.map(label)
    nr["usage"] = nr.studyId.str.contains("txrev")
    nr = nr.sort_values(["beta_rs2289125", "label"]).reset_index(drop=True)
    yy = np.arange(len(nr))
    ad.barh(yy, nr.beta_rs2289125, color=[PAL["sage"] if u else PAL["violet"] for u in nr.usage], height=0.65)
    ad.axvline(0, color=PAL["ink"], lw=0.5)
    ad.set_yticks(yy)
    ad.set_yticklabels(nr.label, fontsize=6)
    ad.set_xlim(-0.5, 0.7)
    ad.set_xticks([-0.4, 0, 0.4])
    ad.set_xlabel("Effect of rs2289125 C", labelpad=1)
    panel_letter(fig, ad, "D", dx_mm=-34)

    # ---------------------------------------------------------------- E: LD between the leads
    ae = mm_axes(fig, 142, 24, 24, 24)
    names = ["rs494144", "rs564699", "rs2289125"]
    M = np.eye(3)
    for t in ld.itertuples():
        i, j = names.index(t.variant1), names.index(t.variant2)
        M[i, j] = M[j, i] = t.r2
    ae.imshow(M, cmap=_cmap(), vmin=0, vmax=1)
    for i in range(3):
        for j in range(3):
            if i != j:
                ae.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=6)
    ae.set_xticks(range(3))
    ae.set_yticks(range(3))
    ae.set_xticklabels(names, rotation=40, ha="right", fontsize=6)
    ae.set_yticklabels(names, fontsize=6)
    ae.tick_params(length=0)
    for s in ae.spines.values():
        s.set_visible(False)
    panel_letter(fig, ae, "E", dx_mm=-17)

    audit_text(fig)
    save(fig, str(A / "figures" / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(A / "figures" / "fig1.png", SITE / "fig1.png")


def _cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("r2", ["#ffffff", PAL["blue_light"], PAL["blue"]])


if __name__ == "__main__":
    main()
