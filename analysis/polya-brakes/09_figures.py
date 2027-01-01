#!/usr/bin/env python3
"""Figure 1 (main) and Figure S1 for the polya-brakes paper. All values are read from results/ tables."""
import sys, json, gzip, os, shutil
import numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS
from figstyle import *
import matplotlib.patches as mpatches
from matplotlib.path import Path as MPath
from matplotlib.lines import Line2D
from common import RES

OUT = str(REPO / "analysis" / "polya-brakes" / "figures")
SITE = str(REPO / "site" / "assets" / "figures" / "polya-brakes")
os.makedirs(SITE, exist_ok=True)
C_ALE, C_PE = PAL["blue"], PAL["magenta"]
C_ALE_L, C_PE_L = PAL["blue_light"], PAL["magenta_light"]
C_GTEX = PAL["mid"]

c = pd.read_csv(RES / "junction_candidates_filtered.tsv", sep="\t")
num = json.load(open(RES.parent / "numbers.json"))
nmd = pd.read_csv(RES / "nmd_events.tsv", sep="\t")
hi3 = pd.read_csv(RES / "hi3_genes.tsv", sep="\t")
HI3 = set(hi3.loc[hi3.canonical_protein_coding, "gene"])
leads = json.load(open(RES / "leads.json"))
ltis = pd.read_csv(RES / "lead_tissue_psi.tsv", sep="\t")
conc = pd.read_csv(RES / "concordance.tsv", sep="\t")
EV = {"PKP2": "PKP2_i1_32894778", "NIPBL": "NIPBL_i11_36996472"}


def arc(ax, x0, x1, y, h, color, lw=0.9, up=True):
    s = 1 if up else -1
    verts = [(x0, y), (x0, y + s * h), (x1, y + s * h), (x1, y)]
    p = MPath(verts, [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
    ax.add_patch(mpatches.PathPatch(p, fc="none", ec=color, lw=lw))


def schematic(ax):
    ax.set_xlim(-4, 102); ax.set_ylim(6, 60); ax.axis("off")
    y = 31
    ax.plot([10, 90], [y, y], color=PAL["ink2"], lw=0.6, zorder=1)
    ax.add_patch(mpatches.Rectangle((2, y - 4), 16, 8, fc=PAL["mid"], ec="none", zorder=2))
    ax.add_patch(mpatches.Rectangle((82, y - 4), 16, 8, fc=PAL["mid"], ec="none", zorder=2))
    ax.add_patch(mpatches.Rectangle((42, y - 4), 13, 8, fc=C_ALE, ec="none", zorder=2))
    ax.text(10, y - 7, "Exon k", ha="center", va="top", fontsize=6)
    ax.text(90, y - 7, "Exon k+1", ha="center", va="top", fontsize=6)
    ax.text(48.5, y, "ALE", ha="center", va="center", fontsize=6, zorder=3)
    # poly(A) site at the 3' end of the ALE
    ax.plot([57, 57], [y, y - 8], color=INK, lw=0.6)
    ax.plot([57, 60.5], [y - 8, y - 8], color=INK, lw=0.6)
    ax.text(61.5, y - 8, "poly(A)", ha="left", va="center", fontsize=6)
    arc(ax, 18, 82, y + 4, 20, PAL["ink2"], up=True)
    ax.text(50, y + 21, "Full-length mRNA", ha="center", va="bottom", fontsize=6)
    arc(ax, 18, 42, y - 4, 13, C_ALE, up=False)
    ax.text(30, y - 15, "Short mRNA,\nno NMD", ha="center", va="top", fontsize=6, linespacing=1.05)
    # ASO over the ALE 3' splice site
    ax.plot([38.5, 45.5], [y + 6.2, y + 6.2], color=PAL["violet"], lw=2.4, solid_capstyle="round")
    ax.text(37.5, y + 6.2, "ASO", ha="right", va="center", fontsize=6)


def panel_asym(ax):
    f1 = c[c.F1]
    a = np.log10(f1.loc[f1.gencode_ALE_start, "asym"].clip(0.01, 1e5))
    p = np.log10(f1.loc[f1.gencode_PE_acceptor, "asym"].clip(0.01, 1e5))
    bins = np.linspace(-2, 5, 29)
    ax.hist(p, bins=bins, color=C_PE, alpha=0.8, label="Poison exons", edgecolor="white", lw=0.3)
    ax.hist(a, bins=bins, color=C_ALE, alpha=0.8, label="Last exons", edgecolor="white", lw=0.3)
    ax.axvline(1, color=INK, lw=0.5, ls=(0, (2, 2)))
    ax.set_xlabel("log$_{10}$ entry / exit reads")
    ax.set_ylabel("Annotated exons")
    ax.set_xticks([-2, 0, 2, 4]); ax.set_xticklabels(["≤−2", "0", "2", "4"])
    ax.legend(loc="upper right", fontsize=6, frameon=False, handlelength=0.8)
    style_axes(ax)


def panel_nmd(ax):
    a = nmd[nmd.cls == "ALE"].median_log2fc
    p = nmd[(nmd.cls == "PE") & nmd.gene.isin(HI3)].median_log2fc
    sr = nmd[nmd.gene.isin(["SRSF2", "SRSF3", "SRSF6", "SRSF7", "TRA2B"]) & (nmd.cls == "PE")].median_log2fc
    rng = np.random.default_rng(1)
    for i, (v, col, colL) in enumerate([(a, C_ALE, C_ALE_L), (p, C_PE, C_PE_L)]):
        vv = v.to_numpy()
        parts = ax.violinplot([vv], positions=[i], widths=0.75, showextrema=False)
        for b in parts["bodies"]:
            b.set_facecolor(colL); b.set_edgecolor("none"); b.set_alpha(1)
        ax.scatter(i + rng.uniform(-0.13, 0.13, len(vv)), vv, s=1.2, color=col, lw=0, alpha=0.7, zorder=3)
        q1, q2, q3 = np.percentile(vv, [25, 50, 75])
        ax.plot([i, i], [q1, q3], color=INK, lw=1.2, zorder=4)
        ax.plot([i - 0.15, i + 0.15], [q2, q2], color=INK, lw=0.8, zorder=4)
    ax.scatter(np.full(len(sr), 1.55), sr, s=6, marker="D", color=PAL["violet"], lw=0, zorder=5)
    ax.text(1.55, sr.max() + 0.3, "SR", ha="center", va="bottom", fontsize=6)
    ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Last\nexons", "Poison\nexons"])
    ax.set_xlim(-0.55, 1.8)
    ax.set_ylabel("log$_2$ usage change\non NMD inhibition")
    lo, hi = min(a.min(), p.min(), sr.min()), max(a.max(), p.max(), sr.max() + 0.8)
    if lo < -4 or hi > 4.6:
        raise SystemExit(f"panel C values outside the axis: {lo:.2f} to {hi:.2f}")
    ax.set_ylim(-4, 4.6); ax.set_yticks([-4, -2, 0, 2, 4])
    style_axes(ax)


def panel_conc(ax):
    lo = 0.001
    for s, col in [("PE", C_PE), ("ALE", C_ALE)]:
        x = conc[conc.set == s]
        ax.scatter(np.clip(x.living_psi, lo, 1), np.clip(x.gtex_psi, lo, 1), s=4, color=col, lw=0.25, ec="white",
                   alpha=0.9, zorder=3, label="Last exons" if s == "ALE" else "Poison exons")
    ax.plot([lo, 1], [lo, 1], color=INK, lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, 1); ax.set_ylim(lo, 1)
    ticks = [0.001, 0.01, 0.1, 1]
    ax.set_xticks(ticks); ax.set_yticks(ticks)
    ax.set_xticklabels(["0.1", "1", "10", "100"]); ax.set_yticklabels(["0.1", "1", "10", "100"])
    ax.minorticks_off()
    ax.set_xlabel("Living tissue usage (%)")
    ax.set_ylabel("GTEx usage (%)")
    h, l = ax.get_legend_handles_labels()
    ax.legend(h[::-1], l[::-1], loc="upper left", fontsize=6, frameon=False, handlelength=0.6, borderaxespad=0.1)
    style_axes(ax)


def panel_lead(ax, gene, rows, legend=False):
    """Bars: pooled usage (GTEx tissue, living cohort, or a disease group within one study). Open circles: single
    living-tissue studies with >= 50 reads (results/leads.json)."""
    t = ltis[ltis.event == EV[gene]].set_index("tissue")
    d = leads[EV[gene]]
    vals = []
    for lab, kind, key in rows:
        pts = []
        if kind == "gtex":
            v = t.loc[key, "psi"] if key in t.index and t.loc[key, "denom"] >= 100 else np.nan
        elif kind == "group":
            v = d[key]["psi"]
        else:
            v = d.get(f"living_{key}_psi")
            pts = [x["psi"] for k, x in sorted(d.items()) if k.startswith(f"study_{key}_") and x["psi"] is not None]
        if v is None or np.isnan(v):
            raise SystemExit(f"no value for {gene} {lab}")
        vals.append((lab, kind, v, pts))
    yy = np.arange(len(vals))[::-1].astype(float)
    ng = sum(1 for r in rows if r[1] == "gtex")
    yy[ng:] -= 0.5
    for (lab, kind, v, pts), y_ in zip(vals, yy):
        ax.barh(y_, 100 * v, color=C_GTEX if kind == "gtex" else C_ALE, height=0.68)
        if pts:
            ax.scatter(100 * np.array(pts), np.full(len(pts), y_), s=9, facecolor="white", edgecolor=INK, lw=0.5, zorder=4)
    ax.set_yticks(yy)
    ax.set_yticklabels([v[0] for v in vals])
    ax.set_ylim(yy.min() - 0.6, yy.max() + 0.6)
    ax.set_xlim(0, 75); ax.set_xticks([0, 25, 50, 75])
    ax.set_xlabel("Last-exon usage (%)")
    ax.set_title(gene, fontsize=7, loc="left", style="italic", pad=2)
    ax.tick_params(axis="y", length=0)
    style_axes(ax); ax.spines["left"].set_visible(False)
    if legend:
        h = [mpatches.Patch(color=C_GTEX, label="GTEx"), mpatches.Patch(color=C_ALE, label="Living, pooled"),
             Line2D([], [], ls="none", marker="o", ms=3, mfc="white", mec=INK, mew=0.5, label="One study")]
        ax.legend(handles=h, loc="lower right", fontsize=6, frameon=False, handlelength=0.8, borderaxespad=0.1)


PKP2_ROWS = [("Left ventricle", "gtex", "Heart - Left Ventricle"), ("Atrial appendage", "gtex", "Heart - Atrial Appendage"),
             ("Surgical ventricle", "living", "heart_surgical"),
             ("Healthy ventricle", "group", "sens_heart_surgical_group_SRP186138_healthy"),
             ("Stem-cell myocytes", "living", "ipsc_cm")]
NIPBL_ROWS = [("Frontal cortex", "gtex", "Brain - Frontal Cortex (BA9)"), ("Cortex", "gtex", "Brain - Cortex"),
              ("Resected temporal lobe", "living", "brain_surgical"), ("Stem-cell neurons", "living", "neurons"),
              ("Stem-cell myocytes", "living", "ipsc_cm")]


def main_fig():
    H = 109
    fig = new_figure(H)
    axA = mm_axes(fig, 0, 56, 62, 46); schematic(axA)
    axB = mm_axes(fig, 77, 64, 40, 36); panel_asym(axB)
    axC = mm_axes(fig, 138, 64, 31, 36); panel_nmd(axC)
    axD = mm_axes(fig, 12, 9, 36, 36); panel_conc(axD)
    axE = mm_axes(fig, 83, 9, 28, 34); panel_lead(axE, "PKP2", PKP2_ROWS, legend=True)
    axF = mm_axes(fig, 141, 9, 28, 34); panel_lead(axF, "NIPBL", NIPBL_ROWS)
    W, Hf = fig.get_size_inches() / MM
    for row, dx in [([axA, axB, axC], [0, -10, -10]), ([axD, axE, axF], [-11, -26, -30])]:
        top = max(ax.get_position().y1 for ax in row) * Hf      # letters share the baseline of the tallest panel
        for ax, x in zip(row, dx):
            panel_letter(fig, ax, "ABCDEF"[[axA, axB, axC, axD, axE, axF].index(ax)], dx_mm=x,
                         dy_mm=1.5 + top - ax.get_position().y1 * Hf)
    audit_text(fig)
    save(fig, f"{OUT}/fig1")


# ------------------------------------------------------------------ Figure S1
def s_pas(ax):
    labels = ["Annotated\nends", "Random\nintronic"]
    pa = [num["gencode_isoforms_polyasite_any_frac"], num["background_polyasite_any_frac"]]
    ps = [num["gencode_isoforms_polyasite_strong_frac"], num["background_polyasite_strong_frac"]]
    db = [num["gencode_isoforms_polyadb_any_frac"], num["background_polyadb_any_frac"]]
    x = np.arange(2)
    w = 0.26
    ax.bar(x - w, 100 * np.array(pa), w * 0.92, color=C_ALE_L, label="PolyASite")
    ax.bar(x, 100 * np.array(ps), w * 0.92, color=C_ALE, label="PolyASite, ≥2 protocols")
    ax.bar(x + w, 100 * np.array(db), w * 0.92, color=PAL["violet_mid"], label="PolyA_DB")
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("Poly(A) site within 200 nt (%)")
    ax.set_ylim(0, 50)
    ax.legend(loc="upper right", fontsize=6, frameon=False, handlelength=0.8)
    style_axes(ax)


def s_funnel(ax):
    labels = ["Entry into intron", "One-sided", "Poly(A) site", "Usage ≥5%", "Not in Alu", "Not post-mortem"]
    vals = [num[f"census_F{i}_genes"] for i in range(1, 7)]
    yy = np.arange(len(vals))[::-1]
    ax.barh(yy, vals, color=[PAL["mid2"]] * 3 + [C_ALE_L, C_ALE_L, C_ALE], height=0.62)
    for y_, v in zip(yy, vals):
        ax.text(v + 8, y_, str(v), va="center", fontsize=6)
    ax.set_yticks(yy); ax.set_yticklabels(labels)
    ax.set_xlim(0, 450); ax.set_xticks([0, 200, 400])
    ax.set_xlabel("Genes (of 428)")
    ax.tick_params(axis="y", length=0)
    style_axes(ax); ax.spines["left"].set_visible(False)


def s_nmd_designs(ax):
    keys = sorted([k for k in num if k.startswith("nmd_sr_pe_log2fc_")], key=lambda k: num[k])
    v = [num[k] for k in keys]
    yy = np.arange(len(keys))
    ax.barh(yy, v, color=[PAL["violet"] if x >= 1 else PAL["mid"] for x in v], height=0.65)
    ax.axvline(1, color=INK, lw=0.5, ls=(0, (2, 2)))
    lab = [k.replace("nmd_sr_pe_log2fc_", "").replace("_", " ").replace("siSMG6 SMG7", "siSMG6/7") for k in keys]
    ax.set_yticks(yy); ax.set_yticklabels(lab, fontsize=6)
    ax.set_xlabel("log$_2$ fold, SR exons")
    ax.tick_params(axis="y", length=0)
    style_axes(ax)


def s_downstream(ax):
    x = conc[conc.set == "ALE"]
    for p, m in [("heart_surgical", "o"), ("brain_surgical", "^")]:
        y = x[x.pair == p]
        ax.scatter(y.downstream_len / 1000, y.log2_ratio, s=4, marker=m, color=C_ALE, lw=0.25, ec="white", alpha=0.9,
                   label="Heart" if p.startswith("heart") else "Brain")
    ax.set_xscale("log")
    ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
    ax.set_xlabel("mRNA 3' of the junction (kb)")
    ax.set_ylabel("log$_2$ GTEx / living usage")
    ax.minorticks_off()
    ax.set_xticks([1, 3, 10]); ax.set_xticklabels(["1", "3", "10"])
    ax.legend(loc="upper left", fontsize=6, frameon=False, handlelength=0.6, borderaxespad=0.1)
    style_axes(ax)


def s_isch(ax):
    sm = pd.read_csv(RES / "lead_gtex_samples.tsv", sep="\t")   # GTEx samples with >= 10 reads (08_leads.py)
    sm = sm[(sm.event == EV["PKP2"]) & (sm.tissue == "Heart - Left Ventricle")]
    a, b = sm.entry.to_numpy(), sm.canonical.to_numpy()
    ax.scatter(sm.isch.to_numpy() / 60, 100 * a / (a + b), s=2.5, color=C_GTEX, lw=0, alpha=0.9, label="GTEx")
    lv = leads[EV["PKP2"]]["living_heart_surgical_psi"]
    ax.axhline(100 * lv, color=C_ALE, lw=1.0, label="Surgical")
    ax.set_xlabel("Ischemic time (h)")
    ax.set_ylabel("Last-exon usage (%)")
    ax.set_title("PKP2", fontsize=7, loc="left", style="italic", pad=2)
    ax.set_ylim(0, 80)
    ax.legend(loc="upper right", fontsize=6, frameon=False, handlelength=0.8, borderaxespad=0.1)
    style_axes(ax)


def s_studies(ax):
    lab_coh = {"heart_surgical": "ventricle", "ipsc_cm": "myocytes", "brain_surgical": "temporal lobe", "neurons": "neurons"}
    order = [("PKP2", "heart_surgical"), ("PKP2", "ipsc_cm"), ("NIPBL", "brain_surgical"), ("NIPBL", "neurons"), ("NIPBL", "ipsc_cm")]
    labs = []
    for i, (g, coh) in enumerate(order):
        d = leads[EV[g]]
        v = [x["psi"] for k, x in d.items() if k.startswith(f"study_{coh}_") and isinstance(x, dict) and x["psi"] is not None]
        ax.scatter(np.full(len(v), i), 100 * np.array(v), s=7, color=C_ALE, lw=0.3, ec="white", zorder=3)
        ax.plot([i - 0.28, i + 0.28], [100 * d[f"living_{coh}_psi"]] * 2, color=INK, lw=0.8)
        labs.append(f"{g} {lab_coh[coh]}")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(labs, fontsize=6, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_ylabel("Usage per study (%)")
    ax.set_ylim(0, 60)
    ax.set_xlim(-0.6, len(order) - 0.4)
    style_axes(ax)


def figS1():
    H = 100
    fig = new_figure(H)
    a = mm_axes(fig, 12, 58, 30, 36); s_pas(a)
    b = mm_axes(fig, 77, 58, 30, 36); s_funnel(b)
    cc = mm_axes(fig, 148, 58, 21, 36); s_nmd_designs(cc)
    d = mm_axes(fig, 12, 12, 34, 34); s_downstream(d)
    e = mm_axes(fig, 68, 12, 34, 34); s_isch(e)
    f = mm_axes(fig, 128, 22, 40, 24); s_studies(f)
    for ax, L, dx in [(a, "A", -11), (b, "B", -26), (cc, "C", -36), (d, "D", -11), (e, "E", -11), (f, "F", -11)]:
        panel_letter(fig, ax, L, dx_mm=dx)
    audit_text(fig)
    save(fig, f"{OUT}/figS1")


if __name__ == "__main__":
    main_fig()
    figS1()
    shutil.copy(f"{OUT}/fig1.png", f"{SITE}/fig1.png")
    print("saved")
