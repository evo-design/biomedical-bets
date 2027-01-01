#!/usr/bin/env python3
"""Figure 1 for degraders-on-3p. Reads results/ tables; writes analysis/degraders-on-3p/figures/fig1.{pdf,png} and the site PNG."""
import json, os, shutil, sys
import numpy as np
import pandas as pd
import matplotlib
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.colors import LinearSegmentedColormap

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401
from figstyle import *  # noqa

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results"
ROOT = REPO
OUT = f"{ROOT}/analysis/degraders-on-3p/figures/fig1"
SITE = f"{ROOT}/site/assets/figures/degraders-on-3p/fig1.png"

C_T, C_L = PAL["blue"], PAL["violet"]        # tumours, cell lines
C_INT, C_LOSS = PAL["blue"], PAL["magenta"]  # 3p intact, 3p loss

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: schematic of chromosome 3
axA = mm_axes(fig, 3, 57, 52, 29)
axA.set_xlim(-8, 206)
axA.set_ylim(0, 1)
axA.axis("off")
cy = pd.read_csv(f"{RES}/cytoband_chr3.tsv", sep="\t")
shade = {"gneg": "#ffffff", "gpos25": "#e2e3e4", "gpos50": "#cbcdce", "gpos75": "#b6b8ba", "gpos100": "#9d9fa2",
         "gvar": "#e2e3e4", "stalk": "#ffffff", "acen": "#ffffff"}
L3 = cy.e.max() / 1e6
CEN = 90.9
H = 0.15


def chromosome(y, lost_p=False):
    for r in cy.itertuples():
        s, e = r.s / 1e6, r.e / 1e6
        if r.stain == "acen":
            continue
        if lost_p and e <= CEN:
            continue
        axA.add_patch(Rectangle((s, y - H / 2), e - s, H, facecolor=shade[r.stain], edgecolor="none", zorder=1))
    # outlines (p and q arms as rounded boxes)
    for (s, e), ls, lw in [((0, CEN - 1.5), "--" if lost_p else "-", 0.5), ((CEN + 1.5, L3), "-", 0.5)]:
        axA.add_patch(FancyBboxPatch((s, y - H / 2), e - s, H, boxstyle="round,pad=0,rounding_size=2.2",
                                     facecolor="none", edgecolor=PAL["ink2"] if (lost_p and s == 0) else INK,
                                     linestyle=ls, linewidth=lw, zorder=2, mutation_aspect=0.02))


y_top, y_bot = 0.58, 0.24
chromosome(y_top)
chromosome(y_bot, lost_p=True)
loci = pd.read_csv(f"{RES}/e3_loci.tsv", sep="\t").set_index("gene")
mid = lambda g: (loci.loc[g, "start"] + loci.loc[g, "end"]) / 2e6  # gene midpoint, Mb
genes = [("CRBN", mid("CRBN"), PAL["magenta"]), ("VHL", mid("VHL"), PAL["violet"]), ("DCAF1", mid("DCAF1"), PAL["blue"])]
label_x = {"CRBN": 6, "VHL": 46, "DCAF1": 88}
for g, pos, col in genes:
    axA.plot([pos, pos], [y_top - H / 2, y_top + H / 2], color=col, lw=1.6, zorder=3, solid_capstyle="butt")
    axA.plot([pos, pos], [y_bot - H / 2, y_bot + H / 2], color=col, lw=1.6, zorder=3, alpha=0.35, solid_capstyle="butt")
    axA.plot([pos, label_x[g]], [y_top + H / 2 + 0.01, y_top + 0.25], color=INK, lw=0.4, zorder=3)
    axA.text(label_x[g], y_top + 0.265, g, ha="center", va="bottom", fontsize=7)
axA.text(CEN / 2, y_bot - 0.19, "3p", ha="center", va="center", fontsize=7)
axA.text((CEN + L3) / 2, y_bot - 0.19, "3q", ha="center", va="center", fontsize=7)
axA.text(L3 + 4, y_top, "copy 1", ha="left", va="center", fontsize=6)
axA.text(L3 + 4, y_bot, "copy 2", ha="left", va="center", fontsize=6)
axA.set_xlim(-8, L3 + 30)
# degrader icon: target - degrader - E3
from matplotlib.patches import Circle, Wedge
axI = mm_axes(fig, 9, 87, 40, 11)
axI.set_xlim(0, 40); axI.set_ylim(0, 11); axI.set_aspect("equal"); axI.axis("off")
axI.add_patch(Circle((5, 5.5), 3.0, facecolor=PAL["blue_light"], edgecolor=INK, lw=0.5))
axI.plot([8.0, 13.6], [5.5, 5.5], color=INK, lw=0.8)
axI.add_patch(Circle((8.7, 5.5), 0.75, facecolor=INK, edgecolor="none"))
axI.add_patch(Circle((12.9, 5.5), 0.75, facecolor=INK, edgecolor="none"))
axI.add_patch(Wedge((17.1, 5.5), 3.4, 215, 145, width=2.1, facecolor=PAL["magenta_light"], edgecolor=INK, lw=0.5))
axI.text(5, 0.9, "target", ha="center", va="center", fontsize=6)
axI.text(10.8, 9.3, "degrader", ha="center", va="center", fontsize=6)
axI.text(17.6, 0.9, "E3", ha="center", va="center", fontsize=6)
axI.text(21.8, 5.5, "CRBN or VHL", ha="left", va="center", fontsize=6)
panel_letter(fig, axI, "A", dx_mm=-6, dy_mm=-2)

# ------------------------------------------------------------------ B: arm-loss map for degrader E3 receptors
hm = pd.read_csv(f"{RES}/tcga_e3_arm_map.tsv", sep="\t")
cols = ["Pan-cancer", "LUSC", "KIRC", "HNSC", "ESCA", "LUAD", "CESC", "BRCA", "OV"]
M = hm[cols].values
axB = mm_axes(fig, 79, 62, 40.5, 34)
cmap = LinearSegmentedColormap.from_list("b", ["#fbfbfc", "#dfe6f5", "#b5d1ff", "#7badff", "#5f8fe0"])
axB.imshow(M, cmap=cmap, vmin=0, vmax=0.9, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        axB.text(j, i, f"{100 * M[i, j]:.0f}", ha="center", va="center", fontsize=5.5)
axB.set_xticks(range(len(cols)))
axB.set_xticklabels(["All"] + cols[1:], rotation=90)
axB.set_yticks(range(len(hm)))
axB.set_yticklabels([f"{g} ({a})" for a, g in zip(hm.arm, hm.genes)])
axB.tick_params(length=0)
for s in axB.spines.values():
    s.set_visible(False)
axB.axhline(0.5, color=INK, lw=0.5)
panel_letter(fig, axB, "B", dx_mm=-27, dy_mm=0.5)

# ------------------------------------------------------------------ C: dosage effect of 3p loss
nt = json.load(open(f"{RES}/numbers_tcga_expr.json"))["tcga_loss_effects"]
nc = json.load(open(f"{RES}/numbers_cptac.json"))
nd = json.load(open(f"{RES}/numbers_depmap.json"))["depmap_loss_effects"]
glist = ["CRBN", "VHL", "DCAF1", "DCAF16", "KLHDC2", "KEAP1", "DCAF15"]
axC = mm_axes(fig, 135, 62, 34, 29)
style_axes(axC)
sets = [("TCGA mRNA", C_T, False, lambda g: nt.get(g, {}).get("all")),
        # CPTAC VHL: the model without clear cell renal tumors (cptac_VHL_noCCRCC_*), as for TCGA and DepMap
        ("CPTAC protein", C_T, True, lambda g: (lambda t: {"effect_log2": nc.get(f"cptac_{t}_protein_loss_effect_log2"),
                                                 "ci": nc.get(f"cptac_{t}_protein_loss_effect_ci")} if f"cptac_{t}_protein_loss_effect_log2" in nc else None)(
                                                 g + "_noCCRCC" if g == "VHL" else g)),
        ("DepMap mRNA", C_L, False, lambda g: nd.get(f"rna_{g}")),
        ("CCLE protein", C_L, True, lambda g: nd.get(f"prot_{g}"))]
ypos = {g: i + (0.6 if i >= 3 else 0) for i, g in enumerate(glist)}
off = [-0.27, -0.09, 0.09, 0.27]
for k, (lab, col, filled, get) in enumerate(sets):
    for g in glist:
        r = get(g)
        if not r or r.get("effect_log2") is None:
            continue
        y = ypos[g] + off[k]
        axC.plot(r["ci"], [y, y], color=col, lw=0.6, zorder=2)
        axC.scatter(r["effect_log2"], y, s=9, facecolor=col if filled else "white", edgecolor=col, lw=0.6, zorder=3,
                    label=lab if g == "CRBN" else None)
axC.axvline(0, color=PAL["mid"], lw=0.5, zorder=1)
axC.set_yticks([ypos[g] for g in glist])
axC.set_yticklabels(glist)
axC.set_ylim(max(ypos.values()) + 0.6, -0.6)
axC.set_xlim(-0.72, 0.32)
axC.set_xticks([-0.6, -0.3, 0, 0.3])
axC.set_xlabel("Effect of 3p loss (log2)")
axC.axhline(2.8, color=PAL["light"], lw=0.5)
axC.legend(loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=2, handletextpad=0.1, borderaxespad=0.2, labelspacing=0.2,
           columnspacing=0.8, fontsize=6)
panel_letter(fig, axC, "C", dx_mm=-11, dy_mm=5.5)

# ------------------------------------------------------------------ D, E: PRISM rankings (all 6,790 treatments)
_RANKS = json.load(open(f"{RES}/numbers_prism_ranks.json"))  # compound sets defined in 07c_prism_ranks.py
BET = {n.upper() for n in _RANKS["bet"]["ranks"]}
IMID = {n.upper() for n in _RANKS["imid"]["ranks"]}


def rank_panel(ax, gene, hi, hi_labels, groups):
    R = pd.read_csv(f"{RES}/prism_rank_{gene}.tsv", sep="\t")
    R["s"] = -R.r  # sensitivity correlation: positive = more E3, more killing
    R = R.sort_values("s", ascending=False).reset_index(drop=True)
    R["rk"] = np.arange(1, len(R) + 1)
    ax.scatter(R.rk, R.s, s=1.2, color=PAL["mid2"], lw=0, zorder=1, rasterized=True)
    for names, col, lab in groups:
        m = R.name.str.upper().isin(names)
        ax.scatter(R.rk[m], R.s[m], s=10, color=col, edgecolor="white", lw=0.4, zorder=3, label=lab)
    for n, (dx, dy) in hi_labels.items():
        r = R[R.name.str.upper() == n].iloc[0]
        ax.annotate(n.capitalize() if n not in ("ARV-825", "E7820") else n, (r.rk, r.s), xytext=(r.rk + dx, r.s + dy),
                    fontsize=6, ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=1.5))
    m = R.name.str.upper().isin(hi)
    ax.scatter(R.rk[m], R.s[m], s=14, color=PAL["magenta"], edgecolor="white", lw=0.4, zorder=4)
    ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
    ax.set_xlim(-150, len(R) + 150)
    ax.set_xticks([1, 2000, 4000, 6000])
    ax.set_xticklabels(["1", "2,000", "4,000", "6,000"])
    ax.set_xlabel("Rank among 6,790 PRISM treatments")
    style_axes(ax)
    return R


axD = mm_axes(fig, 12, 11, 43, 35)
rank_panel(axD, "CRBN", {"ARV-825"}, {"ARV-825": (500, 0.0)},
           [(BET, C_T, "BET inhibitors"), (IMID, PAL["violet"], "IMiDs")])
axD.set_ylabel("Correlation with CRBN mRNA (r)")
axD.set_ylim(-0.24, 0.24)
axD.legend(loc="lower left", handletextpad=0.1, borderaxespad=0.1, fontsize=6)
panel_letter(fig, axD, "D", dx_mm=-11, dy_mm=0.5)

axE = mm_axes(fig, 72, 11, 43, 35)
rank_panel(axE, "DCAF15", {"INDISULAM", "TASISULAM", "E7820"},
           {"INDISULAM": (500, 0.0), "TASISULAM": (500, -0.025), "E7820": (500, -0.05)}, [])
axE.set_ylabel("Correlation with DCAF15 mRNA (r)")
axE.set_ylim(-0.24, 0.24)
panel_letter(fig, axE, "E", dx_mm=-11, dy_mm=0.5)

# ------------------------------------------------------------------ F: ARV-825 versus warhead by 3p status
a = pd.read_csv(f"{RES}/prism_arv825_plot.tsv", sep="\t", index_col=0)
a = a[a.status.isin(["loss", "intact"])]
axF = mm_axes(fig, 130, 11, 39, 35)
style_axes(axF)
rng = np.random.default_rng(0)
pos = 0
xt, xl = [], []
vals_F = []
for comp, lab in [("ARV-825", "ARV-825"), ("OTX015", "OTX015")]:
    x = a.dropna(subset=[comp]).copy()
    x["c"] = x[comp] - x.groupby("lineage")[comp].transform("mean")
    for st, col in [("intact", C_INT), ("loss", C_LOSS)]:
        v = x.loc[x.status == st, "c"].values
        vals_F.append(v)
        axF.scatter(pos + rng.uniform(-0.22, 0.22, len(v)), v, s=1.5, color=col, alpha=0.45, lw=0, zorder=1, rasterized=True)
        bp = axF.boxplot(v, positions=[pos], widths=0.55, showfliers=False, patch_artist=True, zorder=2,
                         medianprops=dict(color=INK, lw=0.9), whiskerprops=dict(color=INK, lw=0.5),
                         capprops=dict(color=INK, lw=0.5), boxprops=dict(facecolor="none", edgecolor=INK, lw=0.5))
        pos += 1
    xt.append(pos - 1.5)
    xl.append(lab)
    pos += 0.6
axF.set_xticks(xt)
axF.set_xticklabels(xl)
axF.set_xlim(-0.7, pos - 0.9)
# y limits cover every plotted line (at least -4.2 to 4.2)
vF = np.concatenate(vals_F)
axF.set_ylim(min(-4.2, np.floor((vF.min() - 0.2) * 2) / 2), max(4.2, np.ceil((vF.max() + 0.2) * 2) / 2))
axF.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
axF.set_ylabel("Viability, lineage-centered (log2)")
axF.scatter([], [], s=8, color=C_INT, label="3p intact")
axF.scatter([], [], s=8, color=C_LOSS, label="3p loss")
axF.legend(loc="upper right", handletextpad=0.1, borderaxespad=0.1, fontsize=6)
panel_letter(fig, axF, "F", dx_mm=-11, dy_mm=0.5)

audit_text(fig)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
save(fig, OUT)
os.makedirs(os.path.dirname(SITE), exist_ok=True)
shutil.copy(OUT + ".png", SITE)
print("saved", OUT)
