"""Figure 1: GPR1 variants set plasma CCL28 (locus, specificity, replication, allelic series, GPR1 expression)."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, RES, SITE  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

loc = pd.read_csv(RES / "locus.tsv", sep="\t")
panel = pd.read_csv(RES / "chemokine_panel.tsv", sep="\t")
lv = pd.read_csv(RES / "loya_variants.tsv", sep="\t")
rep = pd.read_csv(RES / "replication.tsv", sep="\t")
gt = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
genes = pd.read_csv(RES / "genes.tsv", sep="\t").to_dict("records")

C_KEY, C_2ND, C_RARE, C_OTHER = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
fig = new_figure(height_mm=104)

# A: CCL28 association across the GPR1 region, with genes
ax = mm_axes(fig, 13, 66, 92, 33)
style_axes(ax)
x = loc.base_pair_location / 1e6
y = -np.log10(loc.p_value_ccl28.clip(lower=1e-300))
ax.scatter(x, y, s=2.5, color=C_OTHER, lw=0, rasterized=False, zorder=1)
marks = [(206176329, "I307V", C_KEY, (8, -2)), (206189501, "rs4673345", C_2ND, (6, 4)),
         (206176878, "S124G", C_RARE, (-30, 8))]
for pos, lab, col, off in marks:
    r = loc[loc.base_pair_location == pos].iloc[0]
    yy = -np.log10(r.p_value_ccl28)
    ax.scatter([pos / 1e6], [yy], s=14, color=col, lw=0.4, edgecolor="white", zorder=3)
    ax.annotate(lab, (pos / 1e6, yy), xytext=off, textcoords="offset points", fontsize=6, va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ax.set_xlim(205.8, 206.6)
ax.set_ylim(0, 200)
ax.set_ylabel("CCL28, −log$_{10}$ P")
ax.set_xticklabels([])
panel_letter(fig, ax, "A", dx_mm=-11)
gx = mm_axes(fig, 13, 54, 92, 10)
gx.set_xlim(205.8, 206.6)
gx.set_ylim(-1.6, 1.7)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
for g in genes:
    nm = "GPR1" if g["external_name"] == "CMKLR2" else g["external_name"]
    a, b = g["start"] / 1e6, g["end"] / 1e6
    col = C_KEY if nm == "GPR1" else PAL["mid2"]
    gx.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
        (a, 0.15), b - a, 0.5, color=col, lw=0))
    if nm == "GPR1":
        gx.text((a + b) / 2, 0.85, gene(nm), fontsize=6, ha="center", va="bottom")
    elif nm == "EEF1B2":
        gx.text(b + 0.004, -1.0, gene(nm), fontsize=6, ha="center", va="center")
    elif nm == "NDUFS1":
        gx.text(b - 0.004, -0.3, gene(nm), fontsize=6, ha="right", va="center")
    else:
        gx.text((a + b) / 2, -0.3, gene(nm), fontsize=6, ha="center", va="center")
gx.set_xlabel("Chromosome 2 position (Mb, GRCh38)")

# B: chemokine specificity at the two common GPR1 variants
ax = mm_axes(fig, 124, 54, 44, 45)
style_axes(ax)
pv = panel.pivot(index="protein", columns="variant", values="z")
oth = pv.drop("CCL28")
ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
    (-2, -2), 4, 4, fill=False, ls=(0, (2, 1.5)), lw=0.5, ec=PAL["ink2"]))
ax.scatter(oth.rs3732083, oth.rs4673345, s=9, color=C_OTHER, lw=0.3, edgecolor="white", zorder=2)
ax.scatter(pv.loc["CCL28", "rs3732083"], pv.loc["CCL28", "rs4673345"], s=18, color=C_KEY, lw=0.4,
           edgecolor="white", zorder=3)
ch = lv[lv.protein == "RARRES2"].set_index("variant").z
ax.scatter(ch["rs3732083"], ch["rs4673345"], s=12, marker="D", color=PAL["ink2"], lw=0.3, edgecolor="white", zorder=3)
ax.annotate("CCL28", (pv.loc["CCL28", "rs3732083"], pv.loc["CCL28", "rs4673345"]), xytext=(4, 5),
            textcoords="offset points", fontsize=6)
ax.annotate("Chemerin", (ch["rs3732083"], ch["rs4673345"]), xytext=(-34, -9), textcoords="offset points", fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ax.text(-1.2, 3.6, f"{len(oth)} other\nchemokines", fontsize=6, ha="right", va="bottom")
ax.set_xlim(-30, 6)
ax.set_ylim(-21, 6)
ax.set_xlabel("z, I307V (rs3732083-C)")
ax.set_ylabel("z, rs4673345-G")
panel_letter(fig, ax, "B", dx_mm=-10)

# C: replication of I307V across cohorts and fluids (z, same allele)
ax = mm_axes(fig, 36, 11, 40, 32)
style_axes(ax)
r3 = rep[rep.variant == "rs3732083"].reset_index(drop=True)
lab = {"loya": "UK Biobank, Olink Explore", "AGES": "Iceland, SomaScan", "QAT": "Qatar, SomaScan",
       "SOREMEKUN": "Uganda, Olink Explore", "KNIGHTAA": "African American, SomaScan",
       "SCALLOP": "SCALLOP, Olink Target-96", "KALNAP": "Estonia, Olink Target-96", "W24CSF": "CSF 1, SomaScan",
       "W26CSF": "CSF 2, SomaScan"}
yy = np.arange(len(r3))[::-1]
for yv, r in zip(yy, r3.itertuples()):
    col = C_KEY if r.fluid != "CSF" else PAL["dusty"]
    ax.plot([0, r.z], [yv, yv], color=PAL["light"], lw=1.6, solid_capstyle="butt", zorder=1)
    ax.scatter([r.z], [yv], s=12, color=col, lw=0.3, edgecolor="white", zorder=3)
    if r.cohort == "SCALLOP":
        ax.scatter([r.z_expected_ukb_effect], [yv], s=12, facecolor="white", edgecolor=col, lw=0.6, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(yy)
ax.set_yticklabels([lab[c] for c in r3.cohort])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-30, 5)
ax.set_ylim(-0.7, len(r3) - 0.3)
ax.set_xlabel("z, I307V on CCL28")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.2, mfc="white", mec=C_KEY, mew=0.6,
                          label="Expected at\nUK Biobank effect")], loc="lower left", fontsize=6,
          bbox_to_anchor=(-0.02, -0.02))
panel_letter(fig, ax, "C", dx_mm=-34)

# D: allelic series in GPR1 (UK Biobank Olink)
ax = mm_axes(fig, 99, 11, 26, 32)
style_axes(ax)
c = lv[lv.protein == "CCL28"].set_index("variant")
af = c.eaf * 100  # effect-allele frequency (%) of each variant, read from the results table
series = [("rs3732083", f"I307V\n{af['rs3732083']:.0f}%, benign", C_KEY),
          ("rs4673345", f"rs4673345\n{af['rs4673345']:.0f}%, intronic", C_2ND),
          ("rs138365581", f"S124G\n{af['rs138365581']:.2f}%, damaging", C_RARE)]
for i, (v, l, col) in enumerate(series):
    r = c.loc[v]
    yv = len(series) - 1 - i
    ax.barh(yv, r.beta, height=0.55, color=col, lw=0)
    ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [yv, yv], color=PAL["ink"], lw=0.6)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(range(len(series))[::-1])
ax.set_yticklabels([s[1] for s in series])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.25, 0.45)
ax.set_xlabel("CCL28 change (SD)")
panel_letter(fig, ax, "D", dx_mm=-21)

# E: GTEx v10 eQTLs for GPR1 mRNA
ax = mm_axes(fig, 145, 11, 23, 32)
style_axes(ax)
g = gt[gt.gene == "CMKLR2"].copy()
tis = {"Testis": "Testis", "Skin_Sun_Exposed_Lower_leg": "Skin, leg", "Skin_Not_Sun_Exposed_Suprapubic":
       "Skin, suprapubic", "Cells_Cultured_fibroblasts": "Fibroblasts", "Thyroid": "Thyroid"}
order = ["Testis", "Thyroid", "Skin_Sun_Exposed_Lower_leg", "Skin_Not_Sun_Exposed_Suprapubic",
         "Cells_Cultured_fibroblasts"]
for i, t in enumerate(order):
    yv = len(order) - 1 - i
    ax.plot([-0.45, 0.7], [yv, yv], color=PAL["faint"], lw=0.5, zorder=0)
    for v, col, mk in [("rs4673345", C_2ND, "o"), ("rs3732083", C_KEY, "s")]:
        r = g[(g.variant == v) & (g.tissue == t)]
        if len(r):
            ax.scatter([r.nes.iloc[0]], [yv], s=12, marker=mk, color=col, lw=0.3, edgecolor="white", zorder=3)
ax.plot([0, 0], [-0.5, 4.5], color=PAL["ink2"], lw=0.4)
ax.set_yticks(range(len(order))[::-1])
ax.set_yticklabels([tis[t] for t in order])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.45, 0.75)
ax.set_xlabel(f"{gene('GPR1')} mRNA (NES)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.2, color=C_2ND, label="rs4673345-G"),
                   Line2D([], [], marker="s", ls="", ms=3.2, color=C_KEY, label="I307V")],
          loc="upper left", fontsize=6, bbox_to_anchor=(-0.03, 1.03), ncol=1)
ax.set_ylim(-0.5, 5.9)
panel_letter(fig, ax, "E", dx_mm=-20)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("figure 1 written")
