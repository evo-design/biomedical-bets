"""Figure 1: the allele at rs1471401 that lowers SPP1 expression raises abdominal aortic aneurysm risk.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, REPO, RES, SITE  # noqa: E402

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(HERE / "numbers.json"))
SITE.mkdir(parents=True, exist_ok=True)
C_HI, C_BG, C_IND, C_DEP = PAL["magenta"], PAL["mid"], PAL["blue"], PAL["lavender"]

fig = new_figure(112)
TOP, H1 = 64, 42      # top row
BOT, H2 = 10, 38      # bottom row

# ------------------------------------------------------------------ (A) regional association, two tracks + genes
reg = pd.read_csv(RES / "regional_tibial_artery.tsv.gz", sep="\t")
genes = pd.read_csv(RES / "genes_window.tsv", sep="\t")
x0, x1 = 87.70, 88.25
is_lead = reg.position == 87853188   # rs1471401
tracks = [("p_aaa", "Aneurysm, FinnGen\n" + r"$-\log_{10}$ p", TOP + 24, 18),
          ("p_eqtl", gene("SPP1") + " RNA, artery\n" + r"$-\log_{10}$ p", TOP + 4, 18)]
axes_a = []
for col, lab, y, h in tracks:
    ax = mm_axes(fig, 15, y, 76, h)
    style_axes(ax)
    lp = -np.log10(reg[col].values)
    ax.scatter(reg.position[~is_lead] / 1e6, lp[~is_lead], s=2.2, color=C_BG, lw=0, zorder=2)
    ax.scatter(reg.position[is_lead] / 1e6, lp[is_lead], s=12, color=C_HI, lw=0, zorder=3)
    ax.set_xlim(x0, x1)
    ax.set_ylim(0, lp.max() * 1.12)
    ax.set_ylabel(lab, fontsize=6)
    ax.tick_params(axis="x", labelbottom=False)
    axes_a.append(ax)
lead = reg[is_lead].iloc[0]
axes_a[0].annotate("rs1471401", (lead.position / 1e6, -np.log10(lead.p_aaa)), xytext=(6, 0),
                   textcoords="offset points", fontsize=6, va="center")
gx = mm_axes(fig, 15, TOP - 4, 76, 7.5)
gx.set_xlim(x0, x1)
gx.set_ylim(0, 1)
for s in ("left", "right", "top"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
for _, gr in genes.iterrows():
    a, b = max(gr.start / 1e6, x0), min(gr.end / 1e6, x1)
    if b <= x0 or a >= x1:
        continue
    gx.add_patch(matplotlib.patches.Rectangle((a, 0.72), b - a, 0.22, color=PAL["ink2"], lw=0))
    ha, xt = {"IBSP": ("right", b), "MEPE": ("left", a)}.get(gr.symbol, ("center", (a + b) / 2))
    gx.text(xt, 0.6, gr.symbol, ha=ha, va="top", fontsize=5.5, style="italic")
gx.set_xlabel("Chromosome 4 position (Mb, GRCh38)", labelpad=1)
panel_letter(fig, axes_a[0], "A", dx_mm=-12)

# ------------------------------------------------------------------ (B) per-variant z scores, aligned to the SPP1-raising allele
ax = mm_axes(fig, 113, TOP + 2, 50, 40)
style_axes(ax)
z_e = reg.beta_eqtl / reg.se_eqtl
z_a = reg.beta_aaa / reg.se_aaa
sg = np.sign(z_e).replace(0, 1)
xe, ya = z_e * sg, z_a * sg
ax.axhline(0, color=PAL["ink2"], lw=0.4, zorder=1)
ax.scatter(xe[~is_lead], ya[~is_lead], s=2.2, color=C_BG, lw=0, zorder=2)
ax.scatter(xe[is_lead], ya[is_lead], s=12, color=C_HI, lw=0, zorder=3)
ax.set_xlim(0, xe.max() * 1.05)
ax.set_xlabel(gene("SPP1") + " RNA in artery, z score")
ax.set_ylabel("Aneurysm risk, z score")
panel_letter(fig, ax, "B", dx_mm=-10)

# ------------------------------------------------------------------ (C) G-allele effect on SPP1 in every expression trait
L = pd.read_csv(RES / "eqtl_rs1471401.tsv", sep="\t")
L = L[L.gene == "SPP1"].copy()
ax = mm_axes(fig, 15, BOT, 52, H2)
style_axes(ax)
lp = -np.log10(L.p)
sig = L.p < 1e-4
myel = L.tissue.str.contains("monocyte|macrophage", case=False)
art = L.group.str.startswith("artery_")
ax.axvline(0, color=PAL["ink2"], lw=0.4, zorder=1)
ax.axhline(4, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=1)
ax.scatter(L.beta_G[~sig], lp[~sig], s=4, color=C_BG, lw=0, zorder=2)
ax.scatter(L.beta_G[sig & myel], lp[sig & myel], s=6, color=PAL["violet"], lw=0, zorder=3, label="monocytes, macrophages")
ax.scatter(L.beta_G[sig & art], lp[sig & art], s=6, color=PAL["sage"], lw=0, zorder=3, label="arteries")
ax.scatter(L.beta_G[sig & ~myel & ~art], lp[sig & ~myel & ~art], s=6, color=C_IND, lw=0, zorder=3,
           label="other tissues and cells")
ax.set_xlabel("Effect of G on " + gene("SPP1") + " RNA")
ax.set_ylabel(r"$-\log_{10}$ p")
ax.set_ylim(-0.03 * lp.max(), 1.32 * lp.max())   # headroom so the legend covers no point
ax.legend(loc="upper right", bbox_to_anchor=(1.03, 1.06), fontsize=5.5, handletextpad=0.1, borderaxespad=0,
          frameon=True, facecolor="white", edgecolor="none", framealpha=1)   # opaque, so the zero line stays behind the text
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ (D) odds ratio per G allele for aneurysm, by cohort
T = pd.read_csv(RES / "cohorts_rs1471401.tsv", sep="\t").set_index("cohort")
order = ["MVP", "FinnGen", "UK Biobank", "FinnGen + UK Biobank", "AAAgen"]
labels = ["MVP", "FinnGen", "UK Biobank", "FinnGen and\nUK Biobank", "AAAgen (includes\nMVP and UK Biobank)"]
ax = mm_axes(fig, 108, BOT, 55, H2)
style_axes(ax)
ax.axvline(1, color=PAL["ink2"], lw=0.4, zorder=1)
for i, c in enumerate(order):
    r = T.loc[c]
    y = len(order) - 1 - i
    col = C_IND if bool(r.independent_of_mvp) else C_DEP
    ax.plot([r.lo95, r.hi95], [y, y], color=col, lw=1.0, solid_capstyle="butt", zorder=2)
    mk = "D" if c == "FinnGen + UK Biobank" else "s"
    ax.scatter([r.or_G], [y], marker=mk, s=16 if mk == "D" else 12, color=col, lw=0, zorder=3)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(labels[::-1], fontsize=6)
ax.set_ylim(-0.6, len(order) - 0.4)
ax.set_xlabel("Odds ratio per G allele")
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "D", dx_mm=-33)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
