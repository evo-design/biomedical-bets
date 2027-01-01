"""Figure 1: at chromosome 14 the 6-bromotryptophan signal sits on a TXNDC16 missense variant, and the ERO1A expression
signal is a different variant. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from matplotlib.patches import FancyArrow, Rectangle  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RES = HERE / "results"
num = json.load(open(HERE / "numbers.json"))
L, C = num["lookup"], num["coloc"]
genes = pd.read_csv(RES / "genes_window.tsv", sep="\t")
scat = pd.read_csv(RES / "scatter_blood.tsv", sep="\t")
co = pd.read_csv(RES / "coloc_all.tsv", sep="\t")
lk = pd.read_csv(RES / "lookups.tsv", sep="\t")
cond = pd.read_csv(RES / "conditional.tsv", sep="\t")

POS = {"lead": 52514946, "proxy": 52634212, "deletion": 52648632, "eqtl": C["blood_ERO1A_lead_pos"]}
C_LEAD, C_ERO, C_EQTL, C_BG = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
X0, X1 = 52.41, 52.71   # Mb shown in A


def minus(s):
    return s.replace("-", "\u2212")


fig = new_figure(112)

# ---------------------------------------------------------------- A: locus schematic
ax = mm_axes(fig, 6, 66, 52, 40)
ax.set_xlim(X0, X1)
ax.set_ylim(0, 10)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=0.5)
g14 = genes[(genes.chrom == 14) & (genes.end / 1e6 > X0) & (genes.start / 1e6 < X1)]
rows = {"TXNDC16": 4.2, "GPR137C": 3.0, "ERO1A": 4.2}
for g in g14.itertuples():
    if g.gene not in rows:
        continue
    y = rows[g.gene]
    s, e = max(g.start / 1e6, X0), min(g.end / 1e6, X1)
    fc = PAL["violet_light"] if g.gene in ("TXNDC16", "ERO1A") else PAL["light"]
    ax.add_patch(Rectangle((s, y - 0.45), e - s, 0.9, fc=fc, ec=INK, lw=0.5))
    # strand arrowhead at the 3' end
    if g.strand < 0 and g.start / 1e6 > X0:
        ax.add_patch(FancyArrow(s + 0.004, y, -0.004, 0, width=0.0, head_width=0.9, head_length=0.008, lw=0.5,
                                fc=INK, ec=INK, length_includes_head=True))
    elif g.strand > 0 and g.end / 1e6 < X1:
        ax.add_patch(FancyArrow(e - 0.004, y, 0.004, 0, width=0.0, head_width=0.9, head_length=0.008, lw=0.5,
                                fc=INK, ec=INK, length_includes_head=True))
    ax.text((s + e) / 2, y - 1.15, gene(g.gene), ha="center", va="top", fontsize=6)
marks = [("lead", C_LEAD, "A180G", "center"), ("proxy", C_ERO, "proxy", "right"),
         ("deletion", C_ERO, "deletion", "left"), ("eqtl", C_EQTL, "eQTL lead", "center")]
ylab = {"lead": 8.4, "proxy": 8.4, "deletion": 8.4, "eqtl": 6.6}
for k, col, lab, ha in marks:
    x = POS[k] / 1e6
    ax.plot([x, x], [4.9, ylab[k] - 0.6], color=col, lw=1.0)
    ax.plot([x], [ylab[k] - 0.6], marker="v", ms=3.2, color=col, mec="none")
    dxl = {"right": 0.004, "left": -0.004, "center": 0}[ha]
    ax.text(x + dxl, ylab[k], lab, ha=ha, va="bottom", fontsize=6)
ax.plot([X0 + 0.01, X0 + 0.11], [0.6, 0.6], color=INK, lw=0.6)
ax.text(X0 + 0.06, 0.9, "100 kb", ha="center", va="bottom", fontsize=6)

# ---------------------------------------------------------------- B: regional association, 6-BrTrp and ERO1A in blood
e = scat[scat.gene == "ERO1A"].sort_values("pos")
bx1 = mm_axes(fig, 72, 88, 52, 19)
bx2 = mm_axes(fig, 72, 66, 52, 19)
for axb, col, ylabel in ((bx1, "gwas_logp", "6-BrTrp\n" + "\u2212log$_{10}$ P"),
                         (bx2, "eqtl_logp", f"{gene('ERO1A')} in blood\n" + "\u2212log$_{10}$ P")):
    style_axes(axb)
    axb.scatter(e.pos / 1e6, e[col], s=2.5, color=C_BG, lw=0, rasterized=True, zorder=1)
    for k, c in (("lead", C_LEAD), ("proxy", C_ERO), ("deletion", C_ERO), ("eqtl", C_EQTL)):
        r = e[e.pos == POS[k]]
        if len(r):
            axb.scatter(r.pos / 1e6, r[col], s=12, color=c, lw=0.4, edgecolor=INK, zorder=3)
    axb.set_xlim(52.26, 52.77)
    axb.set_ylabel(ylabel, fontsize=6.5)
bx1.set_xticklabels([])
bx2.set_xlabel("Chromosome 14 position (Mb)")
panel_letter(fig, bx1, "B", dx_mm=-11)

# ---------------------------------------------------------------- C: the two signals do not share a variant
cx = mm_axes(fig, 139, 66, 29, 40)
style_axes(cx)
cx.scatter(e.gwas_logp, e.eqtl_logp, s=2.5, color=C_BG, lw=0, rasterized=True)
for k, c in (("lead", C_LEAD), ("proxy", C_ERO), ("deletion", C_ERO), ("eqtl", C_EQTL)):
    r = e[e.pos == POS[k]]
    if len(r):
        cx.scatter(r.gwas_logp, r.eqtl_logp, s=12, color=c, lw=0.4, edgecolor=INK, zorder=3)
cx.set_xlabel("6-BrTrp " + "\u2212log$_{10}$ P")
cx.set_ylabel(f"{gene('ERO1A')} in blood " + "\u2212log$_{10}$ P")
panel_letter(fig, cx, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: colocalisation in 49 tissues
dx = mm_axes(fig, 16, 16, 92, 30)
style_axes(dx)
order = None
ypos = {"ERO1A": 1.0, "TXNDC16": 0.0}
for gname, y0 in ypos.items():
    s = co[co.gene == gname].copy()
    s["signal"] = s.PP3 + s.PP4
    if order is None:
        order = s.sort_values(["signal", "tissue"], ascending=[False, True]).tissue.tolist()
    s = s.set_index("tissue").reindex(order)
    xs = np.arange(len(order))
    dx.bar(xs, s.PP3 * 0.8, bottom=y0, width=0.8, color=C_ERO, lw=0)
    dx.bar(xs, s.PP4 * 0.8, bottom=y0 + s.PP3 * 0.8, width=0.8, color=C_LEAD, lw=0)
    dx.bar(xs, (1 - s.PP3 - s.PP4) * 0.8, bottom=y0 + (s.PP3 + s.PP4) * 0.8, width=0.8, color=PAL["light"], lw=0)
    dx.text(-1.2, y0 + 0.4, gene(gname), ha="right", va="center", fontsize=6.5)
dx.set_xlim(-0.8, len(order) - 0.2)
dx.set_ylim(-0.05, 1.85)
dx.set_yticks([])
dx.spines["left"].set_visible(False)
dx.set_xticks([])
dx.set_xlabel("GTEx tissues (49), ordered by the strength of the " + gene("ERO1A") + " expression signal", labelpad=22)
for t, lab in (("blood", "whole blood"), ("thyroid", "thyroid")):
    dx.text(order.index(t), -0.08, lab, rotation=90, ha="center", va="top", fontsize=5.5)
handles = [Rectangle((0, 0), 1, 1, color=C_LEAD), Rectangle((0, 0), 1, 1, color=C_ERO),
           Rectangle((0, 0), 1, 1, color=PAL["light"])]
dx.legend(handles, ["shared variant (PP4)", "distinct variants (PP3)", "no expression signal (PP0\u20132)"],
          loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, fontsize=6, columnspacing=1.0)
panel_letter(fig, dx, "D", dx_mm=-12)

# ---------------------------------------------------------------- E: lead vs ERO1A-side variants in three cohorts
ex = mm_axes(fig, 124, 12, 44, 38)
style_axes(ex)
cohorts = ["CLSA", "GCKD", "Knight ADRC"]
E = cond[cond.is_ensembl_r2].set_index("cohort")
for i, c in enumerate(cohorts):
    z = lk[lk.cohort == c].set_index("rsid").z
    ex.scatter([i - 0.18], [z["rs117463339"]], s=16, color=C_LEAD, edgecolor=INK, lw=0.4, zorder=3)
    ex.scatter([i + 0.18], [z["rs74520652"]], s=16, color=C_ERO, edgecolor=INK, lw=0.4, zorder=3)
    if "rs145600547" in z.index:
        ex.scatter([i + 0.36], [z["rs145600547"]], s=12, color=C_ERO, marker="s", edgecolor=INK, lw=0.4, zorder=3)
    ex.scatter([i - 0.18], [E.loc[c, "z_lead_given_proxy"]], s=16, facecolor="white", edgecolor=C_LEAD, lw=0.9, zorder=3)
    ex.scatter([i + 0.18], [E.loc[c, "z_proxy_given_lead"]], s=16, facecolor="white", edgecolor=C_ERO, lw=0.9, zorder=3)
ex.axhline(0, color=INK, lw=0.5)
ex.set_xticks(range(3))
ex.set_xticklabels(cohorts)
ex.set_xlim(-0.6, 2.6)
ex.set_ylabel("6-BrTrp z per minor allele")
ex.set_yticks([-20, -15, -10, -5, 0, 5])
ex.set_yticklabels([minus(str(t)) for t in [-20, -15, -10, -5, 0, 5]])
leg = [Line2D([], [], marker="o", ls="", color=C_LEAD, mec=INK, mew=0.4, ms=4, label="A180G"),
       Line2D([], [], marker="o", ls="", color=C_ERO, mec=INK, mew=0.4, ms=4, label="proxy"),
       Line2D([], [], marker="s", ls="", color=C_ERO, mec=INK, mew=0.4, ms=3.5, label="deletion"),
       Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=0.8, ms=4, label="conditional")]
ex.legend(handles=leg, loc="lower right", fontsize=6, ncol=2, columnspacing=0.8)
panel_letter(fig, ex, "E", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "bromotryptophan-txndc16"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
