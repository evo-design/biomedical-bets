"""Figure 2: at chromosome 22 the 6-bromotryptophan signal is shared with FOXRED2 expression, and the two variants do
not shift kidney function. Reads results/ and numbers.json only."""
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

RES = HERE / "results"
num = json.load(open(HERE / "numbers.json"))
scat = pd.read_csv(RES / "scatter_blood.tsv", sep="\t")
co = pd.read_csv(RES / "coloc_all.tsv", sep="\t")
gt = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
mr = pd.read_csv(RES / "mr.tsv", sep="\t")
C_LEAD, C_ERO, C_BG = PAL["magenta"], PAL["blue"], PAL["mid"]
POS22 = 36507049


def minus(s):
    return s.replace("-", "\u2212")


fig = new_figure(96)

# ---------------------------------------------------------------- A: FOXRED2 in blood shares the 6-BrTrp variant
f = scat[scat.gene == "FOXRED2"]
ax = mm_axes(fig, 12, 58, 34, 33)
style_axes(ax)
ax.scatter(f.gwas_logp, f.eqtl_logp, s=2.5, color=C_BG, lw=0, rasterized=True)
r = f[f.pos == POS22]
ax.scatter(r.gwas_logp, r.eqtl_logp, s=14, color=C_LEAD, edgecolor=INK, lw=0.4, zorder=3)
ax.set_xlabel("6-BrTrp " + "\u2212log$_{10}$ P")
ax.set_ylabel(f"{gene('FOXRED2')} in blood " + "\u2212log$_{10}$ P")
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- B: colocalisation across 49 tissues, chromosome 22 genes
bx = mm_axes(fig, 76, 58, 92, 33)
style_axes(bx)
glist = ["FOXRED2", "TXN2", "EIF3D", "APOL1"]
s0 = co[co.gene == "FOXRED2"].copy()
s0["signal"] = s0.PP3 + s0.PP4
order = s0.sort_values(["PP4", "tissue"], ascending=[False, True]).tissue.tolist()
for j, gname in enumerate(glist):
    y0 = len(glist) - 1 - j
    s = co[co.gene == gname].set_index("tissue").reindex(order)
    xs = np.arange(len(order))
    pp3, pp4 = s.PP3.fillna(0), s.PP4.fillna(0)
    bx.bar(xs, pp3 * 0.8, bottom=y0, width=0.8, color=C_ERO, lw=0)
    bx.bar(xs, pp4 * 0.8, bottom=y0 + pp3 * 0.8, width=0.8, color=C_LEAD, lw=0)
    rest = np.where(s.PP4.isna(), 0, 1 - pp3 - pp4)
    bx.bar(xs, rest * 0.8, bottom=y0 + (pp3 + pp4) * 0.8, width=0.8, color=PAL["light"], lw=0)
    bx.text(-1.5, y0 + 0.4, gene(gname), ha="right", va="center", fontsize=6.5)
bx.set_xlim(-0.8, len(order) - 0.2)
bx.set_ylim(-0.05, len(glist) + 0.25)
bx.set_yticks([])
bx.set_xticks([])
bx.spines["left"].set_visible(False)
bx.set_xlabel("GTEx tissues (49), ordered by " + gene("FOXRED2") + " PP4")
handles = [Rectangle((0, 0), 1, 1, color=C_LEAD), Rectangle((0, 0), 1, 1, color=C_ERO),
           Rectangle((0, 0), 1, 1, color=PAL["light"])]
bx.legend(handles, ["PP4", "PP3", "PP0\u20132"], loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, fontsize=6)
panel_letter(fig, bx, "B", dx_mm=-16)

# ---------------------------------------------------------------- C: direction of the T allele on FOXRED2 expression
cx = mm_axes(fig, 18, 12, 28, 32)
style_axes(cx)
fx = gt[(gt.rsid == "rs146532334") & (gt.gene == "FOXRED2")].sort_values("nes")
rng = np.random.default_rng(1)
cx.scatter(rng.uniform(-0.25, 0.25, len(fx)), fx.nes, s=6, color=C_LEAD, edgecolor=INK, lw=0.3, zorder=3)
tx = gt[(gt.rsid == "rs146532334") & (gt.gene == "TXN2")]
cx.scatter(1 + rng.uniform(-0.25, 0.25, len(tx)), tx.nes, s=6, color=C_BG, edgecolor=INK, lw=0.3, zorder=3)
cx.axhline(0, color=INK, lw=0.5)
cx.set_xticks([0, 1])
cx.set_xticklabels([gene("FOXRED2"), gene("TXN2")])
cx.set_xlim(-0.6, 1.6)
cx.set_ylabel("T allele effect (NES)")
yt = cx.get_yticks()
cx.set_yticks(yt)
cx.set_yticklabels([minus(f"{t:g}") for t in yt])
panel_letter(fig, cx, "C", dx_mm=-14)

# ---------------------------------------------------------------- D: Mendelian randomisation on kidney function
lab = {"rs146532334": f"{gene('FOXRED2')} variant", "rs117463339": f"{gene('TXNDC16')} A180G", "IVW": "combined"}
dx1 = mm_axes(fig, 98, 12, 28, 32)
dx2 = mm_axes(fig, 146, 12, 21, 32)
for axd, outc, transform, xlabel in ((dx1, ["eGFRcrea", "eGFRcys"], "pct", "eGFR change per SD (%)"),
                                     (dx2, ["CKD_FinnGen"], "or", "CKD odds ratio per SD")):
    style_axes(axd)
    y = 0
    yt, yl = [], []
    for o in outc:
        for inst in ("rs146532334", "rs117463339", "IVW"):
            m = mr[(mr.outcome == o) & (mr.instrument == inst)].iloc[0]
            if transform == "pct":
                est, lo, hi = (100 * (math.exp(v) - 1) for v in (m.wald, m.wald_lo, m.wald_hi))
            else:
                est, lo, hi = (math.exp(v) for v in (m.wald, m.wald_lo, m.wald_hi))
            col = C_LEAD if inst == "IVW" else C_BG
            axd.plot([lo, hi], [y, y], color=INK if inst == "IVW" else PAL["ink2"], lw=0.7)
            axd.scatter([est], [y], s=12 if inst == "IVW" else 8, color=col, edgecolor=INK, lw=0.4, zorder=3,
                        marker="D" if inst == "IVW" else "o")
            yt.append(y)
            yl.append(lab[inst] + ("" if len(outc) == 1 else (", creatinine" if o == "eGFRcrea" else ", cystatin C")))
            y -= 1
        y -= 0.6
    axd.axvline(0 if transform == "pct" else 1, color=INK, lw=0.5, ls=(0, (2, 2)))
    axd.set_yticks(yt)
    axd.set_yticklabels(yl)
    axd.set_xlabel(xlabel)
    xt = axd.get_xticks()
    axd.set_xticks(xt)
    axd.set_xticklabels([minus(f"{t:g}") for t in xt])
    if transform == "or":
        axd.set_xscale("log")
        axd.set_xticks([0.8, 1.0, 1.25])
        axd.set_xticklabels(["0.8", "1", "1.25"])
        axd.minorticks_off()
panel_letter(fig, dx1, "D", dx_mm=-42)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "bromotryptophan-txndc16"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
