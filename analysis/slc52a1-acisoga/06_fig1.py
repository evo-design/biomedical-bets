"""Figure 1: the 17p13.2 acisoga signal is a non-coding SLC52A1 expression signal in the gut.
Reads results/ only; writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/slc52a1-acisoga/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, SEQ_BLUE, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
loc = pd.read_csv(RES / "locus.tsv", sep="\t")
mk = pd.read_csv(RES / "marker_rows.tsv", sep="\t").set_index("rsid")
genes = pd.read_csv(RES / "locus_genes.tsv", sep="\t")
clpp = pd.read_csv(RES / "coloc_matrix_clpp.tsv", sep="\t")
part = pd.read_csv(RES / "slc52a1_partners.tsv", sep="\t")
co = json.load(open(RES / "coloc_summary.json"))
CL, CV, CE = PAL["magenta"], PAL["violet"], PAL["blue"]
POS = {"rs10445262": 5039881, "rs2304445": 5033603}
X0, X1 = 4.9395, 5.065

fig = new_figure(124)
# ---------------------------------------------------------------- A: locus tracks
w = 70
axT = mm_axes(fig, 14, 97, w, 20)
axE = mm_axes(fig, 14, 75, w, 20)
axG = mm_axes(fig, 14, 62, w, 12)
for ax, col, ylab, c in ((axT, "aci_p", "Acisoga\n\u2212log$_{10}$ P", PAL["mid"]),
                         (axE, "eqtl_p", f"{gene('SLC52A1')} eQTL\n\u2212log$_{{10}}$ P", PAL["mid"])):
    style_axes(ax)
    d = loc.dropna(subset=[col])
    d = d[(d.pos / 1e6 >= X0) & (d.pos / 1e6 <= X1)]
    ax.scatter(d.pos / 1e6, -np.log10(d[col]), s=3, color=c, lw=0, zorder=1)
    for rs, cc in (("rs10445262", CL), ("rs2304445", CV)):
        r = d[d.pos == POS[rs]]
        ax.scatter(r.pos / 1e6, -np.log10(r[col]), s=16, color=cc, lw=0.5, edgecolor="white", zorder=3)
    ax.set_xlim(X0, X1)
    ax.set_ylabel(ylab, fontsize=6)
    ax.set_xticklabels([])
axT.set_ylim(0, 18.5)
axE.set_ylim(0, 9.5)
r = loc[loc.pos == POS["rs10445262"]].iloc[0]
axT.text(POS["rs10445262"] / 1e6 + 0.002, -np.log10(r.aci_p) + 0.3, "rs10445262", fontsize=6, va="bottom")
r2 = loc[loc.pos == POS["rs2304445"]].iloc[0]
axT.text(POS["rs2304445"] / 1e6 - 0.002, -np.log10(r2.aci_p) + 0.6, "rs2304445\n(V296M)", fontsize=6, va="bottom",
         ha="right")
axG.set_xlim(X0, X1)
axG.set_ylim(-1.7, 1.9)
for s in ("left", "right", "top"):
    axG.spines[s].set_visible(False)
axG.set_yticks([])
g = genes[(genes.end / 1e6 > X0 + 0.002) & (genes.start / 1e6 < X1)].sort_values("start").reset_index(drop=True)
MB_PER_CHAR = (X1 - X0) / w * 1.05  # about 1 mm per 5 pt character
row_end = [-1.0, -1.0, -1.0]
ROWS = [1.0, -0.15, -1.3]
for i, rr in g.iterrows():
    s, e = max(rr.start / 1e6, X0), min(rr.end / 1e6, X1)
    half = len(rr.gene) * MB_PER_CHAR / 2
    lo, hi = min(s, (s + e) / 2 - half), max(e, (s + e) / 2 + half)
    k = next(j for j in range(3) if row_end[j] < lo)
    row_end[k] = hi + 0.002
    y = ROWS[k]
    fc = CE if rr.gene == "SLC52A1" else PAL["mid2"]
    axG.add_patch(Rectangle((s, y - 0.18), e - s, 0.36, color=fc, lw=0))
    axG.text((s + e) / 2, y + 0.25, rr.gene, fontsize=5, ha="center", va="bottom", style="italic")
axG.set_xlabel("Chromosome 17 position (Mb, GRCh38)")
panel_letter(fig, axT, "A", dx_mm=-12)

# ---------------------------------------------------------------- B: z against z
axB = mm_axes(fig, 102, 70, 30, 47)
style_axes(axB)
d = loc.dropna(subset=["eqtl_p"])
ze, za = d.eqtl_beta / d.eqtl_se, d.aci_beta / d.aci_se
axB.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
axB.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
axB.scatter(ze, za, s=3, color=PAL["mid"], lw=0, zorder=1)
for rs, cc in (("rs10445262", CL), ("rs2304445", CV)):
    m = d.pos == POS[rs]
    axB.scatter(ze[m], za[m], s=16, color=cc, lw=0.5, edgecolor="white", zorder=3)
axB.set_xlabel(f"{gene('SLC52A1')} eQTL z, colon")
axB.set_ylabel("Acisoga z, CLSA")
axB.set_xlim(-7, 7)
axB.set_ylim(-9.5, 9.5)
panel_letter(fig, axB, "B", dx_mm=-9)

# ---------------------------------------------------------------- C: non-coding lead against the missense variant
axC = mm_axes(fig, 145, 70, 25, 47)
style_axes(axC)
labs = ["Acisoga", "N-acetyl-\nisoputreanine", f"{gene('SLC52A1')}\nin colon"]
cols = ["aci_p", "nai_p", "eqtl_p"]
for k, (rs, cc) in enumerate((("rs10445262", CL), ("rs2304445", CV))):
    vals = [-np.log10(mk.loc[rs, c]) for c in cols]
    axC.barh(np.arange(3) + (k - 0.5) * 0.36, vals, height=0.34, color=cc, lw=0, label=rs)
axC.set_yticks(range(3), labs)
axC.set_ylim(2.6, -0.6)
axC.set_xlabel("\u2212log$_{10}$ P")
axC.legend(loc="lower right", fontsize=5.5, borderaxespad=0.0)
panel_letter(fig, axC, "C", dx_mm=-20)

# ---------------------------------------------------------------- D: CLPP heatmap
order_genes = [c for c in clpp.columns if c not in ("id", "study", "trait", "lead")]  # SLC52A1, then CLPP >= 0.05
names = {"GCST90245097": "Acisoga, Surendran", "GCST90199962": "Acisoga, CLSA", "GCST90139482": "Acisoga, METSIM",
         "GCST90245554": "N-acetylisoputreanine, Surendran", "GCST90200195": "N-acetylisoputreanine, CLSA",
         "GCST90103083": "N-acetylisoputreanine, Hysi", "GCST90139526": "N-acetylisoputreanine, METSIM"}
ROW_ORDER = ["Acisoga, Surendran", "Acisoga, CLSA", "Acisoga, METSIM", "Acisoga, Shin, signal 1", "Acisoga, Shin, signal 2",
             "N-acetylisoputreanine, Surendran", "N-acetylisoputreanine, CLSA", "N-acetylisoputreanine, Hysi",
             "N-acetylisoputreanine, METSIM"]
# The Shin 2014 study reports acisoga as X-03056 (N-[3-(2-oxopyrrolidin-1-yl)propyl]acetamide) and has two credible sets.
clpp["rowlab"] = [("Acisoga, Shin, signal " + ("1" if r.lead == "17_5027076_G_C" else "2")) if r.study == "GCST90243619"
                  else names[r.study] for r in clpp.itertuples()]
assert sorted(clpp.rowlab) == sorted(ROW_ORDER), list(clpp.rowlab)
clpp = clpp.set_index("rowlab").loc[ROW_ORDER].reset_index()
rowlab = ROW_ORDER
M = clpp[order_genes].values.astype(float)
axD = mm_axes(fig, 44, 14, 62, 38)
cmap = LinearSegmentedColormap.from_list("seq", ["#ffffff", SEQ_BLUE[1], SEQ_BLUE[2]])
axD.pcolormesh(np.arange(-0.5, len(order_genes)), np.arange(-0.5, len(rowlab)), np.nan_to_num(M, nan=0.0), cmap=cmap,
               vmin=0, vmax=1, edgecolors="white", linewidth=1.0)
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if not np.isnan(M[i, j]):
            axD.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=4.8)
axD.set_xlim(-0.5, len(order_genes) - 0.5)
axD.set_ylim(len(rowlab) - 0.5, -0.5)
def glabel(x):
    if x.startswith("ENSG"):
        return "lncRNA"  # ENSG00000234203, inside CAMTA2 (named in the caption)
    return "-".join(gene(part) for part in x.split("-"))  # keeps the hyphen of KIF1C-AS1 out of math mode


axD.set_xticks(range(len(order_genes)), [glabel(x) for x in order_genes], rotation=45, ha="right",
               rotation_mode="anchor")
axD.set_yticks(range(len(rowlab)), rowlab)
axD.tick_params(length=0)
for s in axD.spines.values():
    s.set_visible(False)
panel_letter(fig, axD, "D", dx_mm=-42)

# ---------------------------------------------------------------- E: SLC52A1 colocalizations of the largest acisoga set
main = clpp.id[clpp.study == "GCST90245097"].iloc[0]
p = part[part.metab_locus == main].copy()
nice = {"gtex_v10_ge_colon_transverse": "Transverse colon",
        "ibdverse_ge_enterocyte_top_villus": "Top-villus enterocytes", "ibdverse_ge_ileum_goblet_muc2___bcas1__": "Ileal goblet cells",
        "ibdverse_ge_colonocyte_caecam7__krt20__ifi27_": "Colonocytes", "gtex_v10_ge_small_intestine": "Small intestine",
        "ibdverse_ge_colonocyte_progenitor_olmf4__ki67_": "Colonocyte progenitors"}
p["nice"] = [next((v for k, v in nice.items() if lab.startswith(k)), None) for lab in p.label]
p = p.dropna(subset=["nice"]).sort_values("h4", ascending=False).drop_duplicates("nice").head(6)
p = p.sort_values(["clpp"], ascending=False).reset_index(drop=True)
axF = mm_axes(fig, 142, 14, 27, 34)
style_axes(axF)
y = np.arange(len(p))
axF.scatter(p.h4, y - 0.12, s=12, color=CE, lw=0, label="H4", zorder=3)
axF.scatter(p.clpp, y + 0.12, s=12, marker="D", color=PAL["dusty"], lw=0, label="CLPP", zorder=3)
axF.set_yticks(y, p.nice)
axF.set_ylim(len(p) - 0.4, -0.6)
axF.set_xlim(0, 1.05)
axF.set_xlabel("Colocalization with acisoga")
axF.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=5.5, borderaxespad=0.3, handletextpad=0.1,
           columnspacing=1.0)
panel_letter(fig, axF, "E", dx_mm=-31, dy_mm=5.5)

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "slc52a1-acisoga"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(out / "fig1.png", site / "fig1.png")
