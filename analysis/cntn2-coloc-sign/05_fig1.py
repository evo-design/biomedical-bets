"""Step 5: Figure 1 (reads only results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import pandas as pd  # noqa: E402
from common import FIG, HERE, LEAD1, LEAD6, LEAD8, RES, SITE  # noqa: E402
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
Z = 1.959964
MINUS = "\u2212"
C_COLOC, C_OTHER, C_COND = PAL["magenta"], PAL["blue"], PAL["ink2"]

w = pd.read_csv(RES / "wald.tsv", sep="\t").sort_values("rank_cis")
pr = pd.read_csv(RES / "sign_proteins.tsv", sep="\t")
COLOC = {LEAD6, LEAD8}
RSID = {LEAD1: "rs2071533"}   # the strongest lead is missing from the FinnGen file, which supplies the other rsIDs


def lab(x):
    rs = x["fg_rsid"] if isinstance(x["fg_rsid"], str) and x["fg_rsid"] else RSID[x["variantId"]]
    return f"{int(x['rank_cis'])}  {rs}"


def tick(v):
    return (MINUS + f"{abs(v):g}") if v < 0 else f"{v:g}"


fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: marginal and conditional pQTL effects
ax = mm_axes(fig, 26, 68, 92, 26)
style_axes(ax)
rows = [(LEAD6, N["leads"]["lead6"]), (LEAD8, N["leads"]["lead8"])]
for i, (v, d) in enumerate(rows):
    y = len(rows) - 1 - i
    bm, bc, se = d["b_marg"], d["b_cond"], d["se_marg"]
    ax.plot([bm - Z * se, bm + Z * se], [y + 0.12, y + 0.12], color=C_COLOC, lw=0.8)
    ax.scatter([bm], [y + 0.12], s=16, color=C_COLOC, lw=0, zorder=3)
    ax.scatter([bc], [y - 0.12], s=16, facecolor="white", edgecolor=C_COND, lw=0.8, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([lab(w[w["variantId"] == v].iloc[0]) for v, _ in rows][::-1])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.2, 0.1)
xt = [-0.2, -0.1, 0, 0.1]
ax.set_xticks(xt)
ax.set_xticklabels([tick(t) for t in xt])
ax.set_xlabel("Effect on plasma CNTN2 (SD per allele)")
ax.scatter([], [], s=16, color=C_COLOC, lw=0, label="Marginal (reported)")
ax.scatter([], [], s=16, facecolor="white", edgecolor=C_COND, lw=0.8, label="Conditional (fine-mapping)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
panel_letter(fig, ax, "A", dx_mm=-24)

# ------------------------------------------------------------------ B, C: Wald ratios per cis lead
def forest(ax, c, xlim, xt, xlabel):
    style_axes(ax)
    n = len(w)
    for i, (_, x) in enumerate(w.iterrows()):
        y = n - 1 - i
        if pd.isna(x[f"{c}_wald"]):
            ax.text(xlim[0] + 0.02 * (xlim[1] - xlim[0]), y, "not in file", fontsize=6, va="center", ha="left")
            continue
        col = C_COLOC if x["variantId"] in COLOC else C_OTHER
        ax.plot([x[f"{c}_wald_lo"], x[f"{c}_wald_hi"]], [y, y], color=col, lw=0.8)
        ax.scatter([x[f"{c}_wald"]], [y], s=13, color=col, lw=0, zorder=3)
    ax.axvline(0, color=PAL["ink2"], lw=0.5)
    ax.set_yticks(range(n))
    ax.set_yticklabels([lab(x) for _, x in w.iterrows()][::-1])
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(*xlim)
    ax.set_xticks(xt)
    ax.set_xticklabels([tick(t) for t in xt])
    ax.set_xlabel(xlabel)


ax = mm_axes(fig, 26, 15, 46, 38)
forest(ax, "fg", (-0.5, 0.5), [-0.4, 0, 0.4], "Hard CVD, FinnGen\n(log odds per SD CNTN2)")
panel_letter(fig, ax, "B", dx_mm=-24)
ax = mm_axes(fig, 100, 15, 30, 38)
forest(ax, "pk", (-0.5, 0.5), [-0.4, 0, 0.4], "Ischemic heart disease,\nPan-UK Biobank\n(log odds per SD CNTN2)")
ax.set_yticklabels([])
panel_letter(fig, ax, "C", dx_mm=-5)

# ------------------------------------------------------------------ D: reversed pairs per Olink assay
ax = mm_axes(fig, 145, 15, 24, 81)
style_axes(ax)
top = pr[pr["n_pairs"] >= 3].iloc[::-1]   # assays with fewer than three reversed pairs are pooled
rest = pr[pr["n_pairs"] < 3]


def assay_label(s):
    """Italic gene symbols of an assay (several for an assay of a protein complex); an assay ID stays upright."""
    g, _, oid = s.partition(" (")
    return "/".join(gene(x) for x in g.split("/")) + (f" ({oid}" if oid else "")


labels = [assay_label(s) for s in top["label"]]
vals = list(top["n_pairs"])
if len(rest):
    labels = [f"{len(rest)} others"] + labels
    vals = [int(rest["n_pairs"].sum())] + vals
cols = [PAL["mid"]] * len(vals)
for i, (v, s) in enumerate(zip(vals, labels)):
    ax.barh(i, v, height=0.65, color=C_COLOC if s == gene("CNTN2") else PAL["mid"], lw=0)
ax.set_yticks(range(len(vals)))
ax.set_yticklabels(labels)
ax.set_ylim(-0.6, len(vals) - 0.4)
ax.set_xlabel("Pairs with reversed sign")
panel_letter(fig, ax, "D", dx_mm=-17)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
