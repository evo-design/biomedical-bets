"""Step 5: Figure 1 (reads only results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import matplotlib.patches as mpatches  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import COLOC_LEAD, FIG, HERE, RES, SITE  # noqa: E402
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
Z = 1.959964
C_LEAD, C_MAIN, C_PART, C_OTHER = PAL["magenta"], PAL["blue"], PAL["ink2"], PAL["mid"]
MINUS = "\u2212"

ins = pd.read_csv(RES / "wald.tsv", sep="\t")
nm = pd.read_csv(RES / "coloc_named.tsv", sep="\t").set_index("label")
pl = pd.read_csv(RES / "platforms.tsv", sep="\t")
fg = pd.read_csv(RES / "finngen_chd_15q25.tsv.gz", sep="\t", dtype=str)   # written by 02_lookups.py
fg["pos"] = fg["pos"].astype(int)
fg["mlogp"] = fg["mlogp"].astype(float)
annot = json.load(open(RES / "locus_annotation.json"))
genes = {g: annot["genes_grch38"][g] for g in ("ADAMTS7", "MORF4L1", "CTSH", "RASGRF1")}
MAIN = [1, 2, 3, 4]


def kind(row):
    if row["variantId"] == COLOC_LEAD:
        return "lead"
    if row["rank"] in MAIN:
        return "main"
    if row["rsid_1000g"] == "rs79123103":
        return "part"
    return "other"


COL = {"lead": C_LEAD, "main": C_MAIN, "part": C_PART, "other": C_OTHER}
ins["kind"] = ins.apply(kind, axis=1)
fig = new_figure(height_mm=118)

# ------------------------------------------------------------------ A: the locus
X0, X1 = 78.74, 78.99
ax = mm_axes(fig, 14, 92, 74, 22)
style_axes(ax)
w = fg[(fg["pos"] / 1e6 >= X0) & (fg["pos"] / 1e6 <= X1)]
ax.scatter(w["pos"] / 1e6, w["mlogp"], s=1.2, color=PAL["mid"], lw=0, rasterized=True)
for v, lab in (("15_78774311_A_G", "CHD signal 1"), ("15_78849817_G_C", "CHD signal 2")):
    p = int(v.split("_")[1])
    y = float(w.loc[w["pos"] == p, "mlogp"].max())
    ax.scatter([p / 1e6], [y], s=14, marker="D", color=PAL["ink"], lw=0, zorder=3)
    ax.text(p / 1e6 + 0.004, y + 1.0, lab, fontsize=6, ha="left", va="bottom")
ax.set_xlim(X0, X1)
ax.set_ylim(0, 36)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylabel("Coronary disease\n" + MINUS + "log" + "$_{10}$" + " P (FinnGen)")
panel_letter(fig, ax, "A", dx_mm=-12)

ax2 = mm_axes(fig, 14, 66, 74, 23)
style_axes(ax2)
ax2.axhline(0, color=PAL["ink2"], lw=0.5)
lw = ins[(ins["pos"] / 1e6 >= X0) & (ins["pos"] / 1e6 <= X1)]
for _, x in lw.sort_values("kind").iterrows():
    p = x["pos"] / 1e6
    col = COL[x["kind"]]
    ax2.plot([p, p], [0, x["b_olink"]], color=col, lw=0.9, zorder=2)
    ax2.scatter([p], [x["b_olink"]], s=13, marker="s" if x["kind"] == "part" else "o", color=col, lw=0, zorder=3)
ax2.text(78.8539 - 0.004, N["olink"]["coloc_lead"]["beta"] - 0.12, "rs7165139", fontsize=6, ha="right", va="top")
ax2.set_xlim(X0, X1)
ax2.set_ylim(-1.5, 1.6)
ax2.set_yticks([-1, 0, 1])
ax2.set_yticklabels([MINUS + "1", "0", "1"])
ax2.set_xticks([])
ax2.spines["bottom"].set_visible(False)
ax2.set_ylabel("CTSH pQTL\n(SD per allele)")
gx = mm_axes(fig, 14, 56, 74, 8)
gx.set_xlim(X0, X1)
gx.set_ylim(0, 1)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
for i, (g, d) in enumerate(genes.items()):
    a, b = max(d["start"] / 1e6, X0), min(d["end"] / 1e6, X1)
    yb = 0.62 if i % 2 == 0 else 0.5
    gx.add_patch(mpatches.Rectangle((a, yb), b - a, 0.25, color=PAL["light"], lw=0))
    gx.text((a + b) / 2, 0.22, gene(g), ha="center", va="center", fontsize=6)
gx.set_xticks([78.8, 78.9])
gx.set_xticklabels(["78.8", "78.9"])
gx.set_xlabel("Chromosome 15 position (Mb, GRCh38)", labelpad=1)

# ------------------------------------------------------------------ B and C: per-allele effects, CTSH-raising allele
def mr_panel(ax, c, ylim, yticks, title):
    style_axes(ax)
    t0 = N["instruments"]["rs7165139"][c]["wald"]
    iv = N["ivw"][c]["ivw"]
    xs = np.array([0, 1.5])
    ax.plot(xs, t0 * xs, color=C_LEAD, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.plot(xs, iv * xs, color=C_MAIN, lw=0.6, ls=(0, (1, 1.5)), zorder=1)
    ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=0)
    sub = ins[ins["kind"].isin(["lead", "main", "part"]) & ins[f"{c}_beta"].notna()]
    for _, x in sub.iterrows():
        s = np.sign(x["b_olink"])
        bx, by = s * x["b_olink"], s * x[f"{c}_beta"]
        col = COL[x["kind"]]
        ax.plot([bx - Z * x["se_olink"], bx + Z * x["se_olink"]], [by, by], color=col, lw=0.7)
        ax.plot([bx, bx], [by - Z * x[f"{c}_se"], by + Z * x[f"{c}_se"]], color=col, lw=0.7)
        mk = "o" if x["kind"] != "part" else "s"
        ax.scatter([bx], [by], s=14, marker=mk, color=col, lw=0, zorder=3)
    ax.set_xlim(0, 1.5)
    ax.set_xticks([0, 0.5, 1, 1.5])
    ax.set_xticklabels(["0", "0.5", "1", "1.5"])
    ax.set_ylim(*ylim)
    ax.set_yticks(yticks)
    ax.set_yticklabels([(MINUS + f"{abs(t):g}") if t < 0 else f"{t:g}" for t in yticks])
    ax.set_xlabel("Rise in plasma CTSH (SD per allele)")
    ax.set_title(title, fontsize=7, pad=3)


ax = mm_axes(fig, 112, 66, 52, 46)
mr_panel(ax, "fg", (-0.06, 0.23), [0, 0.1, 0.2], "FinnGen, coronary heart disease")
ax.set_ylabel("Coronary log odds per allele")
ax.scatter([], [], s=14, marker="o", color=C_LEAD, label="rs7165139 (shared with CHD signal 2)")
ax.scatter([], [], s=14, marker="o", color=C_MAIN, label="Main CTSH pQTL signals")
ax.scatter([], [], s=14, marker="s", color=C_PART, label=f"rs79123103 (r\u00b2 {N['ld']['coloc_vs_rs79123103']:.2f} with rs7165139)")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), handletextpad=0.2)
panel_letter(fig, ax, "B", dx_mm=-12)

ax = mm_axes(fig, 14, 10, 44, 28)
mr_panel(ax, "pk", (-0.1, 0.16), [-0.1, 0, 0.1], "Pan-UK Biobank, coronary atherosclerosis")
ax.set_ylabel("Log odds per allele")
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: colocalization of CHD signal 2
ax = mm_axes(fig, 98, 10, 22, 28)
style_axes(ax)
# cell type of the top colocalizing study for the "any tissue" rows, read from its biosample (fails on a new one)
CELL = {"CL_0002677": "T cells", "EFO_0005292": "LCLs"}
rows = [("CTSH pQTL, plasma (Olink, UKB-PPP)", "CTSH protein, plasma", C_LEAD),
        ("MORF4L1 eQTL, any tissue", gene("MORF4L1") + " RNA, " + CELL[nm.loc["MORF4L1 eQTL, any tissue", "biosampleId"]],
         PAL["ink2"]),
        ("ADAMTS7 eQTL, any tissue", gene("ADAMTS7") + " RNA, " + CELL[nm.loc["ADAMTS7 eQTL, any tissue", "biosampleId"]],
         PAL["ink2"]),
        ("ADAMTS7 eQTL, aorta (GTEx v10)", gene("ADAMTS7") + " RNA, aorta", PAL["ink2"]),
        ("CTSH eQTL, macrophages", gene("CTSH") + " RNA, macrophages", PAL["ink2"])]
for i, (k, lab, col) in enumerate(rows):
    y = len(rows) - 1 - i
    x = nm.loc[k]
    ax.barh(y, x["h4"], height=0.6, color=col if col == C_LEAD else PAL["mid"], lw=0)
    arrow = "\u2191" if x["sign"] > 0 else "\u2193"
    ax.text(x["h4"] + 0.03, y, arrow, fontsize=6, va="center", ha="left")
ax.axvline(0.8, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[1] for r in rows][::-1])
ax.set_xlim(0, 1.15)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Colocalization H4")
panel_letter(fig, ax, "D", dx_mm=-31)

# ------------------------------------------------------------------ E: Olink against SomaScan
ax = mm_axes(fig, 141, 10, 28, 28)
style_axes(ax)
ax.plot([-1.5, 1.5], [-1.5, 1.5], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
for _, x in pl.iterrows():
    k = ins.loc[ins["variantId"] == x["variantId"], "kind"].item()
    col = COL[k]
    ax.plot([x["b_olink"], x["b_olink"]], [x["soma_beta"] - Z * x["soma_se"], x["soma_beta"] + Z * x["soma_se"]],
            color=col, lw=0.7)
    ax.scatter([x["b_olink"]], [x["soma_beta"]], s=14, marker="s" if k == "part" else "o", color=col, lw=0, zorder=3)
ax.set_xlim(-1.5, 1.5)
ax.set_ylim(-1.5, 1.5)
ticks = [-1, 0, 1]
lab = [MINUS + "1", "0", "1"]
ax.set_xticks(ticks)
ax.set_xticklabels(lab)
ax.set_yticks(ticks)
ax.set_yticklabels(lab)
ax.set_xlabel("Olink (SD per allele)")
ax.set_ylabel("SomaScan (SD per allele)")
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
