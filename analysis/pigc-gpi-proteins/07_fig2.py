"""Figure 2: the target signals colocalize with PIGC QTLs more than with QTLs of the neighboring genes, and the
haplotype raises alpha2delta-1 and lowers alpha2delta-3 in other cohorts. Reads results/ only; writes
figures/fig2.{pdf,png} and the site copy."""
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))

import pandas as pd  # noqa: E402

from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site/assets/figures/pigc-gpi-proteins"
Z = 1.959964

fig = new_figure(height_mm=62)

# ---- A: CLPP of each target set with PIGC, C1orf105, and SUCO QTLs ----------------------------------------------------
cl = pd.read_csv(RES / "ot_clpp.tsv", sep="\t")
w = cl.pivot_table(index="protein", columns="qtl_gene", values="max_clpp").sort_values("PIGC", ascending=False)
ax = mm_axes(fig, 16, 12, 50, 44)
style_axes(ax)
STY = [("PIGC", PAL["blue"], "o", 5), ("C1orf105", PAL["mid"], "s", 4), ("SUCO", PAL["wheat"], "D", 3)]
for k, p in enumerate(w.index):
    y = len(w) - 1 - k
    ax.axhline(y, color=PAL["faint"], lw=0.5, zorder=0)
    for g, c, mk, zo in STY:
        ax.scatter([w.loc[p, g]], [y], s=12, color=c, marker=mk, lw=0, zorder=zo)
ax.set_yticks(range(len(w)))
ax.set_yticklabels(list(w.index[::-1]), fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.02, 0.6)
ax.set_ylim(-0.6, len(w) + 1.2)
ax.set_xlabel("Best CLPP with QTL")
for j, (g, c, mk, _) in enumerate(STY):
    ax.scatter([0.03 + 0.19 * j], [len(w) + 0.5], s=12, color=c, marker=mk, lw=0)
    ax.text(0.05 + 0.19 * j, len(w) + 0.5, gene(g), va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-14)

# ---- B: alpha2delta-1 and alpha2delta-3 in other cohorts, beta per rs1063412-A --------------------------------------
a2 = pd.read_csv(RES / "a2d_rows.tsv", sep="\t")
ca = pd.read_csv(RES / "catalog_a2d.tsv", sep="\t")
rows = []
for _, r in a2[a2.protein == "CACNA2D1"].iterrows():
    rows.append((f"{r.study.split(', ')[1]}, {r.n:,}", r.beta, r.beta - Z * r.se, r.beta + Z * r.se, "d1"))
for _, r in a2[a2.protein == "CACNA2D3"].iterrows():
    rows.append((f"AGES-Reykjavik, {r.n:,}", r.beta, r.beta - Z * r.se, r.beta + Z * r.se, "d3"))
# catalog rows whose lead is rs1063412 or in r2 1.0 with it on the same haplotype (rs2269615-T, see numbers.json)
for author, label in [("Pietzner M", "Fenland"), ("Sun BB", "INTERVAL")]:
    r = ca[ca["FIRST AUTHOR"] == author].iloc[0]
    lo, hi = sorted(abs(float(x)) for x in re.findall(r"\d+\.\d+", r["95% CI (TEXT)"]))
    sign = -1 if "decrease" in r["95% CI (TEXT)"] else 1
    n = r["INITIAL SAMPLE SIZE"].split(" ")[0]
    rows.append((f"{label}, {n}", sign * float(r["OR or BETA"]), sign * hi, sign * lo, "d3"))
ax = mm_axes(fig, 108, 12, 58, 44)
style_axes(ax)
for k, (lab, b, lo, hi, grp) in enumerate(rows):
    y = len(rows) - 1 - k + (0.6 if grp == "d1" else 0)
    c = PAL["violet"] if grp == "d1" else PAL["magenta"]
    ax.plot([min(lo, hi), max(lo, hi)], [y, y], color=c, lw=1.0, zorder=3)
    ax.scatter([b], [y], s=12, color=c, lw=0, zorder=4)
    ax.text(-0.33, y, lab, ha="right", va="center", fontsize=5.5)
ax.axvline(0, color=PAL["mid2"], lw=0.6, zorder=1)
ax.set_xlim(-0.3, 0.65)
ax.set_ylim(-0.7, len(rows) + 1.0)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Beta per rs1063412-A allele")
ax.text(-0.33, len(rows) + 0.4, "α2δ-1 (mass spectrometry)", ha="right", va="center", fontsize=6)
ax.text(-0.33, 2.8, "α2δ-3 (SomaScan)", ha="right", va="center", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-30)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
