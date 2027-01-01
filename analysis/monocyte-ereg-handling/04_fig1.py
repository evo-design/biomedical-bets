"""Figure 1: EREG in processed human monocytes, resting human blood, and mouse monocytes.

Reads only numbers.json and results/*.tsv. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, Patch

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
HUM, MOU, GRAY = PAL["magenta"], PAL["blue"], PAL["mid"]
fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 3, 62, 50, 44)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
# blood tube
ax.plot([0.4, 0.4, 1.4, 1.4], [7.2, 3.0, 3.0, 7.2], color=INK, lw=0.6)
ax.fill_between([0.4, 1.4], 3.0, 5.6, color=PAL["magenta_light"], lw=0)
ax.text(0.9, 8.0, "Blood or\ntissue", ha="center", va="bottom", fontsize=6)
for y, lab in ((7.6, "Fixed at once"), (2.6, "Isolated, sorted,\nor digested")):
    ax.add_patch(FancyArrowPatch((1.7, 5.0), (3.6, y), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
    ax.text(3.8, y + 1.2, lab, ha="left", va="center", fontsize=6)
# fixed: human monocytes off
for k in range(3):
    ax.add_patch(Circle((4.3 + 0.9 * k, 7.0), 0.35, fc="white", ec=HUM, lw=0.8))
ax.text(7.2, 7.0, "Little", ha="left", va="center", fontsize=6)
# processed: human on, mouse off
for k in range(3):
    ax.add_patch(Circle((4.3 + 0.9 * k, 2.0), 0.35, fc=HUM, ec=HUM, lw=0.8))
    ax.add_patch(Circle((4.3 + 0.9 * k, 0.8), 0.35, fc="white", ec=MOU, lw=0.8))
ax.text(7.2, 2.0, "Human", ha="left", va="center", fontsize=6)
ax.text(7.2, 0.8, "Mouse", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-2)

# ------------------------------------------------------------------ B: sorted monocytes
ax = mm_axes(fig, 72, 64, 36, 40)
style_axes(ax)
S, H, I = N["sorted"]["EREG"], N["haemopedia"], N["immgen"]
rows = [("Monaco et al.", S["monaco_ntpm"], HUM), ("Haemopedia", S["haemopedia_rpkm"], HUM),
        ("Schmiedel et al.", S["schmiedel_tpm"], HUM), ("HPA blood atlas", S["hpa_blood_ntpm"], HUM),
        ("ImmGen, Ly6C low", I["ly6clo_blood_cpm"], MOU), ("ImmGen, Ly6C high", I["ly6chi_blood_cpm"], MOU),
        ("Haemopedia, blood", H["mouse_monopb_tpm"], MOU), ("Haemopedia, marrow", H["mouse_monobm_tpm"], MOU)]
FLOOR = 0.03
ys = np.arange(len(rows))[::-1].astype(float)
ys[4:] -= 0.6
for y, (lab, v, c) in zip(ys, rows):
    ax.barh(y, max(v, FLOOR), left=0, height=0.7, color=c, lw=0)
    ax.text(max(v, FLOOR) * 1.25, y, f"{v:.1f}" if v >= 10 else f"{v:g}", va="center", ha="left", fontsize=5.5)
ax.set_xscale("log")
ax.set_xlim(FLOOR, 3000)
ax.set_xticks([0.1, 1, 10, 100, 1000])
ax.set_xticklabels(["0.1", "1", "10", "100", "1,000"])
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(ys.min() - 0.6, ys.max() + 0.6)
ax.text(2800, ys[3], "Human", ha="right", va="center", fontsize=6)
ax.text(2800, ys[7], "Mouse", ha="right", va="center", fontsize=6)
ax.set_xlabel(f"{gene('EREG')} in sorted\nmonocytes (TPM or similar)")
panel_letter(fig, ax, "B", dx_mm=-27)

# ------------------------------------------------------------------ C: Monaco over HPA
ax = mm_axes(fig, 128, 64, 40, 40)
style_axes(ax)
mo = pd.read_csv(RES / "monaco_over_hpa.tsv", sep="\t", index_col=0)
ax.scatter(mo["rank"], mo.log2_ratio, s=1.2, c=GRAY, lw=0, rasterized=True)
lab = {"EREG": (HUM, (22, 8.9)), "IL1B": (PAL["violet"], (8, 10.6)), "CXCL8": (PAL["violet"], (2.2, 11.9)),
       "CD4": (INK, (600, 1.0)), "CD14": (INK, (2500, -1.9))}
for gname, (c, xy) in lab.items():
    x, y = mo.loc[gname, "rank"], mo.loc[gname, "log2_ratio"]
    ax.scatter([x], [y], s=12, fc=c, ec=INK, lw=0.3, zorder=3)
    ax.annotate(gene(gname), (x, y), xytext=xy, textcoords="data", fontsize=6, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
ax.set_xscale("log")
ax.set_xlim(0.8, 12000)
ax.set_xticks([1, 10, 100, 1000, 10000])
ax.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
ax.axhline(0, color=INK, lw=0.4, ls=(0, (2, 2)))
ax.set_xlabel(f"Rank of {N['monaco_over_hpa']['n_genes']:,} genes")
ax.set_ylabel("Monaco over HPA (log2)")
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: whole blood, observed over expected
ax = mm_axes(fig, 14, 12, 34, 38)
style_axes(ax, grid=True)
W = N["wholeblood"]
srcs = ["Monaco", "Schmiedel", "Haemopedia"]
for i, s in enumerate(srcs):
    ax.bar(i - 0.19, 100 * W["ereg_obs_exp"][s], width=0.36, color=HUM, lw=0)
    ax.bar(i + 0.19, 100 * W["cd4_obs_exp"][s], width=0.36, color="white", ec=INK, lw=0.6)
ax.set_yscale("log")
ax.set_ylim(1, 200)
ax.set_yticks([1, 10, 100])
ax.set_yticklabels(["1", "10", "100"])
ax.axhline(100, color=INK, lw=0.4, ls=(0, (2, 2)))
ax.set_xticks(range(len(srcs)))
ax.set_xticklabels(["Monaco", "Schmiedel", "Haemo-\npedia"], fontsize=5.5)
ax.set_ylabel("Whole blood, observed over\nexpected from sorted cells (%)")
ax.legend(handles=[Patch(fc=HUM, lw=0, label=gene("EREG")), Patch(fc="white", ec=INK, lw=0.6, label=gene("CD4"))],
          loc="upper left", bbox_to_anchor=(0.0, 1.05), ncol=2, columnspacing=0.8)
panel_letter(fig, ax, "D", dx_mm=-12)

# ------------------------------------------------------------------ E: single cells, human against mouse
ax = mm_axes(fig, 68, 12, 50, 38)
style_axes(ax, grid=True)
sc = N["sc"]
cats = [("Liver", sc["guilliams_monocyte"], HUM), ("Lung", sc["ts_lung_classical_monocyte"], HUM),
        ("Blood,\nOneK1K", sc["onek1k_cd14"], HUM), ("Blood,\nAIDA", sc["aida_cd14"], HUM),
        ("Lung", sc["tms10x_lung_classical_monocyte"], MOU), ("Marrow", sc["tms10x_marrow_monocyte"], MOU),
        ("Heart", sc["tmsss2_heart_monocyte"], MOU)]
xs = np.array([0, 1, 2, 3, 4.6, 5.6, 6.6])
for x, (lab_, v, c) in zip(xs, cats):
    ax.bar(x, v["pct"], width=0.7, color=c, lw=0)
    if v["pct"] < 2:
        ax.text(x, v["pct"] + 1.0, f"{v['pos']:,}/{v['n']:,}", ha="center", va="bottom", fontsize=5, rotation=90)
ax.set_xticks(xs)
ax.set_xticklabels([c[0] for c in cats], fontsize=5.5)
ax.set_ylim(0, 35)
ax.set_yticks([0, 10, 20, 30])
ax.set_ylabel(f"Monocytes with {gene('EREG')} reads (%)")
ax.legend(handles=[Patch(fc=HUM, lw=0, label="Human"), Patch(fc=MOU, lw=0, label="Mouse")], loc="upper right")
panel_letter(fig, ax, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: EREG tracks the activation program
ax = mm_axes(fig, 134, 12, 34, 38)
style_axes(ax, grid=True)
q = pd.read_csv(RES / "activation_quartiles.tsv", sep="\t")
sty = {"guilliams": (PAL["violet"], "o", "Liver"), "onek1k": (PAL["magenta"], "s", "OneK1K"),
       "aida": (PAL["mauve"], "^", "AIDA")}
for dsn, (c, mk, lab_) in sty.items():
    d = q[q.dataset == dsn]
    ax.plot(range(1, 5), 100 * d.ereg_pos_frac.values, color=c, marker=mk, ms=3.2, mec=INK, mew=0.3, lw=0.8,
            label=lab_)
ax.set_xticks(range(1, 5))
ax.set_xlim(0.6, 4.4)
ax.set_ylim(0, 50)
ax.set_xlabel("Activation score quartile")
ax.set_ylabel(f"Monocytes with {gene('EREG')} reads (%)")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.05))
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "monocyte-ereg-handling"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
