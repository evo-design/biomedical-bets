"""Figure 1: SLC6A2 (NET) in lung endothelium of mice, rats, pigs, and humans, and SLC6A4 (SERT) for comparison.

Reads only numbers.json and results/*.tsv. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
D = N["datasets"]
R = N["raredon"]
ROD, HUM, PIG = PAL["blue"], PAL["magenta"], PAL["sage"]
PULM = ["artery", "capillary", "aerocyte", "vein", "lymphatic"]
fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 4, 64, 50, 42)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
for y, sp in ((7.4, "Mouse and rat"), (2.3, "Human")):
    ax.text(0.0, y + 1.6, sp, ha="left", va="center", fontsize=7)
    ax.plot([0.3, 3.0], [y, y], color=PAL["mid"], lw=4.5, solid_capstyle="round")      # artery
    for k, dy in enumerate((-0.7, -0.23, 0.23, 0.7)):                                    # capillaries
        xs = np.linspace(3.2, 6.8, 60)
        ax.plot(xs, y + dy + 0.12 * np.sin((xs - 3.2) * 5 + k), color=PAL["mid"] if sp != "Human" else HUM,
                lw=0.9)
    ax.plot([7.0, 9.7], [y, y], color=ROD if sp != "Human" else PAL["mid"], lw=4.5, solid_capstyle="round")
    if sp == "Human":  # SERT RNA is also common in human artery and vein endothelium
        for x0, x1 in ((0.3, 3.0), (7.0, 9.7)):
            ax.plot([x0, x1], [y, y], color=HUM, lw=0.9)
    for x0, x1 in ((3.0, 3.2), (6.8, 7.0)):
        ax.plot([x0, x1], [y, y], color=PAL["mid"], lw=1.2)
for x, lab in ((1.65, "Artery"), (5.0, "Capillaries"), (8.35, "Vein")):
    ax.text(x, 5.75, lab, ha="center", va="center", fontsize=6)
ax.plot([5.6, 6.1], [0.25, 0.25], color=ROD, lw=3, solid_capstyle="round")
ax.text(6.25, 0.25, "NET", ha="left", va="center", fontsize=6)
ax.plot([7.6, 8.1], [0.25, 0.25], color=HUM, lw=1.2)
ax.text(8.25, 0.25, "SERT", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=-1)

# ------------------------------------------------------------------ B: vein endothelium, every dataset
ax = mm_axes(fig, 85, 64, 30, 42)
style_axes(ax)
rows = [("Tabula Muris Senis, 10x", D["tms10x"]["all"]["vein"], ROD),
        ("Tabula Muris Senis, SS2", D["tmsfacs"]["all"]["vein"], ROD),
        ("Mouse development atlas", D["mmlungdev"]["all"]["vein"], ROD),
        ("Raredon et al., mouse", R["mouse"]["vein"], ROD),
        ("Raredon et al., rat", R["rat"]["vein"], ROD),
        ("Tabula Sapiens", D["ts"]["all"]["vein"], HUM),
        ("Travaglini et al., 10x", D["trav10x"]["all"]["vein"], HUM),
        ("Travaglini et al., SS2", D["travss2"]["all"]["vein"], HUM),
        ("HLCA, healthy lungs", D["hlca"]["normal"]["vein"], HUM),
        ("HLCA, diseased lungs", D["hlca"]["disease"]["vein"], HUM),
        ("Raredon et al., human", R["human"]["vein"], HUM)]
ys = np.arange(len(rows))[::-1].astype(float)
ys[5:] -= 0.6
for y, (lab, v, c) in zip(ys, rows):
    p = 100.0 * v["slc6a2_pos"] / v["n"]
    ax.barh(y, p, height=0.72, color=c, lw=0)
    ax.text(p + 2.5, y, f"{v['slc6a2_pos']:,}/{v['n']:,}", va="center", ha="left", fontsize=5.5)
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows], fontsize=5.5)
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_ylim(ys.min() - 0.6, ys.max() + 0.6)
ax.tick_params(axis="y", length=0)
ax.set_xlabel(f"Vein endothelial cells\nwith {gene('SLC6A2')} reads (%)")
panel_letter(fig, ax, "B", dx_mm=-31)


# ------------------------------------------------------------------ C and F: endothelial classes, mouse against human
def class_panel(ax, key, ylab):
    style_axes(ax, grid=True)
    mouse = [D["tms10x"]["all"], D["tmsfacs"]["all"], D["mmlungdev"]["all"], R["mouse"], R["rat"]]
    human = [D["ts"]["all"], D["trav10x"]["all"], D["travss2"]["all"], D["hlca"]["normal"], D["hlca"]["disease"],
             R["human"]]
    for i, c in enumerate(PULM):
        for off, sets, col in ((-0.18, mouse, ROD), (0.18, human, HUM)):
            v = [100.0 * s[c][key] / s[c]["n"] for s in sets if c in s and key in s[c] and s[c]["n"] >= 20]
            xs = i + off + np.linspace(-0.09, 0.09, len(v))
            ax.scatter(xs, v, s=9, fc=col, ec=INK, lw=0.3, zorder=3)
    ax.set_xticks(range(len(PULM)))
    ax.set_xticklabels(["Artery", "Capil-\nlary", "Aero-\ncyte", "Vein", "Lymph-\natic"], fontsize=5.5)
    ax.set_xlim(-0.6, len(PULM) - 0.4)
    ax.set_ylim(-4, 104)
    ax.set_yticks([0, 50, 100])
    ax.set_ylabel(ylab)
    ax.scatter([], [], s=9, fc=ROD, ec=INK, lw=0.3, label="Mouse and rat")
    ax.scatter([], [], s=9, fc=HUM, ec=INK, lw=0.3, label="Human")


ax = mm_axes(fig, 135, 64, 33, 42)
class_panel(ax, "slc6a2_pos", f"Cells with {gene('SLC6A2')} reads (%)")
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.04), fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: one laboratory, four species
ax = mm_axes(fig, 14, 12, 36, 38)
style_axes(ax, grid=True)
sps = [("mouse", "Mouse", ROD), ("rat", "Rat", ROD), ("pig", "Pig", PIG), ("human", "Human", HUM)]
for i, (sp, lab, col) in enumerate(sps):
    for off, cls, fc in ((-0.19, "vein", col), (0.19, "capillary", "white")):
        v = R[sp][cls]
        ax.bar(i + off, 100.0 * v["slc6a2_pos"] / v["n"], width=0.36, color=fc, ec=col, lw=0.8)
ax.set_xticks(range(len(sps)))
ax.set_xticklabels([s[1] for s in sps])
ax.set_ylim(0, 100)
ax.set_yticks([0, 50, 100])
ax.set_ylabel(f"Cells with {gene('SLC6A2')} reads (%)")
ax.legend(handles=[Patch(fc=PAL["mid"], ec=PAL["mid"], lw=0.8, label="Vein"),
                   Patch(fc="white", ec=PAL["mid"], lw=0.8, label="Capillary")], loc="upper right")
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ E: Human Lung Cell Atlas, every study group
ax = mm_axes(fig, 68, 12, 52, 38)
style_axes(ax, grid=True)
g = pd.read_csv(RES / "hlca_ec_groups.tsv", sep="\t", keep_default_na=False)
order = PULM + ["bronchial"]
rng = np.random.default_rng(1)
for i, c in enumerate(order):
    for st, off, fc in (("normal", -0.17, HUM), ("disease", 0.17, PAL["magenta_light"])):
        v = g[(g.cls == c) & (g.state == st)].F.values * 100
        ax.scatter(i + off + rng.uniform(-0.1, 0.1, len(v)), v, s=6, fc=fc, ec=INK, lw=0.25, zorder=3)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(["Artery", "Capil-\nlary", "Aero-\ncyte", "Vein", "Lymph-\natic", "Systemic\nvein"], fontsize=5.5)
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylim(-0.1, 2.0)
ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
ax.set_ylabel(f"Cells with {gene('SLC6A2')} reads (%)")
ax.scatter([], [], s=6, fc=HUM, ec=INK, lw=0.25, label="Healthy")
ax.scatter([], [], s=6, fc=PAL["magenta_light"], ec=INK, lw=0.25, label="Diseased")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.04))
panel_letter(fig, ax, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: SERT
ax = mm_axes(fig, 135, 12, 33, 38)
class_panel(ax, "slc6a4_pos", f"Cells with {gene('SLC6A4')} reads (%)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "rodent-lung-net"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
