#!/usr/bin/env python3
"""Figure 1: which mouse genes supply the Open Targets IMPC evidence of CD33, FCGR2B, and DNMT3B in three releases,
how the MGI homology classes and the IMPC mapping link CD33 to mouse genes, the platform-wide rate, and the 26.12
associations that rest only on out-of-class rows.

Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, panel_letter, mm_axes, save, audit_text, gene, style_axes  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
REC = json.load(open(RES / "records.json"))
genes = list(csv.DictReader(open(RES / "mouse_genes.tsv"), delimiter="\t"))
top = list(csv.DictReader(open(RES / "assoc_26.12_targets.tsv"), delimiter="\t"))
RELS = ["25.12", "26.09", "26.12"]
OUT = PAL["magenta"]
IN = [PAL["blue"], PAL["blue_light"]]

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: rows by mouse gene, three targets x releases
ax = mm_axes(fig, 24, 58, 70, 50)
ax.set_xlim(0, 100)
groups = [("CD33", ["Cd33", "Siglech"], "Siglecf"), ("FCGR2B", ["Fcgr2b"], "Fcgr3"), ("DNMT3B", ["Dnmt3b"], "Dnmt3c")]
y = 0.0
yt, yl = [], []
heads = []
for target, ins, out in groups:
    heads.append((target, ins, out, y))
    for r in RELS:
        sub = {g["mouse_gene"]: int(g["rows"]) for g in genes if g["release"] == r and g["target"] == target}
        tot = sum(sub.values())
        x = 0.0
        for k, m in enumerate(ins):
            w = 100 * sub.get(m, 0) / tot
            ax.add_patch(Rectangle((x, y - 0.38), w, 0.76, fc=IN[k], ec=INK, lw=0.4))
            x += w
        w = 100 * sub.get(out, 0) / tot
        ax.add_patch(Rectangle((x, y - 0.38), w, 0.76, fc=OUT, ec=INK, lw=0.4))
        if w >= 1:
            ax.text(x + w / 2 if w > 14 else x + w + 1.5, y, f"{w:.0f}%", ha="center" if w > 14 else "left",
                    va="center", fontsize=5.5)
        ax.text(101.5, y, f"{tot:,}", ha="left", va="center", fontsize=5.5)
        yt.append(y)
        yl.append(r)
        y -= 1.0
    y -= 1.1
ax.set_ylim(yt[-1] - 0.6, 1.6)
ax.set_yticks(yt)
ax.set_yticklabels(yl)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("IMPC evidence rows (%)")
for s in ("right", "top", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)
for target, ins, out, y0 in heads:
    ax.text(-22, y0 + 0.75, gene(target), ha="left", va="center", fontsize=6)
    lx = 0
    for k, m in enumerate(ins + [out]):
        col = IN[k] if m != out else OUT
        ax.add_patch(Rectangle((lx, y0 + 0.55), 2.6, 0.42, fc=col, ec=INK, lw=0.3, clip_on=False))
        ax.text(lx + 3.4, y0 + 0.76, gene(m) + (" (outside class)" if m == out else ""), ha="left", va="center",
                fontsize=5.5)
        lx += 18 if m != out else 0
ax.text(101.5, 1.25, "Rows", ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-21.0, dy_mm=0.5)

# ------------------------------------------------------------------ B: CD33 classes and the IMPC mapping
ax = mm_axes(fig, 116, 62, 54, 44)
ax.set_xlim(0, 54)
ax.set_ylim(0, 44)
ax.axis("off")
c = REC["CD33"]
humans = ["CD33"] + sorted({h for v in c["mgi_classes"].values() for h in v["human"]} - {"CD33"}) + \
    [h for h in c["mouse_genes"]["Siglecf"]["human_members"]]
mice = ["Cd33", "Siglech", "Siglecf"]
hy = {h: 36 - 7.5 * i for i, h in enumerate(humans)}
my = {m: 36 - 11.25 * i for i, m in enumerate(mice)}
ax.text(8, 42, "Human", ha="center", va="center", fontsize=6)
ax.text(46, 42, "Mouse", ha="center", va="center", fontsize=6)
for h, yy in hy.items():
    ax.text(8, yy, gene(h), ha="center", va="center", fontsize=6)
for m, yy in my.items():
    ax.text(46, yy, gene(m), ha="center", va="center", fontsize=6)
for k, v in c["mgi_classes"].items():
    for h in v["human"]:
        for m in v["mouse"]:
            ax.plot([14, 40], [hy[h], my[m]], color=PAL["blue"], lw=1.0)
for h in c["mouse_genes"]["Siglecf"]["human_members"]:
    ax.plot([14, 40], [hy[h], my["Siglecf"]], color=PAL["blue"], lw=1.0)
ax.plot([14, 40], [hy["CD33"], my["Siglecf"]], color=OUT, lw=1.0, ls=(0, (2.5, 1.5)))
ax.plot([4, 8.5], [5.0, 5.0], color=PAL["blue"], lw=1.0)
ax.text(10, 5.0, "Same MGI homology class", ha="left", va="center", fontsize=5.5)
ax.plot([4, 8.5], [1.0, 1.0], color=OUT, lw=1.0, ls=(0, (2.5, 1.5)))
ax.text(10, 1.0, f"{gene('Siglecf')} rows counted for {gene('CD33')}", ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-4.0, dy_mm=-2.0)

# ------------------------------------------------------------------ C: platform-wide share of rows outside class
ax = mm_axes(fig, 16, 15, 34, 26)
style_axes(ax)
vals = [N["rows_outside_pct_2512"], N["rows_outside_pct_2609"], N["rows_outside_pct_2612"]]
ax.bar(range(3), vals, width=0.6, color=PAL["mid"], edgecolor=INK, lw=0.4)
for i, v in enumerate(vals):
    ax.text(i, v + 0.03, f"{v:.2f}", ha="center", va="bottom", fontsize=5.5)
ax.set_xticks(range(3))
ax.set_xticklabels(RELS)
ax.set_ylim(0, 1.0)
ax.set_ylabel("Rows outside class (%)")
ax.set_xlabel("Release")
panel_letter(fig, ax, "C", dx_mm=-12.0, dy_mm=2.0)

# ------------------------------------------------------------------ D: 26.12 associations resting only on such rows
ax = mm_axes(fig, 84, 15, 84, 28)
style_axes(ax)
show = top[:10]
extra = [t for t in top if t["symbol"] in ("CEACAM5", "CD33")]
extra.sort(key=lambda t: -int(t["flagged"]))
labels = [t["symbol"] for t in show] + [t["symbol"] for t in extra]
vals = [int(t["flagged"]) for t in show] + [int(t["flagged"]) for t in extra]
xs = list(range(len(show))) + [len(show) + 0.6 + k for k in range(len(extra))]
cols = [OUT if lab in ("CD33", "FCGR2B") else PAL["mid"] for lab in labels]
ax.bar(xs, vals, width=0.65, color=cols, edgecolor=INK, lw=0.4)
for x, v in zip(xs, vals):
    ax.text(x, v + 2, str(v), ha="center", va="bottom", fontsize=5)
ax.set_xticks(xs)
ax.set_xticklabels([gene(lab) for lab in labels], rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.7, xs[-1] + 0.7)
ax.set_ylim(0, max(vals) * 1.18)
ax.set_ylabel("Associations")
ax.text(xs[-1] + 0.5, max(vals) * 1.16,
        f"Release 26.12: {N['assoc_flagged_2612']:,} associations across {N['assoc_flagged_targets_2612']} targets",
        ha="right", va="top", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-10.0, dy_mm=2.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
site = REPO / "site" / "assets" / "figures" / "cd33-siglecf-evidence"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", site / "fig1.png")
