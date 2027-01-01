"""Figure 1: the 17q11.2 haplotype raises plasma intestinal epithelial proteins and plasma and urine sulfated bile
acids. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import FancyArrowPatch, Polygon

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import HERE, MODULE, OTHER_EPI, RES  # noqa: E402

REPO = HERE.parents[1]
N = json.loads((HERE / "numbers.json").read_text())
P = pd.read_csv(RES / "protein_effects.tsv", sep="\t")
COL = {"module": PAL["magenta"], "other": PAL["mid"]}
LABEL = {"SLC51B": "SLC51B (OSTβ)", "EPCAM": "EpCAM"}

fig = new_figure(height_mm=88)

# ---------------------------------------------------------------- A: schematic of the locus
ax = mm_axes(fig, 3, 47, 84, 39)
ax.set_xlim(0, 100)
ax.set_ylim(0, 60)
ax.axis("off")
g = N["genes"]
lo, hi = 30_240_000, 30_342_000


def gx(pos):
    return 4 + 92 * (pos - lo) / (hi - lo)


ax.plot([4, 96], [50, 50], color=INK, lw=0.6)
for name, col in (("BLMH", PAL["blue_light"]), ("TMIGD1", PAL["magenta_light"])):
    x0, x1 = gx(g[name]["start"]), gx(g[name]["end"])  # both genes are on the minus strand: arrow points left
    ax.add_patch(Polygon([[x0, 50], [x0 + 3, 47], [x1, 47], [x1, 53], [x0 + 3, 53]], closed=True, fc=col, ec=INK,
                         lw=0.5))
    ax.text((x0 + x1) / 2, 55.5, gene(name), ha="center", va="bottom", fontsize=6.5)
xv = gx(N["variant_pos"])
ax.plot([xv, xv], [44.5, 50], color=INK, lw=0.6)
ax.plot([xv], [43.5], marker="v", ms=3.5, color=PAL["violet"], mec=INK, mew=0.4)
ax.text(xv, 40.5, "rs11656408-G", ha="center", va="top", fontsize=6)
ax.text(4, 41.5, "17q11.2", ha="left", va="top", fontsize=6)
# outcomes
ax.add_patch(FancyArrowPatch((xv, 34), (24, 24), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=INK))
ax.add_patch(FancyArrowPatch((xv, 34), (76, 24), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=INK))
ax.text(22, 21, "plasma GPA33, EpCAM,\nOSTβ, and three other gut\nepithelial proteins higher",
        ha="center", va="top", fontsize=6)
ax.text(78, 21, "plasma and urine\nGCDCA-3S and TCDCA-3S\nhigher", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-1)

# ---------------------------------------------------------------- B: forest of 21 intestinal epithelial proteins
m = P[(P.site == "17q11.2") & P.group.isin(["module", "other"])].set_index("protein")
order = sorted(MODULE, key=lambda p: -m.loc[p, "beta"]) + sorted(OTHER_EPI, key=lambda p: -m.loc[p, "beta"])
ypos, y, prev = {}, 0.0, None
for p in order:
    grp = m.loc[p, "group"]
    if prev is not None and grp != prev:
        y += 0.9
    ypos[p] = y
    y += 1
    prev = grp
ax = mm_axes(fig, 122, 9, 44, 73)
style_axes(ax)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
for p in order:
    r = m.loc[p]
    yy = ypos[p]
    ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [yy, yy], color=INK, lw=0.5, zorder=1)
    ax.plot(r.beta, yy, "o", ms=3.2, mfc=COL[r.group], mec=INK, mew=0.35, zorder=2)
ax.set_yticks([ypos[p] for p in order])
ax.set_yticklabels([LABEL.get(p, p) for p in order], fontsize=5.5)
ax.set_ylim(y - 0.4, -0.8)
ax.set_xlim(-0.03, 0.16)
ax.set_xticks([0, 0.05, 0.1, 0.15])
ax.set_xticklabels(["0", "0.05", "0.10", "0.15"])
ax.set_xlabel("Effect of G allele on plasma level")
ax.tick_params(axis="y", length=0)
for grp, lab in (("module", "Module"), ("other", "Other gut\nepithelial")):
    ps = [p for p in order if m.loc[p, "group"] == grp]
    ax.text(0.16, ypos[ps[0]] + (4.0 if grp == "module" else 3.2), lab, ha="right", va="top", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-21)

# ---------------------------------------------------------------- C: sulfated bile acids
ax = mm_axes(fig, 47, 9, 38, 28)
style_axes(ax)
ba = N["bile_acids"]
order_ba = ["GCDCA-3S plasma (Surendran)", "GCDCA-3S plasma (Schlosser)", "GCDCA-3S urine (Schlosser)",
            "TCDCA-3S plasma (Chen)", "TCDCA-3S plasma (Schlosser)", "TCDCA-3S urine (Schlosser)"]
if set(order_ba) != set(ba):
    raise RuntimeError(f"unexpected bile acid sets: {sorted(ba)}")
for i, k in enumerate(order_ba):
    r = ba[k]
    yy = i + (0.5 if i >= 3 else 0)
    ax.plot([r["lo"], r["hi"]], [yy, yy], color=INK, lw=0.5)
    ax.plot(r["beta"], yy, "o" if r["fluid"] == "plasma" else "s", ms=3.4,
            mfc=PAL["violet"] if r["fluid"] == "plasma" else "white", mec=PAL["violet"] if r["fluid"] == "urine"
            else INK, mew=0.6 if r["fluid"] == "urine" else 0.35)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks([i + (0.5 if i >= 3 else 0) for i in range(len(order_ba))])
ax.set_yticklabels([k.replace("GCDCA-3S ", "").replace("TCDCA-3S ", "") for k in order_ba], fontsize=5.5)
ax.set_ylim(len(order_ba) + 0.1, -0.7)
ax.set_xlim(-0.02, 0.16)
ax.set_xticks([0, 0.05, 0.1, 0.15])
ax.set_xticklabels(["0", "0.05", "0.10", "0.15"])
ax.set_xlabel("Effect of G allele")
ax.tick_params(axis="y", length=0)
tr = ax.get_yaxis_transform()  # x in axes fraction, y in data
ax.text(-21 / 38, 1.0, "GCDCA-3S", ha="right", va="center", fontsize=6, rotation=90, transform=tr)
ax.text(-21 / 38, 4.5, "TCDCA-3S", ha="right", va="center", fontsize=6, rotation=90, transform=tr)
panel_letter(fig, ax, "C", dx_mm=-27)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "sulfated-bile-haplotype"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("fig1 written")
