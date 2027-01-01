"""Step 7: Figure 1, lower 6q dosage goes with higher DDX24 protein in CPTAC tumors (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from common import A, ARM, FIG, SITE, read_tsv

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((A / "numbers.json").read_text())
ARM_ORDER = [f"{c}{a}" for c in list(range(1, 23)) + ["X"] for a in "pq"]
fig = new_figure(118)
TOP, BOT, H = 70.0, 10.0, 40.0

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 1, TOP - 2, 42, H + 6)
ax.set_xlim(0, 42)
ax.set_ylim(0, 46)
ax.axis("off")


def box(x, y, w, h, text, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.5", fc=fc, ec="none"))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6.5)


box(4, 36, 34, 6, "Fewer copies of chromosome arm 6q", PAL["faint"])
box(4, 21, 34, 7, "Lower RNA of 6q genes\n(" + gene("TSPYL1") + ", " + gene("HDAC2") + ", and others)", PAL["violet_light"])
box(4, 4, 34, 8, "More DDX24 protein than its RNA\npredicts (" + gene("DDX24") + " on 14q)", PAL["magenta_light"])
for (y0, y1, ls, col) in [(35, 29.5, "-", PAL["ink2"]), (20, 13.5, (0, (2, 2)), PAL["magenta"])]:
    ax.add_patch(FancyArrowPatch((21, y0), (21, y1), arrowstyle="-|>", mutation_scale=6, lw=1.0, ls=ls, color=col))
ax.text(23, 16.8, "unknown gene", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=1, dy_mm=-3)

# ------------------------------------------------------------------ B: every transcript, by chromosome arm
ax = mm_axes(fig, 58, TOP, 112, H)
style_axes(ax)
s = read_tsv("scan_DDX24prot_by_rna.tsv").dropna(subset=["arm"])
s = s[s.arm.isin(ARM_ORDER)]
present = [a for a in ARM_ORDER if a in set(s.arm)]
pos = {a: i for i, a in enumerate(present)}
rng = np.random.default_rng(0)
x = s.arm.map(pos).values + rng.uniform(-0.32, 0.32, len(s))
on = (s.arm == ARM).values
ax.scatter(x[~on], s.median_rho.values[~on], s=0.6, color=PAL["mid"], lw=0, rasterized=True)
ax.scatter(x[on], s.median_rho.values[on], s=1.2, color=PAL["magenta"], lw=0, rasterized=True)
med = s.groupby("arm").median_rho.median()
for a in present:
    ax.plot([pos[a] - 0.38, pos[a] + 0.38], [med[a], med[a]], color=PAL["ink"], lw=0.7)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
for g, dy in [("TSPYL1", -0.03), ("HDAC2", 0.035)]:
    row = s[s.gene == g].iloc[0]
    ax.annotate(gene(g), (pos[ARM], row.median_rho), xytext=(pos[ARM] + 2.2, row.median_rho + dy), fontsize=5.5,
                va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
ax.set_xticks(range(len(present)))
ax.set_xticklabels(present, rotation=90, fontsize=5)
ax.set_xlim(-0.7, len(present) - 0.3)
ax.set_ylim(-0.42, 0.32)
ax.set_ylabel("Median partial correlation\nwith DDX24 protein")
panel_letter(fig, ax, "B", dx_mm=-13)

# ------------------------------------------------------------------ C: arm dosage scores, median of ten tumor types
ax = mm_axes(fig, 13, BOT, 33, H)
style_axes(ax)
a = read_tsv("arm_scores_tumors.tsv")
for comp, mk in [(True, "o"), (False, "o")]:
    w = a[a.components == comp].pivot(index="arm", columns="cohort", values="rho").median(axis=1)
    w = w.sort_values(kind="mergesort")
    yy = np.arange(len(w)) + 1
    cols = [PAL["magenta"] if k == ARM else PAL["mid"] for k in w.index]
    if comp:
        ax.scatter(w.values, yy, s=7, color=cols, lw=0, zorder=3, label="With components")
    else:
        ax.scatter(w.values, yy, s=7, facecolors="none", edgecolors=cols, lw=0.5, zorder=2, label="Without")
at = N["arms_tumors"]
ax.text(at["components"]["median_6q"] + 0.02, 1, "6q", fontsize=5.5, va="center")
ax.axvline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_ylim(0, 43)
ax.set_yticks([1, 10, 20, 30, 41])
ax.set_ylabel("Arm rank (41 arms)")
ax.set_xlabel("Median partial correlation\nof arm RNA dosage")
ax.set_xlim(-0.4, 0.3)
leg = ax.legend(loc="lower right", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0)
for hnd in leg.legend_handles:
    hnd.set_edgecolor(PAL["ink2"])
leg.legend_handles[0].set_facecolor(PAL["ink2"])
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: per tumor type, 6q against the other arms
ax = mm_axes(fig, 62, BOT, 34, H)
style_axes(ax)
w = a[a.components].pivot(index="cohort", columns="arm", values="rho")
order = w[ARM].sort_values(ascending=False, kind="mergesort").index
for i, c in enumerate(order):
    others = w.loc[c].drop(ARM).values
    ax.scatter(others, np.full(len(others), i) + rng.uniform(-0.18, 0.18, len(others)), s=2.5, color=PAL["mid"], lw=0)
    ax.scatter([w.loc[c, ARM]], [i], s=12, color=PAL["magenta"], lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order, fontsize=5.5)
ax.set_ylim(-0.6, len(order) - 0.4)
ax.set_xlim(-0.5, 0.35)
ax.set_xlabel("Partial correlation of arm\nRNA dosage with DDX24 protein")
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ E, F: random-protein null
nl = read_tsv("null_arm_clustering.tsv")
ax = mm_axes(fig, 110, BOT, 25, H)
style_axes(ax)
k = nl.top10_on_modal_arm.value_counts().reindex(range(1, 11), fill_value=0)
ax.bar(k.index, k.values, 0.8, color=PAL["mid2"], lw=0)
ymax = int(np.ceil((k.max() + 8) / 10.0) * 10)
ax.annotate("DDX24", (10, k[10] + 1), xytext=(10, 0.75 * ymax), ha="center", fontsize=5.5,
            arrowprops=dict(arrowstyle="-|>", lw=0.6, color=PAL["magenta"], mutation_scale=5))
ax.set_xticks([1, 4, 7, 10])
ax.set_xlim(0.3, 10.7)
ax.set_ylim(0, ymax)
ax.set_xlabel("Top-ten transcripts\non one arm")
ax.set_ylabel(f"Random proteins ({N['null']['proteins']})")
panel_letter(fig, ax, "E", dx_mm=-10)

ax = mm_axes(fig, 145, BOT, 25, H)
style_axes(ax)
ax.hist(nl.most_negative_rho, bins=np.arange(-0.4, -0.13, 0.01), color=PAL["mid2"], lw=0)
v = N["scan"]["TSPYL1"]["rho"]
ax.axvline(v, color=PAL["magenta"], lw=0.9, ymax=0.75)
ax.text(v, 0.78, "DDX24", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.5)
ax.set_xlim(-0.4, -0.13)
ax.set_xlabel("Strongest negative\ntranscript")
ax.set_ylabel("Random proteins")
panel_letter(fig, ax, "F", dx_mm=-10)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
