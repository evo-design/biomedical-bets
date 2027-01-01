"""Figure 1 from results/ and numbers.json (no network, no randomness)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "fmo3-visceral-precursors"
N = json.load(open(A / "numbers.json"))
PRE, ADI = PAL["magenta"], PAL["wheat"]
SETS = [("emont_omental", "Omental\n(Emont)"), ("laz_visceral", "Visceral\n(Lazarescu)"),
        ("emont_subcutaneous", "Subcutaneous\n(Emont)"), ("laz_subcutaneous", "Subcutaneous\n(Lazarescu)")]
GROUPS = [("precursor", "Precursor", PRE), ("adipocyte", "Adipocyte", ADI),
          ("mural", "Mural", PAL["violet_mid"]), ("mesothelial", "Mesothelial", PAL["dusty"]),
          ("other", "Other", PAL["light"])]
MEMBERS = {"mural": ["pericyte", "smooth muscle cell", "mural cell"], "mesothelial": ["mesothelial cell"]}

fig = new_figure(112)

# A: schematic of visceral fat, large adipocytes with precursor cells between them
ax = mm_axes(fig, 3, 62, 42, 42)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.set_aspect("equal")
ax.axis("off")
cents = [(2.6, 7.4, 2.0), (6.9, 7.6, 2.2), (2.4, 2.9, 2.1), (6.8, 2.8, 2.0), (4.7, 5.1, 1.0)]
for x, y, r in cents:
    ax.add_patch(Circle((x, y), r, facecolor=PAL["faint"], edgecolor=PAL["ink2"], lw=0.6))
    ax.add_patch(Ellipse((x + 0.72 * r, y - 0.55 * r), 0.55, 0.28, angle=-40, color=PAL["ink2"], lw=0))
adi_dots = [(2.9, 7.0), (6.4, 2.4)]
for x, y in adi_dots:
    ax.add_patch(Circle((x, y), 0.13, color=PRE, lw=0))
spindles = [(4.8, 8.6, 20), (0.6, 5.1, 80), (4.6, 1.2, -15), (8.9, 5.2, 95), (4.7, 3.4, 5)]
for x, y, ang in spindles:
    ax.add_patch(Ellipse((x, y), 1.5, 0.42, angle=ang, facecolor="white", edgecolor=PRE, lw=0.8))
    t = np.deg2rad(ang)
    for k in (-0.35, 0.05, 0.4):
        ax.add_patch(Circle((x + k * np.cos(t), y + k * np.sin(t)), 0.12, color=PRE, lw=0))
ax.annotate("Adipocyte", xy=(6.9, 7.6), xytext=(6.9, 10.6), ha="center", va="bottom", fontsize=6, color=INK,
            arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.5))
ax.annotate("Precursor", xy=(4.8, 8.6), xytext=(2.4, 10.6), ha="center", va="bottom", fontsize=6, color=INK,
            arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.5))
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=2)

# B: precursor over adipocyte within each donor, per million counts and per nucleus
ax = mm_axes(fig, 62, 62, 64, 40)
style_axes(ax)
P = pd.read_csv(R / "donor_pairs.tsv", sep="\t")
P = P[P.included]
assert (P[["fmo3_p", "fmo3_a"]] > 0).all().all(), "a donor pair has zero FMO3 counts"
for i, (s, _) in enumerate(SETS):
    p = P[P.set == s]
    for off, den, filled in [(-0.17, "cpm", True), (0.17, "pn", False)]:
        r = np.sort(np.log2(p[den + "_p"] / p[den + "_a"]).values)
        x = i + off + np.linspace(-0.08, 0.08, len(r))
        ax.scatter(x, r, s=8, color=PRE if filled else "white", edgecolor=PRE, lw=0.6, zorder=2)
        ax.plot([i + off - 0.12, i + off + 0.12], [np.median(r)] * 2, color=INK, lw=0.8, zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
ax.axvline(1.5, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks(range(len(SETS)))
ax.set_xticklabels([lab for _, lab in SETS], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.55, 3.55)
ax.set_ylim(-4.6, 4.6)
ax.set_yticks([-4, -2, 0, 2, 4])
ax.set_yticklabels(["\u22124", "\u22122", "0", "2", "4"])
ax.set_ylabel("Precursor over adipocyte\n" + gene("FMO3") + " (log2)")
ax.scatter([], [], s=8, color=PRE, lw=0, label="Per million counts")
ax.scatter([], [], s=8, color="white", edgecolor=PRE, lw=0.6, label="Per nucleus")
ax.legend(loc="lower left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.1, ncol=2, columnspacing=0.6)
panel_letter(fig, ax, "B", dx_mm=-14, dy_mm=2)

# C: pooled FMO3 per million counts by cell group in visceral fat
C = pd.read_csv(R / "celltypes.tsv", sep="\t")
ax = mm_axes(fig, 145, 62, 24, 40)
style_axes(ax)
y = np.arange(4)[::-1]
for j, (s, off, hatch) in enumerate([("emont_omental", 0.18, None), ("laz_visceral", -0.18, None)]):
    g = C[C.set == s]
    vals = []
    for grp, _, _ in GROUPS[:4]:
        m = g[g.role == grp] if grp in ("precursor", "adipocyte") else g[g.cell_type.isin(MEMBERS[grp])]
        vals.append(m.FMO3_counts.sum() / m.total.sum() * 1e6)
    ax.barh(y + off, vals, height=0.34, color=[c for _, _, c in GROUPS[:4]], lw=0, alpha=1.0 if j == 0 else 0.55)
ax.set_yticks(y)
ax.set_yticklabels([lab for _, lab, _ in GROUPS[:4]], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 28)
ax.legend([Patch(color=PAL["ink2"]), Patch(color=PAL["ink2"], alpha=0.55)], ["Emont", "Lazarescu"], loc="lower right",
          fontsize=5.5, handlelength=1.0, handletextpad=0.3, borderaxespad=0.1)
ax.set_xlabel(gene("FMO3") + " per million\ncounts")
panel_letter(fig, ax, "C", dx_mm=-20, dy_mm=2)

# D: share of FMO3 counts by cell group, nuclei of each depot
ax = mm_axes(fig, 36, 12, 60, 36)
style_axes(ax)
for i, (s, lab) in enumerate(SETS):
    g = C[C.set == s]
    tot = g.FMO3_counts.sum()
    left = 0
    for grp, name, col in GROUPS:
        if grp in ("precursor", "adipocyte"):
            v = g.loc[g.role == grp, "FMO3_counts"].sum()
        elif grp == "other":
            v = tot - g.loc[g.role != "other", "FMO3_counts"].sum() - sum(
                g.loc[g.cell_type.isin(MEMBERS[k]), "FMO3_counts"].sum() for k in MEMBERS)
        else:
            v = g.loc[g.cell_type.isin(MEMBERS[grp]), "FMO3_counts"].sum()
        w = 100 * v / tot
        if w > 0:
            ax.barh([3 - i], [w], left=left, color=col, height=0.62, lw=0, label=name if i == 1 else None)
        left += w
    assert abs(left - 100) < 1e-6
ax.set_yticks([3, 2, 1, 0])
ax.set_yticklabels([lab.replace("\n", " ") for _, lab in SETS], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 100)
ax.set_ylim(-0.5, 3.5)
ax.set_xlabel("Share of " + gene("FMO3") + " counts (%)")
ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=5, fontsize=5.5, columnspacing=0.6, handlelength=1.0,
          handletextpad=0.3)
panel_letter(fig, ax, "D", dx_mm=-33, dy_mm=7)

# E: GTEx age slopes of FMO3, single depots and the visceral-minus-subcutaneous difference
ax = mm_axes(fig, 132, 12, 36, 36)
style_axes(ax)
G = pd.read_csv(R / "gtex_depot.tsv", sep="\t").set_index("model")
rows = [("single_visceral", "Visceral fat", PAL["ink2"]), ("single_subcutaneous", "Subcutaneous fat", PAL["ink2"]),
        ("depot_difference", "Difference", PRE), ("depot_difference_no_covariates", "No covariates", PAL["magenta_light"]),
        ("depot_difference_male", "Men", PAL["magenta_light"]), ("depot_difference_female", "Women", PAL["magenta_light"]),
        ("depot_difference_markers", "Plus 8 markers", PAL["magenta_light"])]
yy = np.arange(len(rows))[::-1]
for k, (m, _, c) in zip(yy, rows):
    r = G.loc[m]
    ax.plot([r.lo, r.hi], [k, k], color=c if c != PAL["magenta_light"] else PRE, lw=0.7, alpha=1.0)
    ax.scatter([r.slope], [k], s=10, color=c, edgecolor=PRE if c == PAL["magenta_light"] else c, lw=0.6, zorder=3)
ax.axvline(0, color=INK, lw=0.5)
ax.axhline(4.5, color=PAL["light"], lw=0.5)
ax.set_yticks(yy)
ax.set_yticklabels([lab for _, lab, _ in rows], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.15, 0.3)
ax.set_xticks([-0.1, 0, 0.1, 0.2, 0.3])
ax.set_xticklabels(["\u22120.1", "0", "0.1", "0.2", "0.3"])
ax.set_xlabel("Change per decade of age\n(log2 of 1 + TPM)")
panel_letter(fig, ax, "E", dx_mm=-31, dy_mm=2)

audit_text(fig)
save(fig, str(F / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(F / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
