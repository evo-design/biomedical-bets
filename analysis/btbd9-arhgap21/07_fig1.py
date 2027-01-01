"""Figure 1: BTBD9 co-varies with the RhoGAP ARHGAP21 and against RhoA and its activators. Reads results/ and
numbers.json only; writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/btbd9-arhgap21/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "btbd9-arhgap21"
N = json.loads((HERE / "numbers.json").read_text())
BLUE, BLUE_L, VIOLET, MAG, MAG_L, GREY, LIGHT = (PAL["blue"], PAL["blue_light"], PAL["violet"], PAL["magenta"],
                                                 PAL["magenta_light"], PAL["mid"], PAL["light"])
RHOGAP = {"ARHGAP21", "MYO9B", "ARHGAP35", "ARHGAP5"}
ACTIVATORS = {"GNA13", "GNA12", "ARHGEF11", "ARHGEF12", "RHOA"}
ADAPTORS = {"KCTD10", "KCTD13", "TNFAIP1", "CUL3"}


def role_color(g):
    if g in RHOGAP:
        return BLUE
    if g in ACTIVATORS:
        return MAG
    if g in ADAPTORS:
        return VIOLET
    return GREY


fig = new_figure(height_mm=100)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 1, 51, 56, 45)
ax.set_xlim(0, 56)
ax.set_ylim(0, 45)
ax.set_aspect("equal")
ax.axis("off")
ax.add_patch(FancyBboxPatch((3, 1.5), 50, 9.5, boxstyle="round,pad=0,rounding_size=3", fc=MAG_L, ec="none",
                            alpha=0.6, zorder=0))
nodes = {"BTBD9": (14, 27), "ARHGAP21": (40, 27), "MYO9B": (27, 37.5), "ARHGAP35": (45, 37.5),
         "CUL3": (6.5, 37.5), "KCTD10": (6.5, 17.5),
         "GNA13": (10.5, 6.2), "ARHGEF12": (29, 6.2), "RHOA": (46.5, 6.2)}
lines = [("BTBD9", "ARHGAP21", dict(color=BLUE, lw=2.0)), ("BTBD9", "MYO9B", dict(color=BLUE, lw=1.0)),
         ("ARHGAP21", "MYO9B", dict(color=BLUE, lw=1.0)), ("ARHGAP21", "ARHGAP35", dict(color=BLUE, lw=1.0)),
         ("BTBD9", "CUL3", dict(color=GREY, lw=0.8)), ("BTBD9", "KCTD10", dict(color=GREY, lw=0.8))]
for a, b, kw in lines:
    (x0, y0), (x1, y1) = nodes[a], nodes[b]
    ax.plot([x0, x1], [y0, y1], zorder=1, solid_capstyle="round", **kw)
for a, (xb, yb) in [("BTBD9", (16, 11)), ("ARHGAP21", (38, 11))]:
    x0, y0 = nodes[a]
    ax.plot([x0, xb], [y0 - 2.2, yb], color=MAG, lw=1.0, ls=(0, (3, 1.5)), zorder=1)
labels = {"GNA13": gene("GNA12") + "/" + gene("13"), "ARHGEF12": gene("ARHGEF11") + "/" + gene("12"),
          "KCTD10": gene("KCTD10") + "/" + gene("13")}
widths = {"GNA13": 12.5, "ARHGEF12": 16.0, "KCTD10": 13.0}
for a, b in [("GNA13", "ARHGEF12"), ("ARHGEF12", "RHOA")]:
    (x0, y0), (x1, y1) = nodes[a], nodes[b]
    wa, wb = widths.get(a, 4.4 + len(a)), widths.get(b, 4.4 + len(b))
    ax.add_patch(FancyArrowPatch((x0 + wa / 2 + 0.4, y0), (x1 - wb / 2 - 0.4, y1),
                                 arrowstyle="-|>,head_length=1.6,head_width=0.9", color=INK, lw=0.6, zorder=1,
                                 shrinkA=0, shrinkB=0))
for g, (x, y) in nodes.items():
    fc = {"BTBD9": VIOLET, "ARHGAP21": BLUE, "MYO9B": BLUE_L, "ARHGAP35": BLUE_L}.get(g, "white")
    w = widths.get(g, 4.4 + 1.0 * len(g))
    ax.add_patch(FancyBboxPatch((x - w / 2, y - 2.2), w, 4.4, boxstyle="round,pad=0,rounding_size=2.1", fc=fc,
                                ec="white" if fc in (VIOLET, BLUE) else GREY, lw=0.5, zorder=2))
    ax.text(x, y, labels.get(g, gene(g)), ha="center", va="center", fontsize=6, zorder=3)
ax.text(28, 12.2, "RhoA activation", ha="center", va="bottom", fontsize=5.5)
hd = [Line2D([], [], color=BLUE, lw=1.2, label="Co-vary"),
      Line2D([], [], color=MAG, lw=1.0, ls=(0, (3, 1.5)), label="Vary oppositely"),
      Line2D([], [], color=GREY, lw=0.8, label="Co-purify")]
ax.legend(handles=hd, loc="upper left", bbox_to_anchor=(0.36, 0.52), fontsize=5.5, frameon=False, handlelength=1.8,
          labelspacing=0.25, borderaxespad=0)
panel_letter(fig, ax, "A", dx_mm=0.5, dy_mm=-1.5)

# ------------------------------------------------------------------ B: strongest HAP1 partners of BTBD9 at both ends
top = N["extremes"]["HAP1:BTBD9:top"][:6]
bot = N["extremes"]["HAP1:BTBD9:bottom"][:6]
rows = top + [["", np.nan]] + bot[::-1]
ax = mm_axes(fig, 77, 54, 24, 40)
style_axes(ax)
y = np.arange(len(rows))[::-1]
vals = [r[1] for r in rows]
ax.barh(y, vals, height=0.7, color=[role_color(r[0]) for r in rows], lw=0)
ax.set_yticks([yy for yy, r in zip(y, rows) if r[0]])
ax.set_yticklabels([gene(r[0]) for r in rows if r[0]], fontsize=6)
ax.tick_params(axis="y", length=0, pad=1.5)
ax.axvline(0, color=INK, lw=0.4)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.55, 0.55)
ax.set_xticks([-0.4, 0, 0.4])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("HAP1 correlation with " + gene("BTBD9"))
panel_letter(fig, ax, "B", dx_mm=-14, dy_mm=1.5)

# ------------------------------------------------------------------ C: BTBD9 and ARHGAP21 in each HAP1 query screen
sc = pd.read_csv(RES / "hap1_screen_scores.tsv", sep="\t").dropna(subset=["BTBD9", "ARHGAP21"])
act = sc["query"].isin(["ACTB", "ACTG1"])
ax = mm_axes(fig, 124, 56, 34, 36)
style_axes(ax)
ax.scatter(sc.loc[~act, "BTBD9"], sc.loc[~act, "ARHGAP21"], s=4, c=GREY, lw=0)
ax.scatter(sc.loc[act, "BTBD9"], sc.loc[act, "ARHGAP21"], s=12, c=MAG, lw=0, zorder=3)
for _, r in sc[act].iterrows():
    ax.annotate(gene(r["query"]), xy=(r.BTBD9, r.ARHGAP21), xytext=(4, 0), textcoords="offset points",
                fontsize=5.5, va="center", ha="left")
ax.axhline(0, color=INK, lw=0.3)
ax.axvline(0, color=INK, lw=0.3)
# limits from the data, so that every screen is drawn
xlo, xhi = min(-1.2, np.floor((sc.BTBD9.min() - 0.05) * 10) / 10), max(0.8, np.ceil((sc.BTBD9.max() + 0.03) * 10) / 10)
ylo, yhi = min(-0.8, np.floor((sc.ARHGAP21.min() - 0.05) * 10) / 10), max(0.8, np.ceil((sc.ARHGAP21.max() + 0.03) * 10) / 10)
assert sc.BTBD9.between(xlo, xhi).all() and sc.ARHGAP21.between(ylo, yhi).all(), "a screen falls outside the limits"
ax.set_xlim(xlo, xhi)
ax.set_ylim(ylo, yhi)
ax.set_xticks([-1, -0.5, 0, 0.5])
ax.set_yticks([t for t in (-1, -0.5, 0, 0.5) if t >= ylo])
ax.set_xlabel(gene("BTBD9") + " score")
ax.set_ylabel(gene("ARHGAP21") + " score")
panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=1.5)

# ------------------------------------------------------------------ D: BTBD9 correlations across data sets
vers = [("HAP1", "HAP1"), ("discovery", "Discovery\nlines"), ("holdout", "Held-out\nlines"),
        ("adjusted_all", "All lines,\nadjusted"), ("raw_all", "All lines,\nunadjusted"), ("rnai", "RNAi\nlines")]
ax = mm_axes(fig, 13, 11, 70, 29)
style_axes(ax)
marks = [("ARHGAP21", BLUE, "o", -0.18), ("MYO9B", BLUE_L, "s", 0.0), ("RHOA", MAG, "^", 0.18)]
for i, (v, _) in enumerate(vers):
    for g, col, mk, dx in marks:
        if v == "rnai":
            d = N["rnai"]["pairs"].get(f"unadjusted:{g}")
            rr, rank = (d["r"], d.get("rank")) if d else (None, None)
        else:
            d = N["ranks"][v].get(f"BTBD9-{g}")
            rr, rank = (d["r"], d["rank"]) if d else (None, None)
        if rr is None:
            continue
        ax.scatter([i + dx], [rr], s=13, c=col, marker=mk, edgecolors=BLUE if col == BLUE_L else "none",
                   lw=0.5 if col == BLUE_L else 0, zorder=3)
        if g == "ARHGAP21":
            ax.text(i + dx, rr + 0.035, str(rank), ha="center", va="bottom", fontsize=5.5)
ax.axhline(0, color=INK, lw=0.4)
ax.set_xticks(range(len(vers)))
ax.set_xticklabels([lab for _, lab in vers], fontsize=6)
ax.set_xlim(-0.5, len(vers) - 0.5)
ax.set_ylim(-0.4, 0.55)
ax.set_yticks([-0.3, 0, 0.3])
ax.set_ylabel("Correlation with " + gene("BTBD9"))
hd = [Line2D([], [], ls="none", marker=mk, color=col, ms=3, label=gene(g), markeredgecolor=BLUE if col == BLUE_L else col,
             markeredgewidth=0.5) for g, col, mk, _ in marks]
ax.legend(handles=hd, loc="upper right", ncol=3, fontsize=5.5, handletextpad=0.1, columnspacing=0.8,
          borderaxespad=0.2)
panel_letter(fig, ax, "D", dx_mm=-11, dy_mm=1.5)

# ------------------------------------------------------------------ E: Reactome enrichment of the shared-neighbor lists
sets = [("CDC42 GTPase cycle", "CDC42 cycle"), ("RHOA GTPase cycle", "RHOA cycle"), ("RAC1 GTPase cycle", "RAC1 cycle"),
        ("RHO GTPase cycle", "All Rho GTPase cycles"), ("Signaling by Hippo", "Hippo signaling")]
pans = [("HAP1", "HAP1", BLUE), ("discovery", "Discovery lines", VIOLET), ("holdout", "Held-out lines", PAL["sage"])]
ax = mm_axes(fig, 122, 9, 47, 33)
style_axes(ax)
for j, (pn, plab, col) in enumerate(pans):
    for i, (s, _) in enumerate(sets):
        d = N["reactome"][f"{pn}:{s}"]
        yy = len(sets) - 1 - i + (1 - j) * 0.26
        ax.barh([yy], [-np.log10(d["p"])], height=0.24, color=col, lw=0, label=plab if i == 0 else None)
        ax.text(-np.log10(d["p"]) + 0.12, yy, str(d["hits"]), va="center", ha="left", fontsize=5)
ax.set_yticks(range(len(sets)))
ax.set_yticklabels([lab for _, lab in sets][::-1], fontsize=6)
ax.tick_params(axis="y", length=0, pad=1.5)
ax.set_xlim(0, 10.5)
ax.set_xticks([0, 3, 6, 9])
ax.set_ylim(-0.6, len(sets) - 0.4)
ax.set_xlabel("−log" + r"$_{10}$" + " P")
ax.legend(loc="lower right", fontsize=5.5, handlelength=1.0, borderaxespad=0.2, labelspacing=0.25)
panel_letter(fig, ax, "E", dx_mm=-27, dy_mm=1.5)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("figure written")
