"""Figures 1 and 2 of the surgical-sampling page (read results/ and numbers.json only)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from paths import REPO  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
N = json.load(open(A / "numbers.json"))
pairs = pd.read_csv(R / "pairs.tsv", sep="\t", dtype={"pid": str})
traj = pd.read_csv(R / "neopalana_scores.tsv", sep="\t", dtype={"pid": str})
con = pd.read_csv(R / "contrasts.tsv", sep="\t")
gc = pd.read_csv(R / "gene_changes.tsv", sep="\t")
C_UNT, C_DRUG, C_PALBO, C_MODEL = PAL["mid"], PAL["blue"], PAL["magenta"], PAL["sage"]
rng = np.random.default_rng(1)
OUTF = A / "figures"
OUTF.mkdir(exist_ok=True)
SITE = REPO / "site" / "assets" / "figures" / "palbociclib-surgical-sampling"
SITE.mkdir(parents=True, exist_ok=True)


def strip(ax, x, vals, color, w=0.26, ms=1.8):
    xs = x + rng.uniform(-w / 2, w / 2, len(vals))
    ax.plot(xs, vals, "o", ms=ms, mfc=color, mec="none", alpha=0.75, ls="none", zorder=2)
    q1, med, q3 = np.percentile(vals, [25, 50, 75])
    ax.plot([x - 0.3, x + 0.3], [med, med], color=INK, lw=1.0, zorder=3)
    ax.plot([x, x], [q1, q3], color=INK, lw=0.6, zorder=3)


# =================================================== Figure 1 ======================================================
fig = new_figure(height_mm=104)

# ---- A: sampling designs ------------------------------------------------------------------------------------------
axA = mm_axes(fig, 4, 52, 60, 44)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
rows = [(9.0, "POETIC, untreated arm", [(1.0, "core"), (8.8, "surgery")], None),
        (7.3, "POETIC, aromatase inhibitor arm", [(1.0, "core"), (8.8, "surgery")], (6.4, 8.6, C_DRUG)),
        (5.6, "Edinburgh, untreated", [(1.0, "core"), (8.8, "surgery")], None),
        (3.9, "NeoPalAna", [(1.0, "core"), (3.2, "core"), (5.0, "core"), (8.8, "surgery")], None)]
for y, label, marks, drug in rows:
    axA.text(0.6, y + 0.45, label, fontsize=6, va="bottom", ha="left")
    axA.plot([0.8, 9.2], [y, y], color=PAL["mid"], lw=0.6, zorder=1)
    if drug:
        axA.add_patch(FancyBboxPatch((drug[0], y - 0.32), drug[1] - drug[0], 0.64, boxstyle="round,pad=0,rounding_size=0.25",
                                     fc=PAL["blue_light"], ec="none", zorder=0))
    for x, kind in marks:
        if kind == "core":
            axA.plot(x, y, "o", ms=4.0, mfc="white", mec=INK, mew=0.7, zorder=3)
        else:
            axA.plot(x, y, "s", ms=4.2, mfc=INK, mec=INK, zorder=3)
# NeoPalAna drugs: anastrozole from the first core, palbociclib added at the third
y = 3.9
axA.add_patch(FancyBboxPatch((1.2, y - 0.32), 7.4, 0.64, boxstyle="round,pad=0,rounding_size=0.25",
                             fc=PAL["blue_light"], ec="none", zorder=0))
axA.add_patch(FancyBboxPatch((3.4, y - 0.95), 4.0, 0.5, boxstyle="round,pad=0,rounding_size=0.22",
                             fc=PAL["magenta_light"], ec="none", zorder=0))
for x, lab in ((1.0, "Baseline"), (3.2, "C1D1"), (5.0, "C1D15"), (8.8, "Surgery")):
    axA.text(x, y - 1.1, lab, fontsize=5.5, ha="center", va="top")
h = [Line2D([], [], marker="o", ms=4.0, mfc="white", mec=INK, mew=0.7, ls="none", label="Biopsy"),
     Line2D([], [], marker="s", ms=4.2, mfc=INK, mec=INK, ls="none", label="Sample at surgery"),
     Line2D([], [], color=PAL["blue_light"], lw=4, label="Endocrine drug"),
     Line2D([], [], color=PAL["magenta_light"], lw=4, label="Palbociclib")]
axA.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 0.0), ncol=2, fontsize=5.5, columnspacing=1.0)
panel_letter(fig, axA, "A", dx_mm=-2, dy_mm=0.5)

# ---- B, C: POETIC arms --------------------------------------------------------------------------------------------
for k, (panel, letter, ylab) in enumerate((("TNF", "B", "TNF score change"), ("E2F", "C", "E2F score change"))):
    ax = mm_axes(fig, 78 + 24 * k, 58, 15, 34)
    for i, (cname, col) in enumerate((("poetic_none", C_UNT), ("poetic_ai", C_DRUG))):
        v = pairs[(pairs.contrast == cname) & (pairs.panel == panel)].change.values
        strip(ax, i, v, col)
    ax.axhline(0, color=INK, lw=0.4, ls=(0, (2, 2)), zorder=1)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["None", "AI"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(-1.0, 1.0)
    ax.set_yticks([-1, -0.5, 0, 0.5, 1])
    ax.set_yticklabels(["−1", "−0.5", "0", "0.5", "1"])
    ax.set_ylabel(ylab)
    ax.tick_params(axis="x", length=0)
    style_axes(ax)
    panel_letter(fig, ax, letter, dx_mm=-10, dy_mm=0.5)

# ---- D: NeoPalAna trajectories ------------------------------------------------------------------------------------
axD = mm_axes(fig, 135, 58, 34, 34)
order = ["Baseline", "C1D1", "C1D15", "Surgery"]
t = traj.drop_duplicates(["pid", "time"]).pivot(index="pid", columns="time", values="TNF").reindex(columns=order)
for pid_, row in t.iterrows():
    x = [i for i, k in enumerate(order) if pd.notna(row[k])]
    yv = [row[order[i]] for i in x]
    if len(x) > 1:
        axD.plot(x, yv, color=PAL["mid2"], lw=0.5, zorder=1)
med = [t[k].median() for k in order]
axD.plot(range(4), med, "o-", color=C_PALBO, ms=3.2, lw=1.2, zorder=3)
axD.set_xticks(range(4))
axD.set_xticklabels(order, fontsize=5.5)
axD.set_xlim(-0.3, 3.3)
axD.set_ylabel("TNF score (log ratio)")
axD.tick_params(axis="x", length=0)
style_axes(axD)
panel_letter(fig, axD, "D", dx_mm=-11, dy_mm=0.5)

# ---- E: standardized changes --------------------------------------------------------------------------------------
axE = mm_axes(fig, 50, 10, 119, 34)
items = [("edinburgh", "Edinburgh untreated\nbiopsy to surgery", C_UNT),
         ("poetic_none", "POETIC untreated\nbiopsy to surgery", C_UNT),
         ("poetic_ai", "POETIC 2 weeks AI\nbiopsy to surgery", C_DRUG),
         ("neo_anastrozole", "NeoPalAna anastrozole\nbiopsy to biopsy", C_DRUG),
         ("neo_palbo", "NeoPalAna 2 weeks\npalbociclib, biopsy to biopsy", C_PALBO),
         ("neo_surgery", "NeoPalAna palbociclib\nbiopsy to surgery", C_PALBO)]
for i, (cname, lab, col) in enumerate(items):
    yv = len(items) - 1 - i
    for panel, dy, mk in (("TNF", 0.14, "o"), ("IL6_IL1B", -0.14, "D")):
        r = con[(con.contrast == cname) & (con.panel == panel)].iloc[0]
        axE.plot([r.sd_lo, r.sd_hi], [yv + dy] * 2, color=col if col != C_UNT else PAL["ink2"], lw=0.8, zorder=2)
        if mk == "o":
            axE.plot(r.change_over_pre_sd, yv + dy, "o", ms=3.8, mfc=col, mec="white" if col != C_UNT else PAL["ink2"],
                     mew=0.4, zorder=3)
        else:
            axE.plot(r.change_over_pre_sd, yv + dy, "D", ms=3.0, mfc="white", mec=col if col != C_UNT else PAL["ink2"],
                     mew=0.8, zorder=3)
axE.axvline(0, color=INK, lw=0.4, zorder=1)
axE.set_yticks(range(len(items)))
axE.set_yticklabels([it[1] for it in items][::-1], fontsize=5.5)
axE.set_ylim(-0.6, len(items) - 0.4)
axE.set_xlim(-1.0, 3.5)
axE.set_xlabel("Change in score, in SDs of the earlier sample")
axE.tick_params(axis="y", length=0)
style_axes(axE)
axE.spines["left"].set_visible(False)
h = [Line2D([], [], marker="o", ms=3.8, mfc=PAL["ink2"], mec="white", ls="none", label="TNF pathway"),
     Line2D([], [], marker="D", ms=3.0, mfc="white", mec=PAL["ink2"], mew=0.8, ls="none", label=f"{gene('IL6')} and {gene('IL1B')}")]
axE.legend(handles=h, loc="upper right", fontsize=5.5)
panel_letter(fig, axE, "E", dx_mm=-46, dy_mm=0.5)

audit_text(fig)
save(fig, str(OUTF / "fig1"))
shutil.copyfile(OUTF / "fig1.png", SITE / "fig1.png")

# =================================================== Figure 2 ======================================================
fig = new_figure(height_mm=52)
refs = [("poetic_untreated", "POETIC untreated change", C_UNT), ("edinburgh_untreated", "Edinburgh untreated change", C_UNT),
        ("mcf7_palbo_d21", "MCF7, 21 days palbociclib", C_MODEL)]
for k, (ref, lab, col) in enumerate(refs):
    ax = mm_axes(fig, 13 + 38 * k, 11, 28, 34)
    ie = gc.ieg.values
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.plot(gc[ref][~ie], gc.neopalana_surgery[~ie], "o", ms=2.2, mfc=col if col != C_UNT else PAL["ink2"],
            mec="none", alpha=0.7, ls="none", zorder=2)
    ax.plot(gc[ref][ie], gc.neopalana_surgery[ie], "o", ms=2.6, mfc="white", mec=C_PALBO, mew=0.7, ls="none", zorder=3)
    ax.set_xlabel(lab)
    if k == 0:
        ax.set_ylabel("NeoPalAna change at surgery")
    style_axes(ax)
    panel_letter(fig, ax, "ABC"[k], dx_mm=-10 if k == 0 else -6, dy_mm=0.5)
    if k == 2:
        pass
    if k == 0:
        h = [Line2D([], [], marker="o", ms=2.6, mfc="white", mec=C_PALBO, mew=0.7, ls="none", label="Immediate-early gene")]
        ax.legend(handles=h, loc="upper left", fontsize=5.5)

axD = mm_axes(fig, 141, 11, 28, 34)
labs = [("poetic_untreated", "POETIC untreated", C_UNT), ("edinburgh_untreated", "Edinburgh untreated", C_UNT),
        ("poetic_ai", "POETIC AI", C_DRUG), ("mcf7_palbo_d21", "MCF7 palbociclib", C_MODEL),
        ("mcf7_palbo_fulv_d18", "MCF7 palbo + fulv", C_MODEL), ("mcf7_doxo_d14", "MCF7 doxorubicin", C_MODEL)]
for i, (ref, lab, col) in enumerate(labs):
    yv = len(labs) - 1 - i
    a, b = N["rho_all"][ref], N["rho_no_ieg"][ref]
    axD.plot([a, b], [yv, yv], color=PAL["light"], lw=1.2, zorder=1)
    axD.plot(a, yv, "o", ms=3.6, mfc=col if col != C_UNT else PAL["ink2"], mec="white", mew=0.3, zorder=3)
    axD.plot(b, yv, "o", ms=3.2, mfc="white", mec=col if col != C_UNT else PAL["ink2"], mew=0.8, zorder=3)
axD.axvline(0, color=INK, lw=0.4)
axD.set_yticks(range(len(labs)))
axD.set_yticklabels([l[1] for l in labs][::-1], fontsize=5.5)
axD.set_xlim(-0.35, 0.7)
axD.set_ylim(-0.6, len(labs) - 0.4)
axD.set_xlabel("Spearman correlation")
axD.tick_params(axis="y", length=0)
style_axes(axD)
axD.spines["left"].set_visible(False)
panel_letter(fig, axD, "D", dx_mm=-26, dy_mm=0.5)
audit_text(fig)
save(fig, str(OUTF / "fig2"))
shutil.copyfile(OUTF / "fig2.png", SITE / "fig2.png")
