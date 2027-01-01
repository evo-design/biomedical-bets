"""Figure 1: the lining score's apparent prediction of TNF-blocker response is matched by non-lining measures and does
not carry to an independent cohort (reads results/ and numbers.json)."""
import json
import shutil
import sys

import matplotlib.lines as mlines
import numpy as np
import pandas as pd

from common import HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
sc = pd.read_csv(RES / "gse198520_scores.tsv", sep="\t", index_col=0)
ext = pd.read_csv(RES / "external_scores.tsv", sep="\t", index_col=0)
GOOD, NON = PAL["magenta"], PAL["blue"]
pre = sc[(sc.visit == "pre") & sc.status.isin(["Responder", "Non-Responder"])]
rng = np.random.default_rng(7)  # horizontal jitter only


def strips(ax, groups, x0, width=0.28):
    for i, (vals, col) in enumerate(groups):
        x = x0 + i * 0.42 + rng.uniform(-width / 2, width / 2, len(vals))
        ax.scatter(x, vals, s=6, color=col, lw=0, zorder=3)
        ax.plot([x0 + i * 0.42 - 0.17, x0 + i * 0.42 + 0.17], [np.median(vals)] * 2, color=PAL["ink"], lw=0.8, zorder=4)


fig = new_figure(height_mm=104)
G = N["gse198520"]

# ---------------- A: scores by response group ----------------
ax = mm_axes(fig, 12, 60, 36, 38)
style_axes(ax)
for j, col in enumerate(["lining", "housekeeping"]):
    strips(ax, [(pre.loc[pre.status == "Responder", col], GOOD), (pre.loc[pre.status == "Non-Responder", col], NON)], j * 1.2)
ax.set_xticks([0.21, 1.41])
ax.set_xticklabels(["lining\ngenes", "housekeeping\ngenes"])
ax.set_xlim(-0.35, 2.0)
ax.set_ylim(0, 1.05)
ax.set_ylabel("Score (mean percentile rank)")
ax.legend(handles=[mlines.Line2D([], [], ls="", marker="o", ms=2.5, color=GOOD, label="good"),
                   mlines.Line2D([], [], ls="", marker="o", ms=2.5, color=NON, label="none")],
          loc="lower left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0, ncol=2, columnspacing=0.6)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------- B: AUC of lining and non-lining measures, same biopsies ----------------
ax = mm_axes(fig, 80, 60, 34, 38)
style_axes(ax)
sg, C = G["single_gene_pre"], N["composition"]
items = [("lining score", G["lining_pre"], PAL["magenta"]),
         ("lining, composition removed", C["adjusted_both"], PAL["magenta_light"]),
         ("housekeeping score", G["housekeeping_pre"], PAL["mid"]),
         ("ACTB", sg["ACTB"], PAL["mid"]), ("GAPDH", sg["GAPDH"], PAL["mid"]), ("FN1", sg["FN1"], PAL["mid"]),
         ("library size", C["loglib_pre"], PAL["violet_mid"]), ("rRNA-rich read share", C["frac_pre"], PAL["violet_mid"])]
y = np.arange(len(items))[::-1]
for yi, (lab, v, col) in zip(y, items):
    ax.plot([0.5, v], [yi, yi], color=PAL["light"], lw=1.0, zorder=1)
    ax.scatter([v], [yi], s=14, color=col, lw=0, zorder=3)
ax.axvline(0.5, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_yticks(y)
ax.set_yticklabels([i[0] for i in items])
for t, (lab, _, _) in zip(ax.get_yticklabels(), items):
    if lab in ("ACTB", "GAPDH", "FN1"):
        t.set_style("italic")
ax.set_xlim(0.45, 1.0)
ax.set_ylim(-0.6, len(items) - 0.4)
ax.set_xlabel("AUC, good vs no response")
panel_letter(fig, ax, "B", dx_mm=-30)

# ---------------- C: every gene's AUC against its abundance ----------------
ax = mm_axes(fig, 128, 60, 40, 38)
style_axes(ax)
ga = pd.read_csv(RES / "gene_auc.tsv", sep="\t", index_col=0)
ax.scatter(ga.abundance_rank, ga.auc, s=0.8, color=PAL["mid"], lw=0, alpha=0.5, rasterized=True)
for gname in ["PRG4", "CLU", "CD55", "CLIC5", "HBEGF"]:
    ax.scatter(ga.loc[gname, "abundance_rank"], ga.loc[gname, "auc"], s=9, color=GOOD, lw=0, zorder=3)
for gname in ["ACTB", "GAPDH", "RPLP0", "PPIA", "HPRT1"]:
    ax.scatter(ga.loc[gname, "abundance_rank"], ga.loc[gname, "auc"], s=9, color=PAL["ink2"], lw=0, zorder=3)
ax.axhline(0.5, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(0.8, 3e4)
ax.set_ylim(0, 1)
ax.set_xlabel("Gene abundance rank (1 = highest)")
ax.set_ylabel("AUC, good vs no response")
ax.legend(handles=[mlines.Line2D([], [], ls="", marker="o", ms=2.5, color=GOOD, label="lining"),
                   mlines.Line2D([], [], ls="", marker="o", ms=2.5, color=PAL["ink2"], label="housekeeping")],
          loc="lower left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0, ncol=2, columnspacing=0.6)
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D: lining score vs composition ----------------
ax = mm_axes(fig, 12, 12, 36, 34)
style_axes(ax)
for st, col in [("Responder", GOOD), ("Non-Responder", NON)]:
    d = pre[pre.status == st]
    ax.scatter(100 * d.ncbi_nonshared_frac_matched, d.lining, s=7, color=col, lw=0)
ax.set_xlabel("Recount reads outside the\ndeposited genes (%)")
ax.set_ylabel("Lining score")
ax.set_ylim(0, 1.05)
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------- E: same biopsies, different library definitions ----------------
ax = mm_axes(fig, 66, 12, 34, 34)
style_axes(ax)
T = N["ncbi_table"]
vals = [("deposited\ntable", G["lining_pre"]), ("recount,\nshared\ngenes", T["shared_post"]),
        ("recount,\nnamed\ngenes", T["whole_post"])]
ax.bar(range(3), [v for _, v in vals], width=0.6, color=[PAL["magenta"], PAL["violet_mid"], PAL["violet_mid"]], lw=0)
ax.axhline(0.5, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xticks(range(3))
ax.set_xticklabels([v[0] for v in vals])
ax.set_ylim(0, 1)
ax.set_ylabel("Lining score AUC")
panel_letter(fig, ax, "E", dx_mm=-10)

# ---------------- F: external cohorts ----------------
ax = mm_axes(fig, 120, 12, 48, 34)
style_axes(ax)
for j, acc in enumerate(["GSE21537", "GSE47726"]):
    e = ext[ext.cohort == acc]
    strips(ax, [(e.loc[e.label == "good", "lining"].dropna(), GOOD), (e.loc[e.label == "non", "lining"].dropna(), NON)],
           j * 1.2)
ax.set_xticks([0.21, 1.41])
ax.set_xticklabels(["GSE21537\ninfliximab", "GSE47726\nanti-TNF"])
ax.set_xlim(-0.35, 2.0)
ax.set_ylim(0, 1.05)
ax.set_ylabel("Lining score")
panel_letter(fig, ax, "F", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
