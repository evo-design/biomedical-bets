"""Figure 1: in cortical excitatory neurons, perinatal expression change runs against adult aging change while
child-to-teen change runs with it, more in upper and middle layers than in deep layers; astrocytes do not reverse."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
import figstyle as fs  # noqa: E402

R = HERE / "results"
C = pd.read_csv(R / "correlations.tsv", sep="\t")
WB = pd.read_csv(R / "window_bootstrap.tsv", sep="\t")
GC = pd.read_csv(R / "ex_gene_contrasts.tsv", sep="\t")
P = fs.PAL
PRE, TEEN, MID = P["magenta"], P["blue"], P["mid"]

fig = fs.new_figure(60)
Y0, H = 15, 37

# ---------------- A: binned developmental change against the aging statistic
axA = fs.mm_axes(fig, 14, Y0, 29, H)
q = pd.qcut(GC.t_AVG, 10, labels=False)
xm = GC.t_AVG.groupby(q).median()
for col, c, lab in [("Pre_Inf", PRE, "Prenatal to infant"), ("Child_Teen", TEEN, "Child to teen")]:
    y = GC[col] - GC[col].mean()
    m = y.groupby(q).mean()
    se = y.groupby(q).std() / np.sqrt(y.groupby(q).size())
    axA.fill_between(xm, m - 1.96 * se, m + 1.96 * se, color=c, alpha=0.25, lw=0)
    axA.plot(xm, m, color=c, lw=0.9, marker="o", ms=2.2, label=lab)
axA.axhline(0, color=P["ink2"], lw=0.5, ls=(0, (2, 2)))
axA.axvline(0, color=P["mid2"], lw=0.5)
axA.set_xlabel("Aging t in adult cortex (decile median)")
axA.set_ylabel("Excitatory-neuron change (log2, centered)")
axA.legend(loc="lower left", fontsize=6, handlelength=1.2, borderaxespad=0.1)
fs.style_axes(axA)
fs.panel_letter(fig, axA, "A", dx_mm=-14)

# ---------------- B: partial correlation by cell class and window (all cohorts)
axB = fs.mm_axes(fig, 54, Y0, 38, H)
classes = [("Ex", "Excitatory"), ("In", "Inhibitory"), ("Astro", "Astrocytes"), ("Oligo", "Oligodendrocytes"),
           ("Micro", "Microglia")]
wins = [("Pre->Inf", PRE, "Prenatal to infant"), ("Inf->Child", MID, "Infant to child"), ("Child->Teen", TEEN, "Child to teen")]
A = C[(C.subset == "ALL") & (C.ref == "t_AVG")].set_index(["cls", "window"])
w = 0.26
for j, (win, col, lab) in enumerate(wins):
    for i, (k, _) in enumerate(classes):
        if (k, win) not in A.index:
            continue
        axB.bar(i + (j - 1) * w, A.loc[(k, win), "rho_partial"], width=w * 0.92, color=col, lw=0,
                label=lab if i == 0 else None)
axB.axhline(0, color=fs.INK, lw=0.5)
axB.set_xticks(range(len(classes)))
axB.set_xticklabels([c[1] for c in classes], rotation=45, ha="right", rotation_mode="anchor")
axB.set_xlim(-0.6, len(classes) - 0.4)
axB.set_ylabel("Correlation with aging (partial ρ)")
axB.legend(loc="lower right", fontsize=6, handlelength=1.0, borderaxespad=0.1)
fs.style_axes(axB)
fs.panel_letter(fig, axB, "B", dx_mm=-11)

# ---------------- C: donor bootstrap intervals by cohort
axC = fs.mm_axes(fig, 108, Y0, 24, H)
cohorts = [("ALL", "All"), ("Velmeshev_v2", "Velmeshev"), ("Herring_v3", "Herring")]
items = [("Ex", "Pre->Inf", PRE, "Excitatory, prenatal to infant"), ("Ex", "Child->Teen", TEEN, "Excitatory, child to teen"),
         ("Astro", "Pre->Inf", P["sage"], "Astrocytes, prenatal to infant")]
W = WB.set_index(["subset", "cls", "window"])
yt, yl = [], []
y = 0
for sname, slab in cohorts:
    for k, win, col, lab in items:
        r = W.loc[(sname, k, win)]
        axC.plot([r.ci_lo, r.ci_hi], [y, y], color=col, lw=0.9, solid_capstyle="butt",
                 marker="o", ms=0, label=lab if sname == "ALL" else None)
        axC.scatter([r.rho_partial_tAVG], [y], s=9, color=col, lw=0, zorder=3)
        y -= 1
    yt.append(y + 2)
    yl.append(slab)
    y -= 0.8
axC.axvline(0, color=P["ink2"], lw=0.5, ls=(0, (2, 2)))
axC.set_yticks(yt)
axC.set_yticklabels(yl)
axC.set_xlabel("Partial ρ with aging")
axC.set_xlim(-0.35, 0.38)
axC.legend(loc="lower left", bbox_to_anchor=(-0.375, 1.0), fontsize=5.5, handlelength=1.0, handletextpad=0.4,
           labelspacing=0.2, borderaxespad=0.1)
fs.style_axes(axC)
fs.panel_letter(fig, axC, "C", dx_mm=-15)

# ---------------- D: laminar groups, child to teen
axD = fs.mm_axes(fig, 141, Y0, 29, H)
layers = [("Ex_L23", "L2/3", P["blue_dark"]), ("Ex_L4", "L4", P["blue"]), ("Ex_L56", "L5/6", P["blue_light"])]
CT = C[(C.window == "Child->Teen") & (C.ref == "t_AVG")].set_index(["subset", "cls"])
for i, (sname, slab) in enumerate(cohorts):
    for j, (k, lab, col) in enumerate(layers):
        x = i + (j - 1) * 0.24
        v = CT.loc[(sname, k), "rho_partial"]
        if (sname, k, "Child->Teen") in W.index:
            r = W.loc[(sname, k, "Child->Teen")]
            axD.plot([x, x], [r.ci_lo, r.ci_hi], color=col, lw=0.9, solid_capstyle="butt")
        axD.scatter([x], [v], s=10, color=col, lw=0.3, edgecolor=fs.INK if col == P["blue_light"] else col, zorder=3,
                    label=lab if i == 0 else None)
axD.axhline(0, color=P["ink2"], lw=0.5, ls=(0, (2, 2)))
axD.set_xticks(range(len(cohorts)))
axD.set_xticklabels([c[1] for c in cohorts])
axD.set_xlim(-0.55, len(cohorts) - 0.45)
axD.set_ylabel("Child to teen, partial ρ with aging")
axD.legend(loc="upper center", bbox_to_anchor=(0.5, 1.16), ncol=3, fontsize=6, handletextpad=0.1, columnspacing=0.6)
fs.style_axes(axD)
fs.panel_letter(fig, axD, "D", dx_mm=-11)

fs.audit_text(fig)
out = HERE / "figures" / "fig1"
fs.save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "cortex-aging-windows"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
