"""Figure 2 for il13ra2-colitis: IL13RA2 after induction therapy, and how closely it follows inflammation.
Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and site/assets/figures/il13ra2-colitis/fig2.png.

    python3 -I analysis/il13ra2-colitis/04_fig2.py
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = REPO / "analysis" / "il13ra2-colitis"
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "il13ra2-colitis" / "fig2.png"
C_NR, C_R, C_CTRL = PAL["magenta"], PAL["dusty"], PAL["mid"]
C_IL, C_S8 = PAL["magenta"], PAL["violet"]

N = json.load(open(HERE / "numbers.json"))
S = pd.read_csv(RES / "samples.tsv", sep="\t")
C = pd.read_csv(RES / "contrasts.tsv", sep="\t")
rng = np.random.default_rng(11)

fig = new_figure(height_mm=63)
Y0, H = 10.5, 47

# ------------------------------------------------------------------ A: follow-up biopsies by response, four cohorts
axA = mm_axes(fig, 13, Y0, 52, H)
style_axes(axA)
cohorts = [("GSE16879", "infliximab\nLeuven"), ("GSE23597", "infliximab\nACT1"), ("GSE73661", "vedolizumab"),
           ("GSE92415", "golimumab")]
xt, xl = [], []
for k, (gse, lab) in enumerate(cohorts):
    d = S[S.cohort == gse]
    ref = d[d.group == "R"].IL13RA2.median()
    groups = [g for g in ["control", "R", "NR"] if (d.group == g).any()]
    offs = {3: [-0.3, 0, 0.3], 2: [-0.17, 0.17]}[len(groups)]
    for g, o in zip(groups, offs):
        v = d[d.group == g].IL13RA2.values - ref
        col = {"control": C_CTRL, "R": C_R, "NR": C_NR}[g]
        axA.scatter(k + o + rng.uniform(-0.06, 0.06, len(v)), v, s=4, color=col, lw=0, zorder=2)
        axA.plot([k + o - 0.1, k + o + 0.1], [np.median(v)] * 2, color=INK, lw=0.8, zorder=3)
    xt.append(k)
    xl.append(lab)
axA.axhline(0, color=INK, lw=0.4, ls=(0, (3, 2)), zorder=1)
axA.set_xticks(xt)
axA.set_xticklabels(xl, linespacing=1.1)
axA.set_xlim(-0.5, len(cohorts) - 0.5)
axA.set_ylabel(f"{gene('IL13RA2')}, log2 difference\nfrom responder median", linespacing=1.1)
handles = [Line2D([], [], ls="none", marker="o", ms=3, color=c, label=l)
           for c, l in [(C_CTRL, "healthy control"), (C_R, "responder"), (C_NR, "non-responder")]]
axA.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.47, 1.06), ncol=1)
panel_letter(fig, axA, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: AUROC, IL13RA2 against S100A8
axB = mm_axes(fig, 92, Y0, 30, H)
style_axes(axB)
rows = [("GSE206285_UC_vs_healthy", "UC vs healthy"),
        ("GSE16879_IFX_after", "infliximab, Leuven"), ("GSE23597_IFX_w8", "infliximab, ACT1"),
        ("GSE73661_VDZ_w6", "vedolizumab"), ("GSE92415_GOL_week6", "golimumab"),
        ("GSE206285_healing_pooled", "no healing, baseline")]
for i, (coh, lab) in enumerate(rows):
    y = len(rows) - 1 - i
    a = C[(C.cohort == coh) & (C.measure == "IL13RA2")].iloc[0]
    b = C[(C.cohort == coh) & (C.measure == "S100A8")].iloc[0]
    if np.isfinite(a.lo):
        axB.plot([a.lo, a.hi], [y + 0.12] * 2, color=C_IL, lw=0.7)
    axB.plot(a.auc, y + 0.12, "o", ms=3.2, color=C_IL)
    axB.plot(b.auc, y - 0.12, "D", ms=2.8, color=C_S8)
axB.axvline(0.5, color=INK, lw=0.4, ls=(0, (3, 2)))
axB.set_yticks(range(len(rows)))
axB.set_yticklabels([r[1] for r in rows][::-1])
axB.set_ylim(-0.6, len(rows) - 0.4)
axB.set_xlim(0.45, 1.02)
axB.set_xticks([0.5, 0.75, 1.0])
axB.set_xlabel("AUROC")
handles = [Line2D([], [], ls="none", marker="o", ms=3, color=C_IL, label=gene("IL13RA2")),
           Line2D([], [], ls="none", marker="D", ms=2.8, color=C_S8, label=gene("S100A8"))]
axB.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.08, 1.0))
panel_letter(fig, axB, "B", dx_mm=-27)

# ------------------------------------------------------------------ C: follow-up contrast, raw and adjusted
axC = mm_axes(fig, 145, Y0, 24, H)
style_axes(axC)
crow = [("GSE16879_IFX_after", "infliximab, Leuven"), ("GSE23597_IFX_w8", "infliximab, ACT1"),
        ("GSE73661_VDZ_w6", "vedolizumab"), ("GSE92415_GOL_week6", "golimumab"),
        ("GSE16879_IFX_before", "Leuven, before")]
for i, (coh, lab) in enumerate(crow):
    y = len(crow) - 1 - i
    raw = C[(C.cohort == coh) & (C.measure == "IL13RA2")].iloc[0]
    adj = C[(C.cohort == coh) & (C.measure == "IL13RA2_adjusted")].iloc[0]
    axC.plot(raw["diff"], y + 0.13, "o", ms=3.2, mfc="white", mec=INK, mew=0.6)
    axC.plot([adj.lo, adj.hi], [y - 0.13] * 2, color=C_IL, lw=0.7)
    axC.plot(adj["diff"], y - 0.13, "o", ms=3.2, color=C_IL)
axC.axvline(0, color=INK, lw=0.4, ls=(0, (3, 2)))
axC.set_yticks(range(len(crow)))
axC.set_yticklabels([r[1] for r in crow][::-1])
axC.set_ylim(-0.6, len(crow) - 0.4)
axC.set_xlim(-2, 4.5)
axC.set_xticks([-2, 0, 2, 4])
axC.set_xlabel(f"{gene('IL13RA2')}, NR − R (log2)")
handles = [Line2D([], [], ls="none", marker="o", ms=3, mfc="white", mec=INK, mew=0.6, label="raw"),
           Line2D([], [], ls="none", marker="o", ms=3, color=C_IL, label="adjusted")]
axC.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.05, 1.08))
panel_letter(fig, axC, "C", dx_mm=-25)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, SITE)
