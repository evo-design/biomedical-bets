#!/usr/bin/env python3
"""Figure 2: Y-null cells across normal epithelia of men, and where the activator antigen sits in oesophagus.

Reads results/ tables only. Writes figures/fig2.{pdf,png} and site/assets/figures/y-loss-normal-tissue/fig2.png.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

R = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "y-loss-normal-tissue" / "fig2.png"
MIN_DEEP = 50  # deep-cell share shown only where at least this many deeply sequenced cells exist

ts = pd.read_csv(R / "tissues.tsv", sep="\t")
pdn = pd.read_csv(R / "oes_per_donor.tsv", sep="\t")
dc = pd.read_csv(R / "oes_deep_calls.tsv", sep="\t")
stt = pd.read_csv(R / "oes_states.tsv", sep="\t")

NAME = {"anterior part of tongue": "tongue, anterior", "posterior part of tongue": "tongue, posterior",
        "bladder organ": "bladder", "exocrine pancreas": "pancreas", "prostate gland": "prostate",
        "sublingual gland": "sublingual gland", "parotid gland": "parotid gland", "colon epithelium": "colon",
        "cornea": "cornea", "liver": "liver", "lung": "lung"}
rows = []
DECADE = {"seventh": "60s", "eighth": "70s", "sixth": "50s"}


def age_label(stage, age):
    for k, v in DECADE.items():
        if str(stage).startswith(k + " decade"):
            return v
    return f"{int(age)} y"


for r in ts.itertuples():
    rows.append({"label": f"{NAME[r.tissue]}, {age_label(r.stage, r.age)} ({r.donor})", "f": r.f_ct, "lo": r.lo_ct, "hi": r.hi_ct,
                 "n_deep": r.n_deep, "deep_zero": r.n_deep_zero, "deep_exp": r.deep_expected_zero, "oes": False})
for d in ("362C", "367C"):
    p = pdn[(pdn.scheme == "donor_state") & (pdn.donor == d) & (pdn["null"] == "exact")].iloc[0]
    q = dc[(dc.by == "donor_id") & (dc.value == d)].iloc[0]
    rows.append({"label": f"esophagus, 60s ({d})", "f": p.f, "lo": p.lo, "hi": p.hi, "n_deep": q.n,
                 "deep_zero": q.n_zero, "deep_exp": q.expected_zero, "oes": True})
T = pd.DataFrame(rows).sort_values(["f", "hi"], ascending=[True, True]).reset_index(drop=True)
n = len(T)

fig = new_figure(height_mm=76)

# ------------------------------------------------------------------ A: Y-null share by tissue sample
axA = mm_axes(fig, 44, 13, 46, 58)
style_axes(axA)
for i, r in T.iterrows():
    col = PAL["magenta"] if r.oes else PAL["violet"]
    axA.plot([100 * r.lo, 100 * r.hi], [i, i], color=col, lw=0.8, zorder=2)
    axA.plot(100 * r.f, i, "o", ms=3.2, color=col, mec="white", mew=0.4, zorder=3)
axA.set_yticks(range(n))
axA.set_yticklabels(T.label)
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.axvline(1, color=PAL["mid"], lw=0.6, ls=(0, (2, 1.5)), zorder=1)
axA.set_xlim(-0.1, 3.6)
axA.set_ylim(-0.7, n - 0.3)
axA.set_xlabel("Y-null cells (%)")
panel_letter(fig, axA, "A", dx_mm=-43)

# ------------------------------------------------------------------ B: Y-silent cells among deeply sequenced cells
axB = mm_axes(fig, 95, 13, 30, 58)
style_axes(axB)
bmax = 0.0
for i, r in T.iterrows():
    if r.n_deep < MIN_DEEP:
        continue
    col = PAL["magenta"] if r.oes else PAL["violet"]
    axB.barh(i, 1000 * r.deep_zero / r.n_deep, height=0.62, color=col, lw=0, zorder=2)
    axB.plot([1000 * r.deep_exp / r.n_deep] * 2, [i - 0.36, i + 0.36], color=INK, lw=0.8, zorder=3)
    bmax = max(bmax, 1000 * r.deep_zero / r.n_deep, 1000 * r.deep_exp / r.n_deep)
axB.set_yticks(range(n))
axB.set_yticklabels([])
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_ylim(-0.7, n - 0.3)
axB.set_xlim(0, 1.04 * bmax)   # from the data, so that no bar is cut off
axB.set_xlabel("Y-silent cells per\n1,000 deep cells")
panel_letter(fig, axB, "B", dx_mm=-3)

# ------------------------------------------------------------------ C, D: oesophageal cell states
order = ["basal", "dividing", "suprabasal", "stratified", "upper"]
S = stt.set_index("state").reindex(order)
yy = np.arange(len(order))[::-1]
axC = mm_axes(fig, 146, 45, 24, 26)
style_axes(axC)
axC.barh(yy, 100 * S.act, height=0.62, color=PAL["blue"], lw=0)
axC.set_yticks(yy)
axC.set_yticklabels(order)
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_xlim(0, 100)
axC.set_xlabel(f"Cells with {gene('CEACAM5')} or\n{gene('MSLN')} RNA (%)")
panel_letter(fig, axC, "C", dx_mm=-21)
axD = mm_axes(fig, 146, 13, 24, 20)
style_axes(axD)
axD.barh(yy, 1e4 * S.lam_y, height=0.62, color=PAL["magenta"], lw=0)
axD.set_yticks(yy)
axD.set_yticklabels(order)
axD.tick_params(axis="y", length=0)
axD.spines["left"].set_visible(False)
axD.set_xlim(0, 11)
axD.set_xlabel("Y UMIs per 10,000 UMIs")
panel_letter(fig, axD, "D", dx_mm=-21)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
