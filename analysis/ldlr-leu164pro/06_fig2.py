"""Figure 2: the severe-competition cutoff does not separate ClinVar classes, but among the uncertain alleles it flags,
only Leu164Pro scores in the damaging tail of the prime-editing screen; the group-level signal is modest."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())
grp = pd.read_csv(RES / "clinvar_groups.tsv", sep="\t", keep_default_na=False)
ed = pd.read_csv(RES / "editing_scores.tsv", sep="\t")
flag = pd.read_csv(RES / "flagged_vus.tsv", sep="\t")
G, LOW = 0.75, 0.25
HI = PAL["magenta"]
THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
         "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
         "Tyr": "Y", "Val": "V"}


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def ecdf(v):
    v = np.sort(np.asarray(v))
    return np.concatenate([[v[0]], v]), np.concatenate([[0], np.arange(1, len(v) + 1) / len(v)])


fig = new_figure(height_mm=96)

# A: share of map-retained variants with a severe competition defect, by ClinVar class, with Wilson 95% intervals
ax = mm_axes(fig, 40, 54, 40, 34)
style_axes(ax)
order = [("P", "Pathogenic or likely pathogenic"), ("B", "Benign or likely benign"), ("U", "Uncertain significance"),
         ("C", "Conflicting"), ("S", "Synonymous"), ("M", "All missense")]
for i, (lab, name) in enumerate(order):
    r = grp[grp["label"] == lab].iloc[0]
    k, n = int(r["low"]), int(r["retained"])
    lo, hi = wilson(k, n)
    y = len(order) - 1 - i
    col = {"P": PAL["mid"], "B": PAL["sage"], "U": PAL["blue"], "C": PAL["lavender"], "S": PAL["light"],
           "M": PAL["mid2"]}[lab]
    ax.barh(y, 100 * k / n, height=0.62, color=col, lw=0, zorder=2)
    ax.plot([100 * lo, 100 * hi], [y, y], color=PAL["ink"], lw=0.6, zorder=3)
    ax.text(100 * hi + 1.2, y, f"{k}/{n:,}", va="center", fontsize=6)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([o[1] for o in order][::-1])
ax.set_xlim(0, 50)
ax.set_ylim(-0.6, len(order) - 0.4)
ax.set_xlabel("Retained variants with uptake with VLDL < 0.25 (%)")
panel_letter(fig, ax, "A", dx_mm=-37)

# B: prime-editing scores of the ten uncertain alleles the cutoff flags; three are not scored in the screen
ax = mm_axes(fig, 102, 54, 66, 34)
style_axes(ax)
v = ed["pe_hct116"].dropna()
q10 = float(np.quantile(v, 0.10))
pm = ed.loc[ed["cs_simple"] == "p", "pe_hct116"].median()
ax.axvspan(v.min() - 1, q10, color=PAL["faint"], lw=0, zorder=0)
ax.axvline(pm, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=1)
scored = []
for f in flag["vid1"]:
    val = ed.loc[ed["vid1"] == f, "pe_hct116"]
    if len(val) and pd.notna(val.iloc[0]):
        scored.append((f, float(val.iloc[0])))
scored.sort(key=lambda t: t[1])
names = []
for y, (f, val) in enumerate(scored):
    h = flag.loc[flag["vid1"] == f, "hgvs_pro"].iloc[0].replace("p.", "")
    names.append(h)
    ax.plot([0, val], [y, y], color=PAL["mid"], lw=0.6, zorder=2)
    ax.plot(val, y, "o", ms=3.4, color=HI if f == "L164P" else PAL["blue"], mec="none", zorder=3)
ax.set_yticks(range(len(scored)))
ax.set_yticklabels(names)
ax.set_ylim(-1.3, len(scored) - 0.3)
ax.set_xlim(-3.2, 1.6)
ax.set_xlabel("HCT116 prime editing score")
ax.text(q10 - 0.08, len(scored) - 0.45, "Bottom decile\nof missense", ha="right", va="top", fontsize=5)
ax.text(pm + 0.08, len(scored) - 0.45, "P/LP median", ha="left", va="top", fontsize=5)
missing = [flag.loc[flag["vid1"] == f, "hgvs_pro"].iloc[0].replace("p.", "") for f in flag["vid1"]
           if f not in dict(scored)]
ax.text(0.98, 0.03, "Not scored: " + ", ".join(missing), transform=ax.transAxes, ha="right", va="bottom", fontsize=5,
        bbox=dict(fc="white", ec="none", pad=0.6), zorder=5)
panel_letter(fig, ax, "B", dx_mm=-17)

# C, D: prime-editing score distributions; C tests the competition-defect group among retained variants,
# D is the positive control (standard uptake loss versus normal uptake)
x = ed.dropna(subset=["pe_hct116"])
xr = x.dropna(subset=["uptake", "surface", "vldl"])
xr = xr[(xr["uptake"] > G) & (xr["surface"] > G)]
panels = [("C", 14, xr[xr["vldl"] < LOW]["pe_hct116"], xr[xr["vldl"] >= LOW]["pe_hct116"],
           "Uptake with VLDL < 0.25", "Uptake with VLDL ≥ 0.25", N["group"]["auc"], "Retained in the standard assay"),
          ("D", 102, x[x["uptake"] < LOW]["pe_hct116"], x[x["uptake"] > G]["pe_hct116"],
           "Standard uptake < 0.25", "Standard uptake > 0.75", N["group"]["posctrl_auc"], "Positive control")]
for letter, x0, a, b, la, lb, auc, title in panels:
    ax = mm_axes(fig, x0, 10, 56, 30)
    style_axes(ax)
    xa, ya = ecdf(a)
    xb, yb = ecdf(b)
    ax.step(xb, yb, where="post", color=PAL["mid"], lw=0.9, zorder=2)
    ax.step(xa, ya, where="post", color=HI, lw=0.9, zorder=3)
    ax.set_xlim(-6, 6.5)   # every plotted score (-5.73 to 6.23) lies inside
    ax.set_xticks([-6, -4, -2, 0, 2, 4, 6])
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("HCT116 prime editing score")
    ax.set_ylabel("Cumulative fraction")
    ax.text(0.03, 0.97, title, transform=ax.transAxes, ha="left", va="top", fontsize=6)
    ax.text(0.03, 0.86, f"AUC {auc}", transform=ax.transAxes, ha="left", va="top", fontsize=6)
    ax.plot([0.60, 0.66], [0.25, 0.25], color=HI, lw=0.9, transform=ax.transAxes)
    ax.text(0.68, 0.25, f"{la} (n = {len(a):,})", transform=ax.transAxes, va="center", fontsize=5)
    ax.plot([0.60, 0.66], [0.13, 0.13], color=PAL["mid"], lw=0.9, transform=ax.transAxes)
    ax.text(0.68, 0.13, f"{lb} (n = {len(b):,})", transform=ax.transAxes, va="center", fontsize=5)
    panel_letter(fig, ax, letter, dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
