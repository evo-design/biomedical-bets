"""Figure 1: substitutions at glucokinase Arg63 lose GKRP binding while keeping activity and abundance, more
selectively than at any other residue."""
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
sc = pd.read_csv(RES / "gck_scores.tsv", sep="\t")
win = pd.read_csv(RES / "window.tsv", sep="\t")
rk = pd.read_csv(RES / "site_ranking.tsv", sep="\t")
sens = pd.read_csv(RES / "sensitivity.tsv", sep="\t")
A_GATE, B_GATE, LOW = 0.65, 0.75, 0.25
HI, OTHER = PAL["magenta"], PAL["blue"]
rng = np.random.default_rng(7)
ONE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
       "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V"}

fig = new_figure(height_mm=104)

# A: interaction scores of every substitution at residues 58-68; retained (activity and abundance gates) filled
ax = mm_axes(fig, 11, 60, 92, 38)
style_axes(ax)
labels = []
for i, pos in enumerate(range(58, 69)):
    s = win[win["pos"] == pos]
    labels.append(f"{s['wt'].iloc[0]}{pos}")
    x = i + rng.uniform(-0.28, 0.28, len(s))
    ret = s["retained"].values
    col = HI if pos == 63 else OTHER
    ax.scatter(x[~ret], s["interaction"].values[~ret], s=5, facecolors="none", edgecolors=PAL["mid"], lw=0.4, zorder=2)
    ax.scatter(x[ret], s["interaction"].values[ret], s=7, color=col, lw=0, zorder=3)
ax.axhline(LOW, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.axhline(1, color=PAL["mid"], lw=0.5, ls=(0, (1, 1.5)), zorder=1)
ax.set_xticks(range(11))
ax.set_xticklabels(labels)
ax.set_xlim(-0.6, 10.6)
ax.set_ylim(-0.75, 2.25)
ax.set_ylabel("GKRP interaction score")
ax.text(-0.5, LOW + 0.04, "0.25", ha="left", va="bottom", fontsize=6)
ax.scatter([0.05], [1.93], s=7, color=OTHER, lw=0, transform=ax.get_yaxis_transform(), clip_on=False)
ax.text(0.075, 1.93, "Activity and abundance retained", transform=ax.get_yaxis_transform(), fontsize=6, va="center")
ax.scatter([0.05], [1.73], s=5, facecolors="none", edgecolors=PAL["mid"], lw=0.4, transform=ax.get_yaxis_transform(),
           clip_on=False)
ax.text(0.075, 1.73, "Not retained", transform=ax.get_yaxis_transform(), fontsize=6, va="center")
panel_letter(fig, ax, "A", dx_mm=-10)

# B: protein-wide ranking of sites by median interaction of retained substitutions
ax = mm_axes(fig, 117, 60, 52, 38)
style_axes(ax)
other = rk[rk["pos"] != 63]
ax.scatter(other["rank"], other["median"], s=3, color=PAL["mid"], lw=0, zorder=2)
r63 = rk[rk["pos"] == 63].iloc[0]
ax.scatter([r63["rank"]], [r63["median"]], s=12, color=HI, lw=0, zorder=3)
ax.annotate("Arg63", (r63["rank"], r63["median"]), xytext=(14, -0.12), textcoords="data", fontsize=6,
            va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
t215 = rk[rk["pos"] == 215].iloc[0]
ax.annotate("Tyr215", (t215["rank"], t215["median"]), xytext=(22, 0.12), textcoords="data", fontsize=6,
            va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ax.axhline(LOW, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xlim(-6, len(rk) + 6)
ax.set_ylim(-0.25, 1.65)
ax.set_xlabel("Site rank")
ax.set_ylabel("Median interaction, retained")
panel_letter(fig, ax, "B", dx_mm=-10)

# C: activity versus interaction for all retained missense variants; Arg63 highlighted
ax = mm_axes(fig, 11, 9, 56, 38)
style_axes(ax)
mis = sc[sc["kind"] == "mis"]
ret = mis[(mis["activity"] > A_GATE) & (mis["abundance"] > B_GATE)]
o = ret[ret["pos"] != 63]
XC, YC = (0.6, 4.6), (-0.75, 2.3)
inside = o["activity"].between(*XC) & o["interaction"].between(*YC)
ax.scatter(o.loc[inside, "activity"], o.loc[inside, "interaction"], s=2, color=PAL["mid"], lw=0, alpha=0.7, zorder=2,
           rasterized=False)
# variants beyond the axes are drawn at the edge as open triangles pointing off-scale
off = o[~inside]
for _, r in off.iterrows():
    x, y = min(max(r["activity"], XC[0]), XC[1]), min(max(r["interaction"], YC[0]), YC[1])
    mk = ">" if r["activity"] > XC[1] else "<" if r["activity"] < XC[0] else "^" if r["interaction"] > YC[1] else "v"
    ax.scatter([x], [y], s=9, marker=mk, facecolors="none", edgecolors=PAL["ink2"], lw=0.5, zorder=3, clip_on=False)
print(f"fig1C: {len(off)} retained variants off-scale, drawn as edge triangles")
a = ret[ret["pos"] == 63]
ax.scatter(a["activity"], a["interaction"], s=9, color=HI, lw=0, zorder=3)
NUDGE = {"Ala": (-0.05, 0.07, "right"), "Val": (0.05, 0.07, "left"), "Glu": (0.03, -0.08, "left"),
         "Gly": (0.0, 0.08, "center"), "Ser": (-0.03, -0.09, "right")}
for _, r in a.iterrows():
    dx, dy, ha = NUDGE.get(r["mt"], (0.05, 0.0, "left"))
    ax.text(r["activity"] + dx, r["interaction"] + dy, ONE[r["mt"]], fontsize=5, va="center", ha=ha)
ax.axhline(LOW, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xlim(*XC)
ax.set_ylim(*YC)
ax.set_xlabel("Activity score")
ax.set_ylabel("GKRP interaction score")
panel_letter(fig, ax, "C", dx_mm=-10)

# D: Arg63 rank 1 under every gate pair and variant set; Arg63 median versus the next site
ax = mm_axes(fig, 80, 9, 52, 38)
style_axes(ax)
sets = [("all", "All variants"), ("se_below_0.2", "SE < 0.2"), ("without_clinvar", "Without ClinVar")]
xt, xl = [], []
k = 0
for j, (vs, name) in enumerate(sets):
    for _, r in sens[sens["variant_set"] == vs].iterrows():
        x = k + j * 0.8
        ax.plot([x, x], [r["arg63_median"], r["runner_up_median"]], color=PAL["light"], lw=1.2, zorder=1)
        ax.scatter([x], [r["runner_up_median"]], s=9, color=PAL["mid"], lw=0, zorder=2)
        ax.scatter([x], [r["arg63_median"]], s=9, color=HI, lw=0, zorder=3)
        xt.append(x)
        xl.append(f"{r['activity_gate']:.2f}\n{r['abundance_gate']:.2f}")
        k += 1
    ax.text(k - 2 + j * 0.8, 0.7, name, ha="center", va="bottom", fontsize=6)
ax.set_xticks(xt)
ax.set_xticklabels(xl, fontsize=5)
ax.set_xlim(-0.7, xt[-1] + 0.7)
ax.set_ylim(-0.2, 0.78)
ax.set_xlabel("Activity and abundance thresholds")
ax.set_ylabel("Median interaction")
ax.scatter([0.02], [1.06], s=9, color=HI, lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.045, 1.06, "Arg63", transform=ax.transAxes, fontsize=6, va="center")
ax.scatter([0.245], [1.06], s=9, color=PAL["mid"], lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.27, 1.06, "Next-ranked site", transform=ax.transAxes, fontsize=6, va="center")
panel_letter(fig, ax, "D", dx_mm=-10)

# E: share of retained variants with low interaction by activity, outside residues 58-68 and 215
ax = mm_axes(fig, 145, 9, 24, 38)
style_axes(ax)
bins = N["activity_bins"]
keys = ["(0.65, 1.18]", "(1.18, 1.5]", "(1.5, 2.0]", "(2.0, inf]"]
ax.bar(range(4), [bins[k]["pct_low"] for k in keys], width=0.62, color=PAL["mid2"], lw=0, zorder=2)
ax.set_xticks(range(4))
ax.set_xticklabels(["0.65–\n1.18", "1.18–\n1.5", "1.5–\n2", ">2"], fontsize=5)
ax.set_xlabel("Activity score")
ax.set_ylabel("Low interaction (%)")
ax.set_ylim(0, 2.0)
ax.set_xlim(-0.6, 3.6)
panel_letter(fig, ax, "E", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
