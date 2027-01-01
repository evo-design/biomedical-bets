"""Figure 1: R293X raises C1QTNF5 almost as much in CSF as in plasma, while LGALS3BP stays mainly in plasma."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = A / "results"
N = json.load(open(A / "numbers.json"))
t1 = pd.read_csv(RES / "r293x_plasma_csf.tsv", sep="\t")
t2 = pd.read_csv(RES / "r293x_somascan_csf.tsv", sep="\t")
t3 = pd.read_csv(RES / "series.tsv", sep="\t")
C_PL, C_CSF = PAL["mid"], PAL["blue"]
Z = 1.959964

fig = new_figure(height_mm=118)

# A. Plasma and CSF effects of R293X for every locus protein (Olink)
ax = mm_axes(fig, 20, 66, 62, 47)
style_axes(ax)
d = t1.sort_values("plasma_beta").reset_index(drop=True)
y = np.arange(len(d))
ax.axvline(0, color=INK, lw=0.5)
ax.errorbar(d.plasma_beta, y + 0.17, xerr=Z * d.plasma_se, fmt="o", ms=2.6, color=C_PL, ecolor=C_PL, elinewidth=0.7,
            capsize=0, label="Plasma (UK Biobank)")
ax.errorbar(d.csf_beta, y - 0.17, xerr=Z * d.csf_se, fmt="o", ms=2.6, color=C_CSF, ecolor=C_CSF, elinewidth=0.7,
            capsize=0, label="CSF")
ax.set_yticks(y)
ax.set_yticklabels(d.protein)
ax.set_ylim(-0.7, len(d) - 0.3)
ax.set_xlim(-1.6, 1.7)
ax.set_xlabel("Effect of R293X (SD per allele)")
ax.legend(loc="lower right", fontsize=6, handletextpad=0.2)
panel_letter(fig, ax, "A", dx_mm=-17)

# B. Four datasets for the three proteins
ax = mm_axes(fig, 104, 66, 64, 47)
style_axes(ax)
prots = ["MSR1", "C1QTNF5", "LGALS3BP"]
off = {"op": -0.27, "oc": -0.09, "sp": 0.09, "sc": 0.27}
ax.axhline(0, color=INK, lw=0.5)
for i, p in enumerate(prots):
    q = t1.set_index("protein").loc[p]
    ax.errorbar(i + off["op"], q.plasma_beta, yerr=Z * q.plasma_se, fmt="o", ms=3, color=C_PL, elinewidth=0.7)
    ax.errorbar(i + off["oc"], q.csf_beta, yerr=Z * q.csf_se, fmt="o", ms=3, color=C_CSF, elinewidth=0.7)
    f = N["fenland"][p]
    lo, hi = sorted([f["ci_lo"], f["ci_hi"]])
    ax.errorbar(i + off["sp"], f["beta"], yerr=[[f["beta"] - lo], [hi - f["beta"]]], fmt="s", ms=3, mfc="white",
                mec=C_PL, color=C_PL, elinewidth=0.7)
    s = t2[t2.protein == p]
    if len(s):
        xs = i + off["sc"] + np.linspace(-0.05, 0.05, len(s)) if len(s) > 1 else [i + off["sc"]]
        ax.errorbar(xs, s.beta, yerr=Z * s.se, fmt="s", ms=3 if len(s) == 1 else 2.2, mfc="white", mec=C_CSF,
                    color=C_CSF, elinewidth=0.6, ls="none")
    else:
        ax.text(i + off["sc"], 0.08, "n.m.", ha="center", va="bottom", fontsize=5.5, rotation=90)
ax.set_xticks(range(3))
ax.set_xticklabels(prots)
ax.set_xlim(-0.5, 2.5)
ax.set_ylim(-1.7, 2.0)
ax.set_ylabel("Effect of R293X (SD per allele)")
h = [ax.plot([], [], "o", color=C_PL, ms=3)[0], ax.plot([], [], "o", color=C_CSF, ms=3)[0],
     ax.plot([], [], "s", mfc="white", mec=C_PL, ms=3)[0], ax.plot([], [], "s", mfc="white", mec=C_CSF, ms=3)[0]]
ax.legend(h, ["Olink, plasma", "Olink, CSF", "SomaScan, plasma", "SomaScan, CSF"], loc="upper left", ncol=2,
          fontsize=5.5, columnspacing=0.8)
panel_letter(fig, ax, "B", dx_mm=-13)

# C. Allelic series in plasma
ax = mm_axes(fig, 20, 11, 50, 40)
style_axes(ax)
ax.axhline(0, color=INK, lw=0.4)
ax.axvline(0, color=INK, lw=0.4)
ax.plot([0, -1.7], [0, 1.7], color=PAL["mid2"], lw=0.6, ls="--", zorder=0)
for _, v in t3.iterrows():
    col = PAL["magenta"] if v.rsid == "rs41341748" else (PAL["violet"] if v.rsid in ("rs138749399", "rs73665255") else PAL["ink2"])
    ax.plot(v.plasma_MSR1_beta, v.plasma_C1QTNF5_beta, "o", ms=3, color=col, mec="white", mew=0.3,
            zorder=3 if col == PAL["ink2"] else 4)
lab = {"rs41341748": ("R293X", (-1.33, 1.25), "left"), "rs138749399": ("rs138749399", (-1.58, 1.66), "left"),
       "rs73665255": ("rs73665255", (-0.36, 0.47), "center")}
for rs, (txt, xy, ha) in lab.items():
    ax.text(xy[0], xy[1], txt, fontsize=5.5, ha=ha, va="center")
ax.set_xlim(-1.75, 0.1)
ax.set_ylim(-0.1, 1.8)
ax.set_xlabel("Plasma MSR1 (SD per allele)")
ax.set_ylabel("Plasma C1QTNF5 (SD per allele)")
panel_letter(fig, ax, "C", dx_mm=-17)

# D. CSF effect as a fraction of the plasma effect, two MSR1-lowering alleles
ax = mm_axes(fig, 92, 11, 76, 40)
style_axes(ax)
s = t3.set_index("rsid")
groups = [("R293X", "rs41341748"), ("rs73665255-A", "rs73665255")]
xpos = 0
ticks, tl = [], []
for gname, rs in groups:
    for p, col in (("C1QTNF5", C_CSF), ("LGALS3BP", PAL["violet_mid"])):
        if rs == "rs41341748":
            q = t1.set_index("protein").loc[p]
            b, se, pb = q.csf_beta, q.csf_se, q.plasma_beta
        else:
            b = s.loc[rs, f"csf_{p}_beta"]
            se = abs(b / s.loc[rs, f"csf_{p}_z"])
            pb = s.loc[rs, f"plasma_{p}_beta"]
        ax.bar(xpos, b / pb, width=0.7, color=col)
        ax.errorbar(xpos, b / pb, yerr=Z * se / pb, color=INK, elinewidth=0.6, capsize=1.5, capthick=0.5)
        ticks.append(xpos)
        tl.append(p)
        xpos += 0.85
    xpos += 0.6
ax.axhline(1, color=PAL["mid"], lw=0.6, ls="--")
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(ticks)
ax.set_xticklabels(tl)
ax.set_ylim(-0.25, 1.35)
ax.set_ylabel("CSF effect / plasma effect")
for (gname, _), x0 in zip(groups, (ticks[0], ticks[2])):
    ax.text(x0 + 0.425, 1.27, gname, ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-13)

audit_text(fig)
out = A / "figures" / "fig1"
save(fig, str(out))
site = A.parents[1] / "site" / "assets" / "figures" / "msr1-csf-c1qtnf5"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
