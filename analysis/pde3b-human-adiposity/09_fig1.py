"""Figure 1: people carrying PDE3B loss-of-function variants are taller and heavier and no leaner, although Pde3b
knockout mice were proposed as a model of protection from obesity. Reads only results/ and numbers.json. Writes
figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, REPO, RES, SITE  # noqa: E402

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

NUM = json.load(open(HERE / "numbers.json"))
SITE.mkdir(parents=True, exist_ok=True)
C_LEAN, C_NULL, C_HUM, C_GRAY = PAL["blue"], PAL["mid"], PAL["violet"], PAL["ink2"]
C_FG, C_AOU, C_UK = PAL["violet"], PAL["blue"], PAL["mid"]
Z = 1.959964
fig = new_figure(122)

# ------------------------------------------------------------------ (A) mice and people without PDE3B
ax = mm_axes(fig, 3, 68, 80, 46)
ax.set_xlim(0, 80)
ax.set_ylim(0, 46)
ax.axis("off")
I = NUM["impc"]
rows = [  # (species, what is lost, outcome, color); outcomes from Choi 2006, Chung 2017, IMPC, this analysis
    ("Mouse", f"{gene('Pde3b')}, both copies,\n129 strain, chow", "heavier, with smaller\ngonadal fat pads", C_LEAN),
    ("Mouse", f"{gene('Pde3b')}, both copies,\n129 strain, high-fat diet", "less weight gain,\nsmaller fat deposits",
     C_LEAN),
    ("Mouse", f"{gene('Pde3b')}, both copies,\nB6N strain (IMPC)",
     f"fat mass unchanged\n({I['n_mutant_female']} + {I['n_mutant_male']} mutants)", C_NULL),
    ("Human", f"{gene('PDE3B')}, one copy,\nthree biobanks", "taller and heavier,\nno leaner", C_HUM),
]
ax.text(0, 44.5, "Species", fontsize=6, va="center")
ax.text(10, 44.5, "Gene, copies lost, setting", fontsize=6, va="center")
ax.text(46, 44.5, "Body composition", fontsize=6, va="center")
ax.plot([0, 80], [42.6, 42.6], color=PAL["ink2"], lw=0.4)
for i, (who, lost, out, col) in enumerate(rows):
    y = 37.0 - i * 9.6
    if i == 3:
        ax.plot([0, 80], [y + 4.8, y + 4.8], color=PAL["light"], lw=0.4)
    ax.text(0, y, who, fontsize=6, va="center")
    ax.text(10, y, lost, fontsize=6, va="center", linespacing=1.05)
    ax.add_patch(Rectangle((42.2, y - 1.6), 2.4, 3.2, color=col, lw=0))
    ax.text(46, y, out, fontsize=6, va="center", linespacing=1.05)
panel_letter(fig, ax, "A", dx_mm=-2.5, dy_mm=1.5)

# ------------------------------------------------------------------ (B) UK Biobank burden, two masks
Bm = pd.read_csv(RES / "backman_pde3b_masks.tsv", sep="\t")
order = ["height", "weight", "FFM", "BMI", "fat_pct", "IGF1", "TG", "HDL"]
lab = {"height": "height", "weight": "weight", "FFM": "fat-free mass", "BMI": "BMI", "fat_pct": "body fat %",
       "IGF1": "IGF-1", "TG": "triglycerides", "HDL": "HDL cholesterol"}
axb = mm_axes(fig, 120, 72, 49, 42)
style_axes(axb)
for mask, col, dy, mk in (("M1.01", C_HUM, -0.17, "o"), ("M1.001", C_GRAY, 0.17, "s")):
    d = Bm[Bm["mask"] == mask].set_index("trait").loc[order]
    y = np.arange(len(order)) + dy
    axb.hlines(y, d.beta - Z * d.se, d.beta + Z * d.se, color=col, lw=0.7)
    axb.scatter(d.beta, y, s=9, color=col, lw=0, marker=mk, zorder=3)
axb.axvline(0, color=PAL["ink2"], lw=0.4)
axb.set_yticks(np.arange(len(order)))
axb.set_yticklabels([lab[t] for t in order], fontsize=6)
axb.set_ylim(len(order) - 0.5, -0.5)
axb.set_xlim(-0.5, 0.5)
axb.set_xticks([-0.4, 0, 0.4])
axb.set_xlabel("Effect in UK Biobank (SD)")
axb.legend(handles=[Line2D([], [], color=C_HUM, marker="o", ms=3, lw=0.7, label="frequency < 1%"),
                    Line2D([], [], color=C_GRAY, marker="s", ms=3, lw=0.7, label="frequency < 0.01%")],
           loc="upper left", bbox_to_anchor=(-0.02, 1.02))
panel_letter(fig, axb, "B", dx_mm=-26)

# ------------------------------------------------------------------ (C) p.Arg783Ter across cohorts
P = pd.read_csv(RES / "r783x_pooled.tsv", sep="\t")
srcs = [("UK Biobank (implied)", C_UK, "s"), ("FinnGen", C_FG, "o"), ("All of Us", C_AOU, "^"),
        ("pooled, FinnGen and All of Us", PAL["ink"], "D")]
traits = ["BMI", "weight", "height"]
axc = mm_axes(fig, 18, 11, 38, 44)
style_axes(axc)
yt, yl = [], []
for i, t in enumerate(traits):
    for j, (s, col, mk) in enumerate(srcs):
        r = P[(P.trait == t) & (P.source == s)].iloc[0]
        y = i * 5 + j
        axc.hlines(y, r.beta - Z * r.se, r.beta + Z * r.se, color=col, lw=0.7)
        axc.scatter(r.beta, y, s=10, color=col, lw=0, marker=mk, zorder=3)
    yt.append(i * 5 + 1.5)
    yl.append(t)
axc.axvline(0, color=PAL["ink2"], lw=0.4)
axc.set_yticks(yt)
axc.set_yticklabels(yl, fontsize=6)
axc.set_ylim(14.2, -0.8)
axc.set_xlim(-0.1, 0.3)
axc.set_xticks([-0.1, 0, 0.1, 0.2, 0.3])
axc.set_xticklabels(["\u22120.1", "0", "0.1", "0.2", "0.3"])
axc.set_xlabel("Effect of p.Arg783Ter (SD)")
axc.legend(handles=[Line2D([], [], color=c, marker=m, ms=3, lw=0.7, label=lb) for lb, c, m in
                    (("UK Biobank, implied", C_UK, "s"), ("FinnGen", C_FG, "o"), ("All of Us", C_AOU, "^"),
                     ("pooled, FinnGen and\nAll of Us", PAL["ink"], "D"))],
           loc="upper left", bbox_to_anchor=(1.0, 1.02))
panel_letter(fig, axc, "C", dx_mm=-13)

# ------------------------------------------------------------------ (D) All of Us gene burden, two masks, with calibration
AB = pd.read_csv(RES / "aou_gene_burden.tsv", sep="\t")
RZ = pd.read_csv(RES / "aou_random_z.tsv", sep="\t")
dtraits = ["BMI", "weight", "height", "hip-circumference-mean", "waist-circumference-mean", "WHRadjBMI"]
dlab = {"BMI": "BMI", "weight": "weight", "height": "height", "hip-circumference-mean": "hip",
        "waist-circumference-mean": "waist", "WHRadjBMI": "waist-hip ratio\nadjusted for BMI",
        "random": "random\nphenotypes"}
axd = mm_axes(fig, 101, 11, 26, 44)
style_axes(axd)
for mm, col, dy, mk in ((0.01, C_HUM, -0.17, "o"), (0.0001, C_GRAY, 0.17, "s")):
    d = AB[AB.max_maf == mm].set_index("analysis_id").loc[dtraits]
    axd.scatter(d.z_signed, np.arange(len(dtraits)) + dy, s=10, color=col, lw=0, marker=mk, zorder=3)
    rz = RZ[RZ.max_maf == mm].z_signed.values
    axd.scatter(rz, np.full(len(rz), len(dtraits) + dy), s=4, color=col, lw=0, marker=mk, alpha=0.6)
axd.axvline(0, color=PAL["ink2"], lw=0.4)
for v in (-1.96, 1.96):
    axd.axvline(v, color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)))
axd.set_yticks(np.arange(len(dtraits) + 1))
axd.set_yticklabels([dlab[t] for t in dtraits] + [dlab["random"]], fontsize=6, linespacing=1.0)
axd.set_ylim(len(dtraits) + 0.5, -0.5)
axd.set_xlim(-4, 5.5)
axd.set_xticks([-4, 0, 4])
axd.set_xlabel("All of Us burden z")
axd.legend(handles=[Line2D([], [], color=C_HUM, marker="o", ms=3, lw=0, label="< 1%"),
                    Line2D([], [], color=C_GRAY, marker="s", ms=3, lw=0, label="< 0.01%")],
           loc="lower right", bbox_to_anchor=(1.1, 0.13))
panel_letter(fig, axd, "D", dx_mm=-24)

# ------------------------------------------------------------------ (E) every distinct UK Biobank mask, adiposity
A = pd.read_csv(RES / "backman_adiposity_masks.tsv", sep="\t")
masks = ["M1.singleton", "M1.0001", "M1.001", "M1.01", "M3.singleton", "M3.0001", "M3.001", "M3.01"]
# mask suffix = frequency limit in percent without the decimal point; M1.01/M3.01 (0.1%) hold the same variants as the
# 1% masks for PDE3B, so they are labeled 1%
mlab = ["singletons", "0.001%", "0.01%", "1%", "singletons", "0.001%", "0.01%", "1%"]
axe = mm_axes(fig, 141, 11, 28, 44)
style_axes(axe)
for t, col, dx, mk in (("fat_pct", C_HUM, -0.17, "o"), ("BMI", C_GRAY, 0.17, "s")):
    d = A[A.trait == t].set_index("mask").loc[masks]
    y = np.arange(len(masks)) + dx
    axe.hlines(y, d.lo95, d.hi95, color=col, lw=0.7)
    axe.scatter(d.beta, y, s=9, color=col, lw=0, marker=mk, zorder=3)
axe.axvline(0, color=PAL["ink2"], lw=0.4)
axe.axhline(3.5, color=PAL["light"], lw=0.4)
axe.set_yticks(np.arange(len(masks)))
axe.set_yticklabels(mlab, fontsize=6)
axe.set_ylim(len(masks) - 0.5, -0.5)
axe.set_xlim(-0.3, 0.3)
axe.set_xticks([-0.2, 0, 0.2])
axe.set_xlabel("Effect in UK Biobank (SD)")
axe.legend(handles=[Line2D([], [], color=C_HUM, marker="o", ms=3, lw=0.7, label="body fat %"),
                    Line2D([], [], color=C_GRAY, marker="s", ms=3, lw=0.7, label="BMI")],
           loc="lower left", bbox_to_anchor=(-0.04, -0.03))
panel_letter(fig, axe, "E", dx_mm=-12)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
