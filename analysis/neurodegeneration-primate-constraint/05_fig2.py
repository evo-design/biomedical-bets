"""Step 5: Figure 2, controls and complications (reads only results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import COMPARATORS, FIG, HERE, LABEL, RES, SITE  # noqa: E402
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
GC = "GWAS Catalog"
C_AD, C_PD, C_COMP, C_OTHER = PAL["magenta"], PAL["violet"], PAL["blue"], PAL["mid"]
COL = {"AD": C_AD, "PD": C_PD, **{c: C_COMP for c in COMPARATORS}}
SIX = ["AD", "PD"] + COMPARATORS
SHORT = {"AD": "AD", "PD": "PD", "ANTHRO": "Height, BMI", "CARDIOMET": "Cardiomet.", "IMMUNE": "Immune",
         "PSY": "Psychiatric"}

C = pd.read_csv(RES / "class_rates.tsv", sep="\t")
gc = C[C.src == GC].set_index("cls")
fg = C[C.src == "FinnGen"].set_index("cls")
S = pd.read_csv(RES / "strata.tsv", sep="\t")
A = pd.read_csv(RES / "ad_subgroups.tsv", sep="\t").set_index("subgroup")
P = pd.read_csv(RES / "pip_control.tsv", sep="\t").set_index("cls")

fig = new_figure(height_mm=104)
TOP, BOT, H = 64, 10, 32
HB = 42

# ---------------------------------------------------------------- A. by minor allele frequency
ax = mm_axes(fig, 30, TOP, 30, H)
style_axes(ax)
XMAX = 1.2
rows = [("All SNVs", gc.psc), ("MAF > 5%", S[S.stratum == "common SNVs (MAF > 5%)"].set_index("cls").psc)]
m = S[S.stratum == "minor allele frequency"]
for lev_, lab in [("<1%", "MAF < 1%"), ("1-5%", "MAF 1\u20135%"), ("5-20%", "MAF 5\u201320%"), ("20-50%", "MAF 20\u201350%")]:
    rows.append((lab, m[m.level == lev_].set_index("cls").psc))
yt = []
for i, (lab, vals) in enumerate(rows):
    yy = i + (0.5 if i >= 2 else 0)
    yt.append(yy)
    comp = 100 * vals.reindex(COMPARATORS)
    ax.plot([comp.min(), min(comp.max(), XMAX)], [yy, yy], color=PAL["blue_light"], lw=3.2, solid_capstyle="butt",
            zorder=1, clip_on=False)
    for c in ["AD", "PD"]:
        ax.scatter(100 * vals[c], yy, s=10, color=COL[c], lw=0, zorder=3, clip_on=False)
ax.set_yticks(yt)
ax.set_yticklabels([r[0] for r in rows], fontsize=6)
ax.set_ylim(max(yt) + 0.6, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, XMAX)
ax.set_xticks([0, 0.4, 0.8, 1.2])
ax.set_xticklabels(["0", "0.4", "0.8", "1.2"])
ax.set_xlabel("PIP on psc bases (%)")
panel_letter(fig, ax, "A", dx_mm=-27)

# ---------------------------------------------------------------- B. AD subgroups and study size
ax = mm_axes(fig, 88, TOP, 30, H)
style_axes(ax)
rows = [("Clinical diagnosis", A.loc["clinical diagnosis"]), ("Family-history proxy", A.loc["family-history proxy"]),
        ("Biomarker or other", A.loc["biomarker or other"])]
sz = S[(S.stratum == "study size") & (S.cls == "AD")].set_index("level")
for lev_ in ["<50k", "50-200k", "200-500k", ">500k"]:
    if lev_ in sz.index:
        rows.append((lev_.replace("-", "\u2013") + " people", sz.loc[lev_]))
comp = gc.loc[COMPARATORS, "psc"] * 100
ax.axvspan(comp.min(), comp.max(), color=PAL["blue_light"], lw=0, zorder=0)
for i, (lab, x) in enumerate(rows):
    yy = i + (0.5 if i >= 3 else 0)
    if not np.isnan(x["lo"]):
        ax.plot([100 * x["lo"], min(100 * x["hi"], 1.5)], [yy, yy], color=C_AD, lw=0.6, solid_capstyle="butt")
    ax.scatter(100 * x["psc"], yy, s=10, color=C_AD, lw=0, zorder=3)
yt = [i + (0.5 if i >= 3 else 0) for i in range(len(rows))]
ax.set_yticks(yt)
ax.set_yticklabels([r[0] for r in rows], fontsize=6)
ax.set_ylim(max(yt) + 0.6, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 1.5)
ax.set_xlabel("AD PIP on psc bases (%)")
panel_letter(fig, ax, "B", dx_mm=-27)

# ---------------------------------------------------------------- C. top variant of each set
ax = mm_axes(fig, 132, TOP, 36, H)
style_axes(ax)
t = S[S.stratum == "top variant per set"].set_index("cls")
for i, c in enumerate(SIX):
    ax.bar(i, 100 * t.loc[c, "psc"], width=0.65, color=COL[c], lw=0)
ax.set_xticks(range(len(SIX)))
ax.set_xticklabels([SHORT[c] for c in SIX], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(SIX) - 0.4)
ax.set_ylabel("Top variants on psc bases (%)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D. PIP shares by mammal constraint
ax = mm_axes(fig, 12, BOT + 10, 40, HB - 10)
style_axes(ax)
w = 0.38
for i, c in enumerate(SIX):
    ax.bar(i - w / 2, 100 * gc.loc[c, "share_unc"], width=w, color=COL[c], lw=0)
    ax.bar(i + w / 2, 100 * gc.loc[c, "share_conm"], width=w, color=COL[c], alpha=0.45, lw=0)
ax.set_xticks(range(len(SIX)))
ax.set_xticklabels([SHORT[c] for c in SIX], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(SIX) - 0.4)
ax.set_ylim(0, 80)
ax.set_ylabel("Share of PIP (%)")
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------------------------------------------------------- E. FinnGen classes with at least 50 sets
ax = mm_axes(fig, 88, BOT, 30, HB)
style_axes(ax)
f50 = fg[fg.n_sets >= 50].sort_values("psc", ascending=False)
y = np.arange(len(f50))
for yy, (c, x) in zip(y, f50.iterrows()):
    ax.scatter(100 * x.psc, yy, s=9, color=COL.get(c, C_OTHER), lw=0, zorder=3)
ax.set_yticks(y)
ax.set_yticklabels([LABEL[c] for c in f50.index], fontsize=6)
ax.set_ylim(len(f50) - 0.4, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 1.3)
ax.set_xlabel("FinnGen PIP on psc bases (%)")
panel_letter(fig, ax, "E", dx_mm=-27)

# ---------------------------------------------------------------- F. method check
ax = mm_axes(fig, 132, BOT + 10, 36, HB - 10)
style_axes(ax)
p = P.drop(index="ALL").sort_values("mean_diff")
xs = np.arange(len(p))
for i, (c, x) in enumerate(p.iterrows()):
    ax.scatter(i, x.mean_diff, s=9, color=COL.get(c, C_OTHER), lw=0, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([])
ax.set_xlim(-1, len(p))
ax.set_xlabel("33 trait classes, ordered")
ax.set_ylabel("PIP-weighted minus mean\nmammal phyloP")
ylo = min(0, p.mean_diff.min()) - 0.02
ax.set_ylim(ylo, p.mean_diff.max() * 1.1)
panel_letter(fig, ax, "F", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
