"""Figure 1: G118S lowers heart rate in three cohorts, and its signal is separate from the GCK glucose signals next door.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle, Polygon

from common import HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

NUM = json.load(open(HERE / "numbers.json"))
C_G, C_C, C_GL, C_O = PAL["magenta"], PAL["blue"], PAL["sage"], PAL["mid"]
reg = pd.read_csv(RES / "region_mvp.tsv", sep="\t")
genes = pd.read_csv(RES / "genes.tsv", sep="\t")
hr = pd.read_csv(RES / "g118s_heart_rate.tsv", sep="\t")
cond = pd.read_csv(RES / "conditional_glycaemic.tsv", sep="\t")
hrc = pd.read_csv(RES / "hr_conditional.tsv", sep="\t")
med = pd.read_csv(RES / "mediation.tsv", sep="\t")
col = pd.read_csv(RES / "coloc.tsv", sep="\t")
G118S_POS, CAMK2B_POS = 44139807, 44226585
LO, HI = 44040000, 44300000

fig = new_figure(118)

# ------------------------------------------------------------------ (A) regional association, MVP heart rate vs glucose
X0, W = 13, 84
mb = lambda p: p / 1e6  # noqa: E731
axh = mm_axes(fig, X0, 86, W, 26)
axg = mm_axes(fig, X0, 67, W, 17)
axt = mm_axes(fig, X0, 57, W, 9)
for ax in (axh, axg):
    style_axes(ax)
    ax.set_xlim(mb(LO), mb(HI))
    ax.tick_params(axis="x", labelbottom=False)
gmask = reg.rsid == "rs117678382"
cmask = reg.rsid == "rs35452727"
axh.scatter(mb(reg.pos38[~gmask & ~cmask]), reg.mlog10p_hr[~gmask & ~cmask], s=2.5, color=C_O, lw=0, zorder=2)
axh.scatter(mb(reg.pos38[cmask]), reg.mlog10p_hr[cmask], s=12, color=C_C, lw=0, zorder=3)
axh.scatter(mb(reg.pos38[gmask]), reg.mlog10p_hr[gmask], s=14, color=C_G, lw=0, zorder=4)
axh.axhline(-np.log10(5e-8), color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axh.set_ylim(0, 11)
axh.set_ylabel("Heart rate\n" + r"$-\log_{10}P$")
gy = float(reg.mlog10p_hr[gmask].iloc[0])
axh.annotate("G118S", (mb(G118S_POS), gy), xytext=(mb(G118S_POS) + 0.018, gy + 0.3), fontsize=6, va="center")
cy = float(reg.mlog10p_hr[cmask].iloc[0])
axh.annotate(f"{gene('CAMK2B')} missense", (mb(CAMK2B_POS), cy), xytext=(mb(CAMK2B_POS) + 0.012, cy + 1.5), fontsize=6,
             va="center", arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=1, shrinkB=2))
CAP = 60
gl = np.minimum(reg.mlog10p_glu, CAP)
capped = reg.mlog10p_glu > CAP
axg.scatter(mb(reg.pos38[~gmask & ~capped]), gl[~gmask & ~capped], s=2.5, color=C_GL, lw=0, zorder=2)
axg.scatter(mb(reg.pos38[capped & ~gmask]), gl[capped & ~gmask], s=4, marker="^", color=C_GL, lw=0, zorder=2)
axg.scatter(mb(reg.pos38[gmask]), reg.mlog10p_glu[gmask], s=14, color=C_G, lw=0, zorder=4)
axg.set_ylim(CAP + 4, 0)
axg.set_yticks([0, 30, 60])
axg.set_yticklabels(["0", "30", "≥60"])
axg.set_ylabel("Glucose\n" + r"$-\log_{10}P$")
for ax in (axh, axg):
    ax.axvline(mb(G118S_POS), color=C_G, lw=0.4, alpha=0.6, zorder=0)
# gene track (protein-coding genes, GENCODE v44)
axt.set_xlim(mb(LO), mb(HI))
axt.set_ylim(0, 1)
for s in ("top", "right", "left"):
    axt.spines[s].set_visible(False)
axt.set_yticks([])
gg = genes[genes.feature == "gene"].copy()
gg = gg[(gg.end > LO) & (gg.start < HI)].sort_values("start")
for x in gg.itertuples():
    y = 0.42 if x.gene == "YKT6" else 0.80
    s0, e0 = max(x.start, LO), min(x.end, HI)
    fc = C_G if x.gene == "MYL7" else (C_GL if x.gene == "GCK" else (C_C if x.gene == "CAMK2B" else PAL["light"]))
    axt.add_patch(Rectangle((mb(s0), y - 0.1), mb(e0) - mb(s0), 0.2, fc=fc, ec="none"))
    if x.gene == "MYL7":
        axt.text(mb((s0 + e0) / 2), 0.42, gene(x.gene), fontsize=5.5, ha="center", va="center")
    elif x.gene in ("GCK", "CAMK2B"):
        axt.text(mb((s0 + e0) / 2), 0.42, gene(x.gene), fontsize=5.5, ha="center", va="center")
    elif x.gene == "YKT6":
        axt.text(mb((s0 + e0) / 2), 0.08, gene(x.gene), fontsize=5.5, ha="center", va="center")
axt.set_xticks([44.05, 44.10, 44.15, 44.20, 44.25, 44.30])
axt.set_xlabel("Chromosome 7 position (Mb, GRCh38)")
panel_letter(fig, axh, "A", dx_mm=-12)

# ------------------------------------------------------------------ (B) G118S effect on heart rate by cohort
ax = mm_axes(fig, 130, 57, 38, 55)
style_axes(ax)
pr = NUM["heart_rate"]["pooled_replication"]
rows = [("MVP, European", hr.iloc[0], C_G, 1, "discovery"),
        ("UK Biobank, European", hr.iloc[1], C_G, 1, "replication"),
        ("All of Us, European", hr.iloc[2], C_G, 1, "replication"),
        ("Replications pooled", dict(beta=pr["beta"], se=pr["se"]), INK, 2, ""),
        None,
        ("MVP, African American", hr.iloc[3], C_O, 0, ""),
        ("MVP, Hispanic", hr.iloc[4], C_O, 0, ""),
        ("All of Us, African", hr.iloc[5], C_O, 0, ""),
        ("All of Us, Admixed American", hr.iloc[6], C_O, 0, "")]
ylab, yt = [], []
y = 0
for rr in rows:
    if rr is None:
        y -= 0.6
        continue
    lab, d, c, kind, _ = rr
    b, se = float(d["beta"]), float(d["se"])
    ax.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=c if kind else PAL["ink2"], lw=0.8, zorder=2)
    if kind == 2:
        ax.add_patch(Polygon([[b - 1.96 * se, y], [b, y + 0.28], [b + 1.96 * se, y], [b, y - 0.28]], closed=True, fc=INK, ec="none", zorder=3))
    else:
        ax.scatter([b], [y], s=14 if kind else 9, color=c, lw=0, zorder=3)
    ylab.append(lab)
    yt.append(y)
    y -= 1
ax.axvline(0, color=INK, lw=0.5, zorder=1)
ax.set_yticks(yt)
ax.set_yticklabels(ylab)
ax.tick_params(axis="y", length=0)
ax.set_ylim(y + 0.4, 0.6)
ax.set_xlim(-0.26, 0.15)
ax.set_xticks([-0.2, -0.1, 0, 0.1])
ax.set_xlabel("Heart rate per Ser118 allele (SD)")
panel_letter(fig, ax, "B", dx_mm=-34)

# ------------------------------------------------------------------ (C) conditional z
ax = mm_axes(fig, 40, 10, 40, 36)
style_axes(ax)
lab = {"mvp_glu": "MVP glucose", "mvp_a1c": "MVP HbA1c", "ukb_glu": "UK Biobank glucose", "ukb_a1c": "UK Biobank HbA1c",
       "magic_fg": "MAGIC fasting glucose", "magic_a1c": "MAGIC HbA1c"}
items = [(lab[x.dataset], x.G118S_z, x.G118S_cond_z, C_GL) for x in cond.itertuples()]
items.append(None)
for x in hrc[hrc.conditioned_on.isin(["mvp_glu", "ukb_glu"])].itertuples():
    items.append(("MVP heart rate" if x.heart == "mvp_hr" else "UK Biobank pulse rate", x.G118S_z, x.G118S_cond_z, C_G))
y, yt, yl = 0, [], []
for it in items:
    if it is None:
        y -= 0.5
        continue
    name, z0, z1, c = it
    ax.plot([z0, z1], [y, y], color=c, lw=0.8, zorder=2)
    ax.scatter([z0], [y], s=11, facecolor="white", edgecolor=c, lw=0.7, zorder=3)
    ax.scatter([z1], [y], s=11, color=c, lw=0, zorder=4)
    yt.append(y)
    yl.append(name)
    y -= 1
for v in (-1.96, 1.96):
    ax.axvline(v, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.axvline(0, color=INK, lw=0.5, zorder=0)
ax.set_yticks(yt)
ax.set_yticklabels(yl)
ax.tick_params(axis="y", length=0)
ax.set_ylim(y + 0.4, 0.6)
ax.set_xlim(-7, 2.5)
ax.set_xlabel("G118S z score")
panel_letter(fig, ax, "C", dx_mm=-30)

# ------------------------------------------------------------------ (D) glucose mediation test
ax = mm_axes(fig, 96, 10, 30, 36)
style_axes(ax)
m = med[med.glycaemic == "mvp_glu"]
lim = 0.36
ax.plot([-lim, lim], [-lim, lim], color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.axhline(0, color=INK, lw=0.4, zorder=0)
ax.axvline(0, color=INK, lw=0.4, zorder=0)
for x in m.itertuples():
    ax.plot([x.predicted_hr, x.predicted_hr], [x.beta_hr - 1.96 * x.se_hr, x.beta_hr + 1.96 * x.se_hr], color=C_GL, lw=0.6, zorder=2)
ax.scatter(m.predicted_hr, m.beta_hr, s=10, color=C_GL, lw=0, zorder=3)
g = NUM["heart_rate"]["by_cohort"]["MVP_European"]["beta"]
ax.scatter([g], [g], s=14, color=C_G, lw=0, zorder=4)
ax.annotate("G118S", (g, g), xytext=(g + 0.03, g - 0.06), fontsize=6)
ld = m[m.rsid == "rs2971669"].iloc[0]
ax.annotate(f"{gene('GCK')} lead", (ld.predicted_hr, ld.beta_hr), xytext=(0.14, -0.13), fontsize=6, ha="left",
            arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=1, shrinkB=2))
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ax.set_xticks([-0.3, 0, 0.3])
ax.set_yticks([-0.3, 0, 0.3])
ax.set_xlabel("Predicted if via glucose (SD)")
ax.set_ylabel("Observed heart rate (SD)")
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ (E) colocalisation, MVP heart rate vs glycaemic traits
ax = mm_axes(fig, 145, 10, 23, 36)
style_axes(ax)
c = col[(col.heart == "mvp_hr") & (~col.conditional) & (col.window_kb == 250) & (col.p12 == 5e-6)].set_index("glycaemic")
order = ["mvp_glu", "mvp_a1c", "ukb_glu", "ukb_a1c", "magic_fg", "magic_a1c"]
short = {"mvp_glu": "MVP glucose", "mvp_a1c": "MVP HbA1c", "ukb_glu": "UKB glucose", "ukb_a1c": "UKB HbA1c",
         "magic_fg": "MAGIC glucose", "magic_a1c": "MAGIC HbA1c"}
for i, k in enumerate(order):
    ax.barh(-i, c.loc[k, "PP3"], height=0.62, color=C_GL, lw=0)
ax.set_yticks([-i for i in range(len(order))])
ax.set_yticklabels([short[k] for k in order])
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("Probability distinct")
ax.set_ylim(-len(order) + 0.4, 0.6)
panel_letter(fig, ax, "E", dx_mm=-21)

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "myl7-heart-rate"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
