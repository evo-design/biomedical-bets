#!/usr/bin/env python3
"""Figure 1: WDR6 truncating variants lower height, lean mass and IGF-1; FinnGen's 'LoF' alleles spare the main
transcript. Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import RES, HERE, SLUG, MANE, FG_LOF
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene

N = json.load(open(HERE / "numbers.json"))
st = json.load(open(RES / "transcript_structure.json"))
pv = pd.read_csv(RES / "ukb_plof_mane.tsv", sep="\t")
bur = pd.read_csv(RES / "burden_rows.tsv", sep="\t")
Z = 1.959964
UKB, FG = PAL["blue"], PAL["magenta"]

fig = new_figure(height_mm=94)

# ---------------------------------------------------------------- A: transcripts and variant positions
ax = mm_axes(fig, 34, 58, 112, 30)
g0, g1 = st["gene"]
ax.set_xlim(g0 - 150, g1 + 150)
ax.set_ylim(-0.6, 3.4)
ax.axis("off")
tracks = [(MANE, "Main transcript (MANE)", 2.0), ("ENST00000420783", "Decay-targeted isoform", 1.0),
          ("ENST00000489684", "Non-coding isoform", 0.0)]
for tid, lab, y in tracks:
    t = st[tid]
    ax.plot([t["exons"][0][0], t["exons"][-1][1]], [y, y], color=PAL["mid"], lw=0.6, zorder=1)
    for s, e in t["exons"]:
        cds = t["cds"]
        h = 0.18
        if cds and tid == MANE:
            a, b = max(s, cds[0]), min(e, cds[1])
            ax.add_patch(Rectangle((s, y - 0.1), e - s, 0.2, color=PAL["mid2"], lw=0, zorder=2))
            if b > a:
                ax.add_patch(Rectangle((a, y - 0.22), b - a, 0.44, color=PAL["blue_light"], lw=0, zorder=3))
        else:
            ax.add_patch(Rectangle((s, y - h), e - s, 2 * h, color=PAL["mid2"], lw=0, zorder=2))
    ax.text(g0 - 300, y, lab, ha="right", va="center", fontsize=6)
# UK Biobank pLoF variants that truncate the main transcript (ticks above it)
pos = pv.loc[pv.mane_lof, "variant_id"].str.split("-").str[1].astype(int)
for p in pos:
    ax.plot([p, p], [2.32, 2.62], color=UKB, lw=0.5, zorder=4)
ax.text(g1 + 250, 2.47, "UK Biobank pLoF", ha="left", va="center", fontsize=6)
# FinnGen's two LoF-list variants (dashed through all three tracks)
for v in FG_LOF:
    p = int(v.split("-")[1])
    ax.plot([p, p], [-0.3, 3.05], color=FG, lw=0.6, ls=(0, (2, 1.5)), zorder=5)
    ax.scatter([p], [3.2], marker="v", s=14, color=FG, zorder=6)
ax.text(g1 + 250, 3.2, "FinnGen \u2018LoF\u2019", ha="left", va="center", fontsize=6)
ax.plot([g1 - 2000, g1], [-0.35, -0.35], color=INK, lw=0.6)
ax.text(g1 - 1000, -0.55, "2 kb", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-32)

# ---------------------------------------------------------------- B: pLoF burden across traits
ax = mm_axes(fig, 30, 12, 22, 38)
tr = ["Standing height", "Sitting height", "Trunk fat-free mass", "Whole-body fat-free mass",
      "Arm fat-free mass (right)", "IGF-1", "Weight", "Whole-body fat mass", "Body fat percentage", "Body mass index"]
lab = ["Height", "Sitting height", "Trunk lean mass", "Whole-body lean mass", "Arm lean mass", "IGF-1", "Weight",
       "Fat mass", "Body fat (%)", "Body mass index"]
pl = bur[bur.burden_set == "pLoF"].set_index("trait")
for i, t in enumerate(tr):
    z = pl.loc[t, "z_burden"]
    core = i < 6
    ax.barh(len(tr) - 1 - i, z, height=0.65, color=PAL["blue_light"] if core else PAL["mid2"],
            edgecolor=UKB if core else PAL["mid"], linewidth=0.5, zorder=2)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(tr))[::-1])
ax.set_yticklabels(lab)
ax.set_xlim(-7, 1)
ax.set_xticks([-6, -3, 0])
ax.set_xlabel("pLoF burden z")
style_axes(ax)
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "B", dx_mm=-28)

# ---------------------------------------------------------------- C: per-allele height effects
ax = mm_axes(fig, 96, 12, 38, 38)
u, m, f = N["ukb_allelic"], N["mane"], N["finngen"]
items = [
    (f"All pLoF ({u['n_plof']})", u["height_ivw_beta"], u["height_ivw_ci"], UKB, "o"),
    (f"Truncating main transcript ({m['ukb_n_mane_lof']})", m["ukb_mane_lof_height_beta"], m["ukb_mane_lof_height_ci"], UKB, "o"),
    (f"Leave top variant out ({u['height_lto_all_n']})", u["height_lto_all_beta"], u["height_lto_all_ci"], UKB, "o"),
    (f"Rare synonymous ({u['synonymous_n']})", u["synonymous_ivw_beta"], u["synonymous_ivw_ci"], PAL["ink2"], "s"),
    ("Intronic in main transcript", f["intronic_beta"], f["intronic_ci"], FG, "D"),
    ("Synonymous in main transcript", f["synonymous_beta"], f["synonymous_ci"], FG, "D"),
    (f"Rare missense ({f['missense_n']})", f["missense_beta"], f["missense_ci"], PAL["ink2"], "s"),
]
ys = [7.4, 6.5, 5.6, 4.7, 2.4, 1.5, 0.6]
for (lab_, b, (lo, hi), c, mk), y in zip(items, ys):
    ax.plot([lo, hi], [y, y], color=c, lw=0.9, zorder=2)
    ax.scatter([b], [y], s=16, color=c, marker=mk, zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
ax.set_yticks(ys)
ax.set_yticklabels([it[0] for it in items])
ax.set_ylim(0, 9.0)
ax.set_xlim(-0.4, 0.1)
ax.set_xticks([-0.4, -0.2, 0])
ax.set_xticklabels(["\u22120.4", "\u22120.2", "0"])
ax.set_xlabel("Height per allele (SD)")
for lab_, y in (("UK Biobank", 8.4), ("FinnGen", 3.4)):
    ax.text(-0.03, y, lab_, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5,
            fontstyle="italic")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-40)

# ---------------------------------------------------------------- D: height vs lean mass per variant
ax = mm_axes(fig, 147, 12, 21, 38)
s = pv[pv.mane_lof & pv.beta_trunk_ffm.notna() & (pv.AC >= 3)]
ax.scatter(s.beta_height, s.beta_trunk_ffm, s=6 + 2.5 * s.AC, color=PAL["blue_light"], edgecolor=UKB, linewidth=0.4,
           zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
lim = 1.4
ax.set_xlim(-lim, 0.8)
ax.set_ylim(-0.9, 0.8)
ax.set_xticks([-1, 0])
ax.set_yticks([-0.5, 0, 0.5])
ax.set_xlabel("Height per allele (SD)")
ax.set_ylabel("Trunk lean mass per allele (SD)")
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy2(str(out) + ".png", site / "fig1.png")
print("fig1 written")
