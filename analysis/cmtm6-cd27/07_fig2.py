"""Figure 2: plasma proteins at CMTM6 Thr91Ala, surface against plasma CD27 for four variants, and CD27 among the
proteins that co-purify with CMTM6 in BioPlex."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "cmtm6-cd27"
num = json.load(open(HERE / "numbers.json"))
bp = pd.read_csv(RES / "bioplex_cmtm6_partners.tsv", sep="\t")
Z = 1.959964

fig = new_figure(height_mm=52)

# ---------- A: plasma proteins at Ala91 (UKB-PPP) ----------
ax = mm_axes(fig, 13, 10, 30, 36)
style_axes(ax)
prots = [("PD-L1", "pdl1", PAL["sage"]), ("CD40", "cd40", PAL["sage"]), ("CD58", "cd58", PAL["mid"]),
         ("CD27", "cd27", PAL["blue"])]
for i, (lab, k, col) in enumerate(prots):
    b, se = num[f"plasma_{k}_beta"], num[f"plasma_{k}_se"]
    ax.plot([b - Z * se, b + Z * se], [i, i], color=col, lw=0.9, solid_capstyle="butt")
    ax.scatter([b], [i], s=12, color=col, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_yticks(range(len(prots)))
ax.set_yticklabels([p[0] for p in prots])
ax.set_ylim(len(prots) - 0.4, -0.6)
ax.set_xlim(-0.06, 0.12)
ax.set_xticks([-0.05, 0, 0.05, 0.1])
ax.set_xticklabels(["−0.05", "0", "0.05", "0.1"])
ax.set_xlabel("Plasma effect of Ala91 (SD)")
ax.tick_params(axis="y", length=0, pad=2)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------- B: surface CD27 on switched memory B (Sardinia) against plasma CD27 ----------
ax = mm_axes(fig, 58, 10, 36, 36)
style_axes(ax)
pts = [("CMTM6 Ala91", num["orru_sw_beta"], num["orru_sw_se"], num["plasma_cd27_beta"], num["plasma_cd27_se"],
        PAL["blue"], (-4, 7), "right"),
       ("CD40 variant", num["orru_cd40_sw_beta"], num["orru_cd40_sw_se"], num["plasma_cd27_cd40var_beta"],
        num["plasma_cd27_cd40var_se"], PAL["sage"], (-5, -6), "center"),
       ("LAPTM5 Ser135", num["orru_laptm5_sw_beta"], num["orru_laptm5_sw_se"], num["plasma_cd27_laptm5_beta"],
        num["plasma_cd27_laptm5_se"], PAL["violet"], (5, -9), "left"),
       ("CD27 missense", num["orru_cd27mis_sw_beta"], num["orru_cd27mis_sw_se"], num["plasma_cd27_cd27mis_beta"],
        num["plasma_cd27_cd27mis_se"], PAL["dusty"], (5, 0), "left")]
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
for lab, x, xse, yv, yse, col, off, ha in pts:
    ax.plot([x - Z * xse, x + Z * xse], [yv, yv], color=col, lw=0.6, zorder=2)
    ax.plot([x, x], [yv - Z * yse, yv + Z * yse], color=col, lw=0.6, zorder=2)
    ax.scatter([x], [yv], s=14, color=col, lw=0, zorder=3)
    g, rest = lab.split(" ", 1)
    ax.annotate(f"{gene(g)} {rest}", (x, yv), xytext=off, textcoords="offset points", fontsize=5.5, ha=ha,
                va="center")
ax.set_xlim(-0.8, 0.9)
ax.set_ylim(-0.12, 0.3)
ax.set_xticks([-0.5, 0, 0.5])
ax.set_xlabel("Surface CD27, switched memory B (SD)")
ax.set_ylabel("Plasma CD27 (SD)")
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------- C: share of single-pass type I membrane baits that co-purify CMTM6 ----------
ax = mm_axes(fig, 110, 10, 24, 36)
style_axes(ax)
cats = [("Type I\nmembrane", num["bioplex_type1_linked_pct"], PAL["mid"]),
        ("TNFR\nfamily", num["bioplex_tnfrsf_linked_pct"], PAL["blue"])]
for i, (lab, v, col) in enumerate(cats):
    ax.bar([i], [v], width=0.62, color=col, lw=0)
ax.text(0, num["bioplex_type1_linked_pct"] + 1.2, f"{num['bioplex_type1_linked']}/{num['bioplex_type1_n']}",
        fontsize=6, ha="center", va="bottom")
ax.text(1, num["bioplex_tnfrsf_linked_pct"] + 1.2, f"{num['bioplex_tnfrsf_linked']}/{num['bioplex_tnfrsf_n']}",
        fontsize=6, ha="center", va="bottom")
ax.set_xticks([0, 1])
ax.set_xticklabels([c[0] for c in cats], fontsize=5.5)
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 42)
ax.set_ylabel("Baits that co-purify CMTM6 (%)")
ax.tick_params(axis="x", length=0)
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------- D: the 46 HCT116 partners of CMTM6 by interaction probability ----------
ax = mm_axes(fig, 150, 10, 20, 36)
style_axes(ax)
h = bp[bp.cell_line == "HCT116"].sort_values(["pInt", "partner"], ascending=[False, True]).reset_index(drop=True)
hi = {"CD27": PAL["blue"], "CD40": PAL["sage"], "CD70": PAL["violet"]}
rng = np.random.default_rng(1)
x = rng.uniform(-0.25, 0.25, len(h))
for i, r in h.iterrows():
    col = hi.get(r.partner, PAL["mid"])
    ax.scatter([x[i]], [r.pInt], s=9 if r.partner in hi else 5, color=col, lw=0, zorder=3 if r.partner in hi else 2)
    if r.partner in hi:
        dy = {"CD27": 0.006, "CD40": -0.006, "CD70": 0.0}[r.partner]
        ax.annotate(r.partner, (x[i], r.pInt), xytext=(0.45, r.pInt + dy), textcoords="data", fontsize=5.5,
                    ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"],
                                                            shrinkA=1, shrinkB=2))
ax.set_xlim(-0.4, 1.0)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylim(0.82, 1.0)   # the lowest HCT116 partner has pInt 0.833
ax.set_yticks([0.85, 0.9, 0.95, 1.0])
ax.set_ylabel("Interaction probability")
panel_letter(fig, ax, "D", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
