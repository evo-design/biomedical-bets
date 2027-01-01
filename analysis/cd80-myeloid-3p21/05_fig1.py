"""Figure 1: rs758800-C raises CD80 on monocytes and myeloid dendritic cells only, its eQTL genes in blood, fine-mapping
in monocyte expression studies, and its effects across 1,005 Swedish immune-cell traits."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "cd80-myeloid-3p21"
num = json.load(open(HERE / "numbers.json"))
o = pd.read_csv(RES / "orru_effects.tsv", sep="\t")
Z = 1.959964
MINUS = "\u2212"


def ticks(ax, vals, axis="x"):
    labs = [f"{v:g}".replace("-", MINUS) for v in vals]
    if axis == "x":
        ax.set_xticks(vals)
        ax.set_xticklabels(labs)
    else:
        ax.set_yticks(vals)
        ax.set_yticklabels(labs)


fig = new_figure(height_mm=100)

# ---------- A: CD80 by cell type, and plasma CD80 ----------
ROWS = [("Monocytes", "mono", PAL["blue"]), ("CD62L$^{+}$ myeloid DCs", "mdc62", PAL["blue"]),
        ("Myeloid DCs", "mdc", PAL["blue"]), ("CD62L$^{+}$ plasmacytoid DCs", "pdc62", PAL["mid"]),
        ("Plasmacytoid DCs", "pdc", PAL["mid"]), ("Granulocytes", "gran", PAL["mid"]),
        ("Plasma CD80", "plasma", PAL["dusty"])]
ax = mm_axes(fig, 40, 56, 36, 38)
style_axes(ax)
for i, (lab, k, col) in enumerate(ROWS):
    b, se = (num["plasma_cd80_beta"], num["plasma_cd80_se"]) if k == "plasma" else (num[f"orru_{k}_beta"],
                                                                                      num[f"orru_{k}_se"])
    ax.plot([b - Z * se, b + Z * se], [i, i], color=col, lw=0.9, solid_capstyle="butt")
    ax.scatter([b], [i], s=11, color=col, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
ax.axhline(len(ROWS) - 1.5, color=PAL["light"], lw=0.5, zorder=0)
ax.set_yticks(range(len(ROWS)))
ax.set_yticklabels([r[0] for r in ROWS])
ax.set_ylim(len(ROWS) - 0.4, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.set_xlim(-0.2, 0.8)
ticks(ax, [0, 0.3, 0.6])
ax.set_xlabel("CD80 per C allele (SD)")
panel_letter(fig, ax, "A", dx_mm=-38)

# ---------- B: z for every myeloid surface-level trait, by cell type ----------
GROUPS = [("mono", "Monocytes"), ("mdc", "Myeloid DCs"), ("pdc", "Plasmacytoid DCs"), ("dc", "All DCs"),
          ("gran", "Granulocytes"), ("other", "Other myeloid gates")]
COLS = [("other", "Other markers", PAL["mid"]), ("CD86", "CD86", PAL["violet_mid"]), ("CD80", "CD80", PAL["blue"])]
o["mk"] = np.where(o.marker.isin(["CD80", "CD86"]), o.marker, "other")
ax = mm_axes(fig, 118, 56, 50, 38)
style_axes(ax)
zb = norm.isf(num["set_bonf"] / 2)
for x in (-zb, zb):
    ax.axvline(x, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
for i, (g, _) in enumerate(GROUPS):
    s = o[o.cells == g].sort_values(["z", "acc"]).reset_index(drop=True)
    s["y"] = [i + ((k % 7) - 3) * 0.08 for k in range(len(s))]
    for zo, (mk, _, col) in enumerate(COLS):
        t = s[s.mk == mk]
        ax.scatter(t.z, t.y, s=6, color=col, lw=0, zorder=2 + zo)
for mk, lab, col in COLS[::-1]:
    ax.scatter([], [], s=6, color=col, lw=0, label=lab)
ax.legend(loc="lower right", handletextpad=0.1, borderaxespad=0.0)
ax.set_yticks(range(len(GROUPS)))
ax.set_yticklabels([f"{lab} ({int((o.cells == g).sum())})" for g, lab in GROUPS])
ax.set_ylim(len(GROUPS) - 0.5, -0.5)
ax.tick_params(axis="y", length=0, pad=2)
ax.set_xlim(-4, 16)
ticks(ax, [0, 5, 10, 15])
ax.set_xlabel("z per C allele")
panel_letter(fig, ax, "B", dx_mm=-34)

# ---------- C: eQTLGen genes (z for the C allele) ----------
e = pd.read_csv(RES / "eqtlgen_rs758800.tsv", sep="\t").head(8).reset_index(drop=True)
ax = mm_axes(fig, 20, 12, 28, 30)
style_axes(ax)
cols = [PAL["sage"] if g == "STAB1" else PAL["magenta"] if g == "NT5DC2" else PAL["mid"] for g in e.GeneSymbol]
ax.barh(range(len(e)), e.z_C, height=0.6, color=cols, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_yticks(range(len(e)))
ax.set_yticklabels([gene(g) for g in e.GeneSymbol])
ax.set_ylim(len(e) - 0.4, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.set_xlim(-30, 45)
ticks(ax, [-20, 0, 20, 40])
ax.set_xlabel("Whole-blood RNA (z)")
panel_letter(fig, ax, "C", dx_mm=-18)

# ---------- D: posterior probability of rs758800 in monocyte credible sets ----------
ot = pd.read_csv(RES / "ot_monocyte_sets.tsv", sep="\t")
ax = mm_axes(fig, 70, 12, 34, 30)
style_axes(ax)
for g, col, dx in (("STAB1", PAL["sage"], 0.97), ("NT5DC2", PAL["magenta"], 1.03)):
    s = ot[ot.gene == g]
    ax.scatter(s.nSamples * dx, s.posteriorProbability, s=12, color=col, lw=0, zorder=3)
ax.set_xscale("log")
ax.set_xlim(60, 1600)
ax.set_xticks([100, 300, 1000])
ax.set_xticklabels(["100", "300", "1,000"])
ax.minorticks_off()
ax.set_ylim(-0.05, 1.08)
ticks(ax, [0, 0.5, 1], axis="y")
ax.set_xlabel("Study size (people)")
ax.set_ylabel("Posterior probability")
for g, col, y in (("STAB1", PAL["sage"], 0.62), ("NT5DC2", PAL["magenta"], 0.48)):
    ax.scatter([480], [y], s=12, color=col, lw=0)
    ax.text(560, y, gene(g), fontsize=6, va="center")
panel_letter(fig, ax, "D", dx_mm=-14)

# ---------- E: BloodVariome, 1,005 traits ----------
bv = pd.read_csv(RES / "bv_rs758800_all.tsv", sep="\t")
ax = mm_axes(fig, 128, 12, 40, 30)
style_axes(ax)
hit = bv.trait.str.startswith("CD25 in") & bv.trait.str.contains("HLADR")
lp = -np.log10(bv.p)
ax.scatter(bv.beta_C[~hit], lp[~hit], s=4, color=PAL["mid"], lw=0, zorder=2)
ax.scatter(bv.beta_C[hit], lp[hit], s=8, color=PAL["violet"], lw=0, zorder=3)
ax.axhline(-np.log10(num["bv_threshold"]), color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.set_xlim(-0.45, 0.45)
ticks(ax, [-0.4, -0.2, 0, 0.2, 0.4])
ax.set_ylim(0, 19)
ax.set_xlabel("Effect per C allele (SD)")
ax.set_ylabel("$-$log$_{10}$ P")
panel_letter(fig, ax, "E", dx_mm=-14)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
