"""Figure 1: Gly272Arg (rs6689014-T) leads the GCKD PAQR7 burden on plasma PI 18:0/18:2 and replicates in
independent datasets, without a clear chain-specific profile in CLSA."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

R = HERE / "results"
CG, CT, CO = PAL["magenta"], PAL["blue"], PAL["ink2"]
fig = new_figure(height_mm=112)


def pfmt(p, digits=1):
    if p >= 0.001:
        return f"P = {p:#.2g}"
    m, e = f"{p:.{digits}e}".split("e")
    return f"P = {m} × 10$^{{{int(e)}}}$"


# ------------------------------------------------------------------ A: the allele across datasets
ax = mm_axes(fig, 30, 64, 46, 40)
style_axes(ax)
c = pd.read_csv(R / "cohort_effects.tsv", sep="\t")
lab = {"GCKD": "GCKD (discovery)", "INTERVAL and EPIC-Norfolk": "INTERVAL and\nEPIC-Norfolk", "CLSA": "CLSA",
       "GeneRISK": "GeneRISK", "METSIM": "METSIM", "Knight ADRC": "Knight ADRC†"}
y = np.arange(len(c))[::-1]
for yy, (_, r) in zip(y, c.iterrows()):
    col = CG if r.dataset == "GCKD" else PAL["ink"]
    ax.plot([r.lo, r.hi], [yy, yy], color=col, lw=0.8, zorder=2)
    ax.scatter([r.beta], [yy], s=12, color=col, lw=0, zorder=3, marker="D" if r.dataset == "GCKD" else "o")
    ax.text(1.03, yy, pfmt(r.p, 0 if r.scale == "catalog row" else 1), transform=ax.get_yaxis_transform(), va="center", fontsize=5.5)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(y)
ax.set_yticklabels([lab[d] for d in c.dataset], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.3, 1.0)
ax.set_ylim(-0.6, len(c) - 0.4)
ax.set_xlabel("Effect of rs6689014-T on PI 18:0/18:2")
panel_letter(fig, ax, "A", dx_mm=-27, dy_mm=3)

# ------------------------------------------------------------------ B: GCKD per-variant effects
ax = mm_axes(fig, 112, 64, 54, 40)
style_axes(ax)
v = pd.read_csv(R / "gckd_variants.tsv", sep="\t", dtype={"mac": str})
b = pd.read_csv(R / "gckd_burden.tsv", sep="\t").iloc[0]
ax.axhspan(b.beta - 1.96 * b.se, b.beta + 1.96 * b.se, color=PAL["light"], lw=0, zorder=0)
ax.axhline(b.beta, color=PAL["ink2"], lw=0.5, ls="--", zorder=1)
ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
for _, r in v.iterrows():
    col = CG if r.rsid == "rs6689014" else CT if r.rsid == "rs140408744" else PAL["mid"]
    mac = int(r.mac) if r.mac.isdigit() else 2
    ax.plot([r.protein_pos] * 2, [r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], color=col, lw=0.6, zorder=2)
    ax.scatter([r.protein_pos], [r.beta], s=4 + 0.5 * mac, color=col, lw=0, zorder=3)
g272, t48 = (v[v.rsid == rs].iloc[0] for rs in ("rs6689014", "rs140408744"))
rare = v[~v.mac.str.isdigit()]
if not (rare.mac == "<3").all():
    raise RuntimeError(f"unexpected MAC labels {sorted(set(rare.mac))}")
for col, lab, sz in ((CG, f"Gly272Arg, {int(g272.mac)} copies", 4 + 0.5 * int(g272.mac)),
                     (CT, f"Tyr48Cys, {int(t48.mac)} copies", 4 + 0.5 * int(t48.mac)),
                     (PAL["mid"], f"{len(rare)} variants with fewer than 3 copies", 4 + 0.5 * 2)):
    ax.scatter([], [], s=sz, color=col, lw=0, label=lab)
ax.legend(loc="upper left", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1)
ax.text(352, b.beta + 0.12, "Burden", ha="right", va="bottom", fontsize=5.5)
ax.set_xlim(0, 356)
ax.set_ylim(-2.5, 6.4)
ax.set_xlabel("Amino acid position")
ax.set_ylabel("Effect in GCKD")
panel_letter(fig, ax, "B", dx_mm=-11, dy_mm=3)

# ------------------------------------------------------------------ C: CLSA lipid profile at the allele
ax = mm_axes(fig, 30, 11, 46, 40)
style_axes(ax)
p = pd.read_csv(R / "clsa_profile.tsv", sep="\t")
p = p[p.variant == "rs6689014"].reset_index(drop=True)
order = ["PI 18:0/18:2", "PI 16:0/18:2", "PI 18:0/18:1", "PI 16:0/18:1", "PI 18:0/20:4", "PC 18:0/18:2",
         "PC 18:0/18:1", "PE 18:0/18:2", "PE 18:0/18:1"]
p = p.set_index("lipid").loc[order].reset_index()
y = np.arange(len(p))[::-1]
for yy, (_, r) in zip(y, p.iterrows()):
    col = CG if r.lipid == "PI 18:0/18:2" else PAL["ink"]
    ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [yy, yy], color=col, lw=0.8, zorder=2)
    ax.scatter([r.beta], [yy], s=10, color=col, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(y)
ax.set_yticklabels(p.lipid, fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.35, 0.45)
ax.set_ylim(-0.6, len(p) - 0.4)
ax.set_xlabel("Effect of rs6689014-T in CLSA")
panel_letter(fig, ax, "C", dx_mm=-27, dy_mm=3)

# ------------------------------------------------------------------ D: GCKD burden by kidney function
ax = mm_axes(fig, 120, 11, 46, 30)
style_axes(ax)
e = pd.read_csv(R / "gckd_egfr.tsv", sep="\t")
elab = {"all": "All", "higher eGFR": "eGFR > 45", "lower eGFR": "eGFR ≤ 45"}
y = np.arange(len(e))[::-1]
for yy, (_, r) in zip(y, e.iterrows()):
    ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [yy, yy], color=PAL["ink"], lw=0.8, zorder=2)
    ax.scatter([r.beta], [yy], s=10, color=PAL["ink"], lw=0, zorder=3)
    ax.text(r.beta, yy + 0.22, f"n = {int(r.n):,}", ha="center", va="bottom", fontsize=5.5)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(y)
ax.set_yticklabels([elab[s] for s in e.stratum], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.1, 1.1)
ax.set_ylim(-0.5, len(e) - 0.3)
ax.set_xlabel(f"{gene('PAQR7')} burden effect in GCKD")
panel_letter(fig, ax, "D", dx_mm=-19, dy_mm=3)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "paqr7-gly272arg"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
