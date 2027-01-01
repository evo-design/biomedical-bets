#!/usr/bin/env python3
"""Figure 1: how often mouse null phenotypes and human pLoF burden effects point the same way, by phenotype class."""
import shutil
import sys

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from common import FIG, PRIMARY, RES, REPO, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

rb = pd.read_csv(RES / "robustness.tsv", sep="\t").set_index("analysis")
mc = pd.read_csv(RES / "mask_contrast.tsv", sep="\t")
J0 = pd.read_csv(RES / "challenge_pairs.tsv", sep="\t")
LB = pd.read_csv(RES / "lipid_blood_pairs.tsv", sep="\t")
C_MET, C_MEAS, C_LB = PAL["magenta"], PAL["mauve"], PAL["violet"]


def ci(c, n):
    lo, hi = binomtest(int(c), int(n)).proportion_ci(method="wilson")
    return 100 * c / n, 100 * lo, 100 * hi


fig = new_figure(height_mm=112)

# ---------------- A: agreement by phenotype class ----------------
axA = mm_axes(fig, 27, 64, 36, 40)
rowsA = [("Metabolic, all", f"challenge_{PRIMARY}_p<0.05", C_MET), ("Adiposity", "challenge_adiposity_p<0.05", C_MET),
         ("Glycemia", "challenge_glycemia_p<0.05", C_MET), ("Liver", "challenge_liver_p<0.05", C_MET),
         ("Measured metabolic", "measured_p<0.05", C_MEAS),
         ("Lipids", "lb_lipids_p<0.05", C_LB), ("Blood counts", "lb_blood_p<0.05", C_LB)]
ys = [0, -1, -2, -3, -4.4, -5.8, -6.8]
for (lab, key, col), y in zip(rowsA, ys):
    r = rb.loc[key]
    m, lo, hi = ci(r.concordant, r.n)
    axA.plot([lo, hi], [y, y], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
    axA.scatter([m], [y], s=16 if lab not in ("Adiposity", "Glycemia", "Liver") else 11, color=col,
                edgecolor="none", zorder=3)
axA.axvline(50, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axA.set_yticks(ys)
axA.set_yticklabels([r[0] for r in rowsA], fontsize=6)
for t, lab in zip(axA.get_yticklabels(), [r[0] for r in rowsA]):
    if lab in ("Adiposity", "Glycemia", "Liver"):
        t.set_x(-0.04)
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.set_xlim(15, 100)
axA.set_ylim(-7.4, 0.6)
axA.set_xticks([25, 50, 75, 100])
axA.set_xlabel("Same direction (%)", fontsize=6.5)
style_axes(axA)
axA.spines["left"].set_visible(False)
panel_letter(fig, axA, "A", dx_mm=-25, dy_mm=2)

# ---------------- B: agreement by human P threshold ----------------
axB = mm_axes(fig, 82, 64, 30, 40)
thr = [("0.05", "p<0.05", "p<0.05"), ("$10^{-3}$", "p<0.001", "p<0.001"), ("$10^{-4}$", "p<0.0001", "p<0.0001")]
for pref, col, lab in [(f"challenge_{PRIMARY}_", C_MET, "Metabolic"), ("lb_all_", C_LB, "Lipids and blood")]:
    xs, ms, los, his = [], [], [], []
    for i, (_, k, _) in enumerate(thr):
        r = rb.loc[pref + k]
        m, lo, hi = ci(r.concordant, r.n)
        xs.append(i + (-0.06 if pref.startswith("ch") else 0.06))
        ms.append(m), los.append(lo), his.append(hi)
    axB.plot(xs, ms, color=col, lw=0.8, zorder=2)
    axB.vlines(xs, los, his, color=col, lw=0.8, zorder=2)
    axB.scatter(xs, ms, s=14, color=col, edgecolor="none", zorder=3)
    axB.text(2.15, ms[-1] + (3 if pref.startswith("lb") else -3), lab, fontsize=5.5, va="center", ha="left")
axB.axhline(50, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axB.set_xticks(range(3))
axB.set_xticklabels([t[0] for t in thr])
axB.set_xlim(-0.4, 2.1)
axB.set_ylim(10, 100)
axB.set_yticks([25, 50, 75, 100])
axB.set_xlabel("Human P below", fontsize=6.5)
axB.set_ylabel("Same direction (%)", fontsize=6.5)
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-11, dy_mm=2)

# ---------------- C: agreement by burden mask ----------------
axC = mm_axes(fig, 137, 64, 30, 40)
# Backman mask suffixes give the frequency limit in percent without the decimal point (.1 = 1%, .0001 = 0.001%)
order = [("singleton", "Single"), (".0001", "0.001"), (".001", "0.01"), (".01", "0.1"), (".1", "1")]
m05 = mc[mc.p_thr == 0.05]
for fam, ls, mk_face in [("M1", "-", True), ("M3", (0, (2, 1.5)), False)]:
    for col_rate, col_c, col_n, col in [("metab_rate", "metab_conc", "metab_n", C_MET),
                                         ("lb_rate", "lb_conc", "lb_n", C_LB)]:
        xs, ms = [], []
        for i, (suf, _) in enumerate(order):
            name = f"{fam}.singleton" if suf == "singleton" else fam + suf
            r = m05[m05["mask"] == name].iloc[0]
            xs.append(i)
            ms.append(100 * r[col_rate])
        axC.plot(xs, ms, color=col, lw=0.8, ls=ls, zorder=2)
        axC.scatter(xs, ms, s=12, facecolor=col if mk_face else "white", edgecolor=col, lw=0.7, zorder=3)
axC.axhline(50, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axC.set_xticks(range(len(order)))
axC.set_xticklabels([o[1] for o in order], fontsize=5.5)
axC.set_xlim(-0.4, len(order) - 0.6)
axC.set_ylim(40, 70)
axC.set_yticks([40, 50, 60, 70])
axC.set_xlabel("Allele frequency limit (%)", fontsize=6.5)
axC.set_ylabel("Same direction (%)", fontsize=6.5)
style_axes(axC)
# legend for line styles
axC.plot([0.05, 0.17], [0.97, 0.97], color=INK, lw=0.8, transform=axC.transAxes, clip_on=False)
axC.text(0.2, 0.97, "pLoF", transform=axC.transAxes, fontsize=5.5, va="center")
axC.plot([0.05, 0.17], [0.89, 0.89], color=INK, lw=0.8, ls=(0, (2, 1.5)), transform=axC.transAxes, clip_on=False)
axC.text(0.2, 0.89, "pLoF + deleterious missense", transform=axC.transAxes, fontsize=5.5, va="center")
panel_letter(fig, axC, "C", dx_mm=-11, dy_mm=2)


# ---------------- D, E: human z by mouse call ----------------
def strip(ax, df, labels, title_y, col):
    rng = np.random.default_rng(1)
    S = df[df.p < 0.05].copy()
    S["z"] = S.beta / S.se
    for i, d in enumerate([-1, 1]):
        x = S[S.mouse_dir == d]
        jit = rng.uniform(-0.28, 0.28, len(x))
        agree = (np.sign(x.z) == d).to_numpy()
        ax.scatter(i + jit[agree], np.clip(x.z[agree], -9.5, 9.5), s=4, color=col, edgecolor="none",
                   zorder=3, alpha=0.9)
        ax.scatter(i + jit[~agree], np.clip(x.z[~agree], -9.5, 9.5), s=4, facecolor="white",
                   edgecolor=col, lw=0.4, zorder=3)
    ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(labels, fontsize=6)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(-10, 10)
    ax.set_yticks([-8, -4, 0, 4, 8])
    ax.set_ylabel(title_y, fontsize=6.5)
    style_axes(ax)


axD = mm_axes(fig, 27, 12, 55, 36)
strip(axD, J0, ["Knockout protected", "Knockout harmed"], "Human pLoF effect (z)", C_MET)
panel_letter(fig, axD, "D", dx_mm=-25, dy_mm=2)
axE = mm_axes(fig, 112, 12, 55, 36)
strip(axE, LB, ["Knockout trait decreased", "Knockout trait increased"], "Human pLoF effect (z)", C_LB)
panel_letter(fig, axE, "E", dx_mm=-11, dy_mm=2)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
