#!/usr/bin/env python3
"""Figure 1: the GPT-region haplotype lowers ALT but leaves AST unchanged, in MVP and in two other cohorts.
Reads results/lookups.tsv and results/tests.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
L = pd.read_csv(RES / "lookups.tsv", sep="\t")
T = json.loads((RES / "tests.json").read_text())
MVP, UG, PAN = "MVP African ancestry", "Uganda", "UK Biobank African ancestry"
HAP, LEAD, HAPC, ASTC = "rs73716220", "rs201082887", PAL["blue"], PAL["magenta"]


def g(cohort, trait, variant):
    m = L[(L.cohort == cohort) & (L.trait == trait) & (L.variant == variant)]
    assert len(m) == 1, (cohort, trait, variant)
    return m.iloc[0]


def ticks(ax, axis, vals):
    lab = [("−" + f"{abs(v):g}") if v < 0 else f"{v:g}" for v in vals]
    if axis == "x":
        ax.set_xticks(vals)
        ax.set_xticklabels(lab)
    else:
        ax.set_yticks(vals)
        ax.set_yticklabels(lab)


fig = new_figure(height_mm=52)
BOT, H = 11, 36


# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 6, BOT, 34, H)
x = np.linspace(-3.2, 3.6, 400)
for mu, col in ((0.0, PAL["mid"]), (-0.6, HAPC)):
    y = stats.norm.pdf(x, mu, 1)
    ax.plot(x, y, color=col, lw=1.0)
    ax.fill_between(x[x >= 1.5], 0, y[x >= 1.5], color=col, alpha=0.25, lw=0)
ax.axvline(1.5, color=INK, lw=0.6, ls=(0, (3, 2)))
ax.text(1.6, 0.47, "Upper limit\nof normal", fontsize=6, va="top", ha="left")
ax.plot([1.75, 2.15], [0.29, 0.29], color=PAL["mid"], lw=1.0)
ax.text(2.25, 0.29, "Non-carriers", fontsize=6, ha="left", va="center")
ax.plot([1.75, 2.15], [0.23, 0.23], color=HAPC, lw=1.0)
ax.text(2.25, 0.23, "Carriers", fontsize=6, ha="left", va="center")
ax.set_xlim(-3.2, 3.6)
ax.set_ylim(0, 0.5)
ax.set_yticks([])
ax.set_xticks([])
ax.set_xlabel("ALT at equal liver injury")
style_axes(ax)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "A", dx_mm=-5)

# ---------------------------------------------------------------- B: MVP liver tests, haplotype tags
ax = mm_axes(fig, 63, BOT, 27, H)
traits = [("ALT", "ALT, mean"), ("ALT_max", "ALT, maximum"), ("AST", "AST, mean"), ("AST_max", "AST, maximum"),
          ("albumin", "Albumin")]
for i, (t, lab) in enumerate(traits):
    for k, (v, mk, off) in enumerate(((HAP, "o", 0.15), (LEAD, "s", -0.15))):
        r = g(MVP, t, v)
        col = HAPC if t.startswith("ALT") else (ASTC if t.startswith("AST") else PAL["ink2"])
        ax.plot([r.ci_lo, r.ci_hi], [-i + off, -i + off], color=col, lw=0.8)
        ax.plot(r.beta, -i + off, mk, ms=3, color=col, mfc=col if k == 0 else "white", mew=0.7)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks([-i for i in range(len(traits))])
ax.set_yticklabels([lab for _, lab in traits])
ax.set_ylim(-len(traits) + 0.4, 0.6)
ax.set_xlim(-0.28, 0.05)
ticks(ax, "x", [-0.25, -0.2, -0.15, -0.1, -0.05, 0])
ax.set_xticklabels(["−0.25", "", "−0.15", "", "−0.05", "0"])
ax.set_xlabel("Effect per allele (SD)")
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-22)

# ---------------------------------------------------------------- C: AST against ALT, haplotype and liver controls
ax = mm_axes(fig, 104, BOT, 26, H)
pts = [(HAP, "Haplotype A", HAPC, "o", True), (LEAD, "Lead G", HAPC, "s", False),
       ("rs738409", f"{gene('PNPLA3')} G", PAL["violet"], "D", True), ("rs6834314", f"{gene('HSD17B13')} G", PAL["sage"], "D", True)]
for v, lab, col, mk, filled in pts:
    a, s = g(MVP, "ALT", v), g(MVP, "AST", v)
    ax.errorbar(a.beta, s.beta, xerr=1.96 * a.se, yerr=1.96 * s.se, fmt=mk, ms=3, color=col,
                mfc=col if filled else "white", mew=0.7, elinewidth=0.7, capsize=0, label=lab)
lim = np.array([-0.3, 0.2])
ax.plot(lim, lim, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlim(-0.3, 0.2)
ax.set_ylim(-0.12, 0.2)
ticks(ax, "x", [-0.2, -0.1, 0, 0.1, 0.2])
ticks(ax, "y", [-0.1, 0, 0.1, 0.2])
ax.set_xlabel("ALT effect (SD)")
ax.set_ylabel("AST effect (SD)")
style_axes(ax)
ax.legend(loc="upper left", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: three cohorts
ax = mm_axes(fig, 152, BOT, 18, H)
rows = [(MVP, "ALT", "MVP ALT"), (MVP, "AST", "MVP AST"), (UG, "ALT", "Uganda ALT"), (UG, "AST", "Uganda AST"),
        (PAN, "ALT", "UKB ALT"), (PAN, "AST", "UKB AST"), (PAN, "GGT", "UKB GGT")]
ys = [0, -1, -2.4, -3.4, -4.8, -5.8, -6.8]
for (c, t, lab), y in zip(rows, ys):
    r = g(c, t, HAP)
    col = HAPC if t == "ALT" else (ASTC if t == "AST" else PAL["ink2"])
    ax.plot([r.ci_lo, r.ci_hi], [y, y], color=col, lw=0.8)
    ax.plot(r.beta, y, "o", ms=3, color=col, mec="none")
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks(ys)
ax.set_yticklabels([lab for _, _, lab in rows])
ax.set_ylim(ys[-1] - 0.6, 0.6)
ax.set_xlim(-0.36, 0.1)
ticks(ax, "x", [-0.3, -0.2, -0.1, 0, 0.1])
ax.set_xticklabels(["−0.3", "", "", "0", ""])
ax.set_xlabel("Effect of A (SD)")
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-17)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "gpt-alt-ast"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
