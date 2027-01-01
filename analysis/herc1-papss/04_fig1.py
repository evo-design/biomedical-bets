"""Step 4: Figure 1 (reads results/ only; seconds). Writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, RES, SITE  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, gene, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

C_MS, C_SO, C_H = PAL["blue"], PAL["magenta"], PAL["sage"]


def t(name):
    return pd.read_csv(RES / name, sep="\t")


def ci(beta, se):
    return beta - 1.959964 * se, beta + 1.959964 * se


fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: schematic
ann = t("annotation.tsv").iloc[0]
NUM = json.load(open(RES.parent / "numbers.json"))
ax = mm_axes(fig, 3, 56, 88, 44)
ax.set_xlim(0, 100); ax.set_ylim(0, 50); ax.axis("off")
L = float(ann.herc1_length)
x0, x1, yh = 4, 60, 41
sc = lambda aa: x0 + (x1 - x0) * aa / L
ax.add_patch(Rectangle((x0, yh - 1.4), x1 - x0, 2.8, fc=PAL["violet_light"], ec="none"))
ax.text(x0, yh + 2.6, f"HERC1 (E3 ubiquitin ligase, {int(L):,} residues)", ha="left", va="bottom", fontsize=6)
xv = sc(76)
ax.plot([xv, xv], [yh - 1.4, yh - 5.5], color=INK, lw=0.6)
ax.plot([xv], [yh - 5.5], marker="v", ms=3.0, color=INK)
ax.text(xv + 1.2, yh - 6.0, f"D76E (rs376195217-C; about {NUM['freq_sas']['pct_approx']:.0f}% in South Asians)", ha="left", va="center", fontsize=6)
# PAPS synthases: N-terminal APS kinase and C-terminal ATP sulfurylase domains
for lab, y in [("PAPSS1", 21), ("PAPSS2", 12)]:
    ax.add_patch(FancyBboxPatch((14, y - 3), 13, 6, boxstyle="round,pad=0,rounding_size=1.2", fc=PAL["blue_light"], ec="none"))
    ax.add_patch(FancyBboxPatch((28, y - 3), 17, 6, boxstyle="round,pad=0,rounding_size=1.2", fc=PAL["dusty"], ec="none"))
    ax.text(12.5, y, lab, ha="right", va="center", fontsize=6)
ax.text(20.5, 25.5, "APS kinase", ha="center", va="bottom", fontsize=6)
ax.text(36.5, 25.5, "ATP sulfurylase", ha="center", va="bottom", fontsize=6)
ax.add_patch(FancyArrowPatch((47, 16.5), (57, 16.5), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
ax.text(59, 16.5, "PAPS, the sulfate donor\nfor all sulfotransferases", ha="left", va="center", fontsize=6)
ax.text(2, 3, "C allele: both synthases lower in plasma; whether sulfation changes is untested", ha="left", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-1)

# ------------------------------------------------------------------ B: effects per C allele
ms = t("lead_ms.tsv").set_index("gene")
aff = t("affinity.tsv").iloc[0]
h = t("height.tsv").iloc[0]
rows = [("Height, Kim et al.", h.beta, h.se, C_H, "o", True),
        ("PAPSS2, MS", ms.loc["PAPSS2", "BETA"], ms.loc["PAPSS2", "se"], C_MS, "o", True),
        ("PAPSS1, SomaLogic", aff["BETA.affinity"], aff["SE.affinity"], C_SO, "^", False),
        ("PAPSS1, MS", ms.loc["PAPSS1", "BETA"], ms.loc["PAPSS1", "se"], C_MS, "o", True)]
ax = mm_axes(fig, 128, 64, 40, 34)
style_axes(ax)
for i, (lab, b, se, col, mk, fill) in enumerate(rows):
    lo, hi = ci(b, se)
    ax.plot([lo, hi], [i, i], color=col, lw=0.8, zorder=2)
    ax.plot([b], [i], mk, ms=3.2, mfc=col if fill else "white", mec=col, mew=0.8, zorder=3)
ax.axhline(0.5, color=PAL["light"], lw=0.5)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.7, 0.15); ax.set_xticks([-0.6, -0.4, -0.2, 0])
ax.set_xlabel("Effect per C allele (s.d.)")
panel_letter(fig, ax, "B", dx_mm=-30)

# ------------------------------------------------------------------ C: shared tryptic peptides
tr = t("tryptic.tsv").set_index("rule")
ax = mm_axes(fig, 36, 12, 48, 30)
style_axes(ax)
rules = [("fully cleaved, 7-25 residues", "Fully cleaved"), ("up to 1 missed cleavage, 7-30 residues", "Up to 1 missed\ncleavage")]
ylab, y = [], 0
for key, lab in rules:
    v = tr.loc[key]
    for p in ["PAPSS2", "PAPSS1"]:
        n, s = v[f"n_{p}"], v.n_shared
        ax.barh(y, n - s, height=0.62, color=PAL["blue_light"], lw=0)
        ax.barh(y, s, left=n - s, height=0.62, color=PAL["magenta"], lw=0)
        ax.text(n + 1.5, y, f"{s} of {n} shared", ha="left", va="center", fontsize=6)
        ylab.append(f"{p}, {lab.lower().replace(chr(10), ' ')}" if False else p)
        y += 1
    y += 0.5
ax.set_yticks([0, 1, 2.5, 3.5]); ax.set_yticklabels(["PAPSS2", "PAPSS1", "PAPSS2", "PAPSS1"])
ax.text(-24, 0.5, "Fully\ncleaved", ha="right", va="center", fontsize=6)
ax.text(-24, 3.0, "Up to 1\nmissed", ha="right", va="center", fontsize=6)
ax.set_xlim(0, 120); ax.set_xticks([0, 30, 60, 90])
ax.set_ylim(-0.6, 4.1)
ax.set_xlabel("Tryptic peptides, 7 to 25 or 30 residues")
panel_letter(fig, ax, "C", dx_mm=-30)

# ------------------------------------------------------------------ D: frequency of the C allele
fr = t("freq.tsv")
keep = [("Genes & Health (source study)", "British Bangladeshi and Pakistani", "Genes & Health"),
        ("1000 Genomes phase 3", "BEB", "1000G Bengali"), ("1000 Genomes phase 3", "PJL", "1000G Punjabi"),
        ("1000 Genomes phase 3", "SAS", "1000G South Asian"), ("gnomAD (Open Targets)", "SAS", "gnomAD South Asian"),
        ("gnomAD (Open Targets)", "NFE", "gnomAD European"), ("1000 Genomes phase 3", "EUR", "1000G European")]
ax = mm_axes(fig, 126, 12, 42, 34)
style_axes(ax)
for i, (s, p, lab) in enumerate(keep[::-1]):
    f = fr[(fr.source == s) & (fr.population == p)].freq.iloc[0]
    col = PAL["mid"] if p in ("NFE", "EUR") else PAL["peach"]
    if f > 0:
        ax.barh(i, 100 * f, height=0.62, color=col, lw=0)
    else:
        n = int(fr[(fr.source == s) & (fr.population == p)].n.iloc[0])
        ax.text(1.2e-3, i, f"0 of {2 * n:,} chromosomes", ha="left", va="center", fontsize=6)
ax.set_xscale("log")
ax.set_xlim(1e-3, 30)
ax.set_xticks([1e-3, 1e-2, 1e-1, 1, 10]); ax.set_xticklabels(["0.001", "0.01", "0.1", "1", "10"])
ax.set_yticks(range(len(keep))); ax.set_yticklabels([k[2] for k in keep[::-1]])
ax.set_ylim(-0.6, len(keep) - 0.4)
ax.set_xlabel("C allele frequency (%)")
panel_letter(fig, ax, "D", dx_mm=-28)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1.pdf, figures/fig1.png and the site copy")
