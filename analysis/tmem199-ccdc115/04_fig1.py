"""Step 4: Figure 1 (reads results/ only; seconds). Writes figures/fig1.{pdf,png} and the site copy."""
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle, Ellipse

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, LEAD, RES, SITE  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, gene, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

C_MS, C_OL, C_SO = PAL["blue"], PAL["sage"], PAL["magenta"]
C_ASM, C_SUB, C_OTH = PAL["violet"], PAL["dusty"], PAL["mid"]


def t(name):
    return pd.read_csv(RES / name, sep="\t")


def ci(beta, se):
    return beta - 1.959964 * se, beta + 1.959964 * se


fig = new_figure(height_mm=116)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 3, 62, 62, 50)
ax.set_xlim(0, 100); ax.set_ylim(0, 80); ax.axis("off")
# ER membrane with the assembly complex
ax.add_patch(Rectangle((2, 50), 40, 4, fc=PAL["light"], ec="none"))
ax.text(2, 56, "ER membrane", ha="left", va="bottom", fontsize=6)
ax.add_patch(Ellipse((14, 47), 9, 7, fc=PAL["violet_light"], ec="none"))
ax.add_patch(Ellipse((22, 47), 9, 7, fc=PAL["violet_mid"], ec="none"))
ax.text(18, 39.5, "TMEM199\u2013CCDC115\nassembly factors", ha="center", va="top", fontsize=6)
ax.add_patch(FancyArrowPatch((32, 47), (54, 47), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
ax.text(43, 49, "Vo assembly", ha="center", va="bottom", fontsize=6)
# V-ATPase on a lysosome/vesicle membrane: V1 head above, Vo ring in the membrane, subunit f = RNASEK
ax.add_patch(Rectangle((56, 50), 42, 4, fc=PAL["light"], ec="none"))
for k, dx in enumerate((-6, 0, 6)):
    ax.add_patch(Ellipse((77 + dx, 70), 6, 9, fc=PAL["blue_light"], ec="none"))
ax.plot([77, 77], [57, 65.5], color=PAL["blue"], lw=1.4)
ax.text(87, 72, "V1", ha="left", va="center", fontsize=6)
ax.add_patch(FancyBboxPatch((66, 49.5), 22, 5, boxstyle="round,pad=0,rounding_size=2.0", fc=PAL["dusty"], ec="none"))
ax.add_patch(Rectangle((88.5, 49.5), 3, 5, fc=PAL["peach"], ec="none"))
ax.text(90, 47.5, "f (RNASEK)", ha="center", va="top", fontsize=6)
ax.text(64.5, 52, "Vo", ha="right", va="center", fontsize=6)
# the locus
y0 = 14
sc = lambda p: 6 + 88 * (p - 6995000) / (7016000 - 6995000)
genes = t("genes.tsv").set_index("gene")
for g in ["ALOX12", "RNASEK"]:
    s, e = genes.loc[g, "start"], genes.loc[g, "end"]
    ax.add_patch(Rectangle((sc(s), y0 - 1.6), sc(e) - sc(s), 3.2, fc=PAL["mid2"], ec="none"))
    ax.add_patch(FancyArrowPatch((sc(e) - 0.2, y0), (sc(e) + 2.8, y0), arrowstyle="-|>", mutation_scale=5, color=PAL["ink2"], lw=0.6))
    ax.text((sc(s) + sc(e)) / 2, y0 - 3.2, gene(g), ha="center", va="top", fontsize=6)
ax.plot([4, 96], [y0, y0], color=PAL["ink2"], lw=0.5, zorder=0)
xl = sc(LEAD[1])
ax.plot([xl, xl], [y0 + 2, y0 + 7], color=INK, lw=0.6)
ax.plot([xl], [y0 + 2], marker="v", ms=3.0, color=INK)
ax.text(xl, y0 + 8, "rs312462 (G>A, synonymous)", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-1)

# ------------------------------------------------------------------ B: effects in the same donors
ms = t("lead_ms.tsv").set_index("gene")
aff = t("affinity.tsv")
disc = t("affinity_disc.tsv")
d = disc[disc.gene == "CCDC115"].iloc[0]
rows = [("CCDC115, MS (rs11571337)", d["BETA.mass.spec"], d["SE.mass.spec"], C_MS, "o", True),
        ("CCDC115, SomaLogic (rs11571337)", d["BETA.affinity"], d["SE.affinity"], C_SO, "^", False)]
for g in ["ATP6V1F", "CCDC115", "TMEM199"]:
    a = aff[aff.gene == g].sort_values("platform", ascending=False)
    for _, x in a.iterrows():
        rows.append((f"{g}, {x.platform}", x["BETA.affinity"], x["SE.affinity"], C_OL if x.platform == "Olink" else C_SO,
                     "s" if x.platform == "Olink" else "^", False))
    rows.append((f"{g}, MS", ms.loc[g, "BETA"], ms.loc[g, "se"], C_MS, "o", True))
ax = mm_axes(fig, 102, 64, 25, 46)
style_axes(ax)
for i, (lab, b, se, col, mk, fill) in enumerate(rows):
    lo, hi = ci(b, se)
    ax.plot([lo, hi], [i, i], color=col, lw=0.8, zorder=2)
    ax.plot([b], [i], mk, ms=3.2, mfc=col if fill else "white", mec=col, mew=0.8, zorder=3)
for i in range(len(rows) - 1):
    if rows[i][0].split(",")[0] != rows[i + 1][0].split(",")[0] or ("rs11" in rows[i][0]) != ("rs11" in rows[i + 1][0]):
        ax.axhline(i + 0.5, color=PAL["light"], lw=0.5)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.2, 0.9); ax.set_xticks([0, 0.4, 0.8])
ax.set_xlabel("Effect per allele (s.d.)")
panel_letter(fig, ax, "B", dx_mm=-41)

# ------------------------------------------------------------------ C: which V-ATPase proteins moved
cov = t("coverage.tsv")
cov = cov[cov.gwas_tested].drop_duplicates("hgnc_symbol")
asm = cov[cov.role == "assembly factor"].sort_values("hgnc_symbol")
sub = cov[cov.role == "subunit"].sort_values("hgnc_symbol")
items = [(x.hgnc_symbol, bool(x.target_at_lead), C_ASM) for x in asm.itertuples()] + \
        [(x.hgnc_symbol, bool(x.target_at_lead), C_SUB) for x in sub.itertuples()]
ax = mm_axes(fig, 135, 64, 36, 46)
ax.axis("off")
per_col = math.ceil(len(items) / 2)   # two columns
ax.set_xlim(0, 2); ax.set_ylim(-0.5, per_col)
for k, (g, hit, col) in enumerate(items):
    cx, cy = k // per_col, per_col - 0.6 - (k % per_col)
    ax.add_patch(Rectangle((cx + 0.02, cy - 0.38), 0.14, 0.76, fc=col if hit else "white", ec=col, lw=0.6))
    ax.text(cx + 0.22, cy, g, ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-3, dy_mm=-1)

# ------------------------------------------------------------------ D: LD in the region
ld = t("ld.tsv")
lab = {"rs11571337": "CCDC115 lead (SomaLogic)", "rs2271316": "ALOX12 cis lead (SomaLogic); 12-HETE",
       "rs434844": "ALOX12 protein; platelet volume"}
ax = mm_axes(fig, 14, 12, 66, 36)
style_axes(ax)
# PJL+BEB as filled circles, EUR as larger open squares drawn on top, so both stay visible where r2 values coincide
mk = {"PJL+BEB": ("o", C_MS, 3.0, C_MS), "EUR": ("s", C_OTH, 4.6, "none")}
for p, (m, col, size, face) in mk.items():
    x = ld[ld.population == p]
    ax.plot(x.pos / 1e6, x.r2, m, ms=size, mec=col, mfc=face, mew=0.8, lw=0, label=p, zorder=3)
ax.plot([LEAD[1] / 1e6], [1.0], "D", ms=3.6, color=INK)
ax.annotate("rs312462", (LEAD[1] / 1e6, 1.0), xytext=(5, 0), textcoords="offset points", fontsize=6, va="center")
x = ld[(ld.snp == "rs11571337") & (ld.population == "PJL+BEB")].iloc[0]
ax.annotate(lab["rs11571337"], (x.pos / 1e6, x.r2), xytext=(5, -7), textcoords="offset points", fontsize=6, va="center")
for rs, (tx, ty) in {"rs434844": (7.0060, 0.36), "rs2271316": (7.0105, 0.56)}.items():
    x = ld[(ld.snp == rs) & (ld.population == "PJL+BEB")].iloc[0]
    ax.annotate(lab[rs], (x.pos / 1e6, x.r2 + 0.03), xytext=(tx, ty), textcoords="data", fontsize=6, ha="right",
                va="center", arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.4, shrinkA=1, shrinkB=2))
for g in ["ALOX12", "RNASEK"]:
    s, e = genes.loc[g, "start"] / 1e6, genes.loc[g, "end"] / 1e6
    ax.add_patch(Rectangle((s, -0.16), e - s, 0.05, fc=PAL["mid2"], ec="none", clip_on=False))
    ax.text((s + e) / 2, -0.09, gene(g), ha="center", va="bottom", fontsize=6)
ax.set_xlim(6.994, 7.016)
ax.set_ylim(-0.18, 1.15)
ax.set_yticks([0, 0.5, 1.0]); ax.spines["left"].set_bounds(0, 1.0)
ax.set_xticks([6.995, 7.000, 7.005, 7.010, 7.015])
ax.set_xticklabels(["6.995", "7.000", "7.005", "7.010", "7.015"])
ax.set_xlabel("Chromosome 17 position (Mb, GRCh38)")
ax.set_ylabel("r\u00b2 with rs312462")
ax.legend(loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.1, bbox_to_anchor=(0.02, 0.78))
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ E: GTEx eQTLs of rs312462-A
gt = t("gtex.tsv")
tis = {"Adipose_Visceral_Omentum": "visceral fat", "Artery_Tibial": "tibial artery", "Esophagus_Mucosa": "esophagus mucosa",
       "Vagina": "vagina", "Colon_Sigmoid": "sigmoid colon", "Thyroid": "thyroid"}
gt["lab"] = [f"{g}, {tis[s]}" for g, s in zip(gt.gene, gt.tissue)]
gt["is_rnasek"] = gt.gene == "RNASEK"
gt = gt.sort_values(["is_rnasek", "gene", "nes"], ascending=[True, True, True]).reset_index(drop=True)
ax = mm_axes(fig, 132, 12, 38, 36)
style_axes(ax)
for i, x in gt.iterrows():
    ax.barh(i, x.nes, height=0.6, color=PAL["peach"] if x.is_rnasek else C_OTH, lw=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(gt)))
ax.set_yticklabels([gene(g.replace("-", "\u2010")) + ", " + tis[s] for g, s in zip(gt.gene, gt.tissue)])
ax.set_ylim(-0.6, len(gt) - 0.4)
ax.set_xlim(-0.5, 0.85); ax.set_xticks([-0.4, 0, 0.4, 0.8])
ax.set_xlabel("GTEx effect of A allele (NES)")
panel_letter(fig, ax, "E", dx_mm=-40)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1.pdf, figures/fig1.png and the site copy")
