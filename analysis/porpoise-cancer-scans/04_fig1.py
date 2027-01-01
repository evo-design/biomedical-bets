#!/usr/bin/env python3
"""Figures 1 and 2 of porpoise-cancer-scans.

Figure 1: one harbor porpoise row carries the excess of gene-loss associations and every q < 0.1 hit.
Figure 2: how the result depends on weighting, assembly, and model, and an exploratory look at single-source species.
Reads results/ and numbers.json only. Writes figures/fig{1,2}.{pdf,png} and copies the PNGs to
site/assets/figures/porpoise-cancer-scans/.
"""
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
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "porpoise-cancer-scans"
N = json.loads((HERE / "numbers.json").read_text())
MAG, BLUE, VIO, GREY, DARK, LIGHT = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"], PAL["ink2"], PAL["light"]
PORP, NMR, FERRET, VOLE, MEERKAT = ("Phocoena_phocoena", "Heterocephalus_glaber", "Mustela_putorius",
                                    "Microtus_agrestis", "Suricata_suricatta")
rd = lambda f: pd.read_csv(RES / f, sep="\t")

# ================================================================ Figure 1
fig = new_figure(height_mm=112)
TOP, BOT, H = 64, 10, 40

# (A) studentized residuals of the covariate-only model
sr = rd("species_residuals.tsv")
ax = mm_axes(fig, 13, TOP, 44, H)
style_axes(ax)
x = np.arange(1, len(sr) + 1)
col = [MAG if s == PORP else (BLUE if s == VOLE else GREY) for s in sr.sp]
ax.scatter(x, sr.stud_resid, s=[14 if s in (PORP, VOLE) else 6 for s in sr.sp], c=col, lw=0, zorder=3)
ax.axhline(0, color=LIGHT, lw=0.5, zorder=0)
ax.axhline(-3, color=DARK, lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.text(4, sr.stud_resid.iloc[0], "Harbor porpoise\n0 of 76, one source", ha="left", va="center", fontsize=5.5,
        linespacing=1.0)
ax.text(4, sr.stud_resid.iloc[1] + 0.15, "Field vole, 0 of 62, one source", ha="left", va="center", fontsize=5.5)
ax.set_xlim(-1, len(sr) + 2)
ax.set_ylim(-5.2, 3.2)
ax.set_xticks([1, 20, 40, 65])
ax.set_xlabel("Species ranked by residual")
ax.set_ylabel("Studentized residual,\nneoplasia prevalence", linespacing=1.0)
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) leave each species out
lo = rd("loso_pgls.tsv").sort_values("loss_frac_p05", ascending=False).reset_index(drop=True)
ax = mm_axes(fig, 71, TOP, 44, H)
style_axes(ax)
x = np.arange(1, len(lo) + 1)
col = [MAG if s == PORP else (VIO if s == NMR else GREY) for s in lo.dropped]
ax.scatter(x, 100 * lo.loss_frac_p05, s=[14 if s in (PORP, NMR) else 6 for s in lo.dropped], c=col, lw=0, zorder=3)
ax.axhline(N["full_loss_frac_p05_pct"], color=DARK, lw=0.5, ls=(0, (2, 2)))
ax.axhline(5, color=LIGHT, lw=0.6)
ax.text(len(lo), N["full_loss_frac_p05_pct"] + 0.35, "All 65 species", ha="right", va="bottom", fontsize=5.5)
ax.text(1, 5.3, "Expected by chance", ha="left", va="bottom", fontsize=5.5)
r = lo[lo.dropped == PORP].index[0] + 1
ax.text(r - 2, 100 * lo.loss_frac_p05.iloc[r - 1], "Porpoise left out", ha="right", va="center", fontsize=5.5)
rn = lo[lo.dropped == NMR].index[0] + 1
ax.annotate("Naked mole-rat\nleft out", (rn, 100 * lo.loss_frac_p05.iloc[rn - 1]), xytext=(rn - 22, 8.2),
            fontsize=5.5, ha="left", va="center", linespacing=1.0,
            arrowprops=dict(arrowstyle="-", color=DARK, lw=0.4, shrinkA=0, shrinkB=2))
ax.set_xlim(-1, len(lo) + 2)
ax.set_ylim(4, 15)
ax.set_xticks([1, 20, 40, 65])
ax.set_xlabel("Species left out, ranked")
ax.set_ylabel("Loss tests with P < 0.05 (%)")
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) Brownian-motion null traits
nf = np.loadtxt(RES / "null_frac_p05_full.txt") * 100
ax = mm_axes(fig, 129, TOP, 40, H)
style_axes(ax)
bins = np.arange(0, 17.5, 0.5)
ax.hist(nf, bins=bins, color=GREY, lw=0)
ax.axvline(N["full_loss_frac_p05_pct"], color=MAG, lw=0.9)
ax.axvline(N["no_porpoise_loss_frac_p05_pct"], color=BLUE, lw=0.9)
yt = ax.get_ylim()[1]
ax.text(N["full_loss_frac_p05_pct"] + 0.4, yt * 0.92, "All 65", ha="left", va="top", fontsize=5.5)
ax.text(N["no_porpoise_loss_frac_p05_pct"] + 0.4, yt * 0.97, "Without\nporpoise", ha="left", va="top", fontsize=5.5,
        linespacing=1.0)
ax.set_xlim(0, 17.5)
ax.set_xlabel("Loss tests with P < 0.05 (%)")
ax.set_ylabel("Null traits")
panel_letter(fig, ax, "C", dx_mm=-10)

# (D) porpoise in the minor class, by P value
lt = rd("loss_tests_full_vs_noporpoise.tsv").dropna(subset=["p_full"])
cuts = [("All", 1.01), ("< 0.05", 0.05), ("< 0.01", 0.01), ("< 0.001", 0.001)]
vals = [100 * lt.porp_minor[lt.p_full < c].mean() for _, c in cuts]
ax = mm_axes(fig, 13, BOT, 38, H)
style_axes(ax)
ax.bar(range(4), vals, color=[GREY, MAG, MAG, MAG], width=0.65, lw=0)
for i, v in enumerate(vals):
    ax.text(i, v + 2, f"{v:.0f}", ha="center", va="bottom", fontsize=5.5)
ax.set_xticks(range(4))
ax.set_xticklabels([c for c, _ in cuts])
ax.set_ylim(0, 105)
ax.set_xlabel("Loss tests, P value")
ax.set_ylabel("Porpoise in minority class (%)")
panel_letter(fig, ax, "D", dx_mm=-10)

# (E) the q < 0.1 hits, with and without the porpoise
h = rd("q10_hits_full.tsv")
h["order"] = h.feature.map({"loss": 0, "cn": 1})
h = h.sort_values(["order", "p"]).reset_index(drop=True)
ax = mm_axes(fig, 76, BOT, 40, H)
style_axes(ax)
y = np.arange(len(h))[::-1]
for yi, (_, r) in zip(y, h.iterrows()):
    a = -np.log10(r.p)
    if np.isnan(r.p_noporp):
        ax.plot([0.15, a], [yi, yi], color=LIGHT, lw=0.8, zorder=1)
        ax.scatter([0.15], [yi], s=12, facecolor="white", edgecolor=BLUE, lw=0.6, zorder=3)
    else:
        b = -np.log10(r.p_noporp)
        ax.plot([b, a], [yi, yi], color=LIGHT, lw=0.8, zorder=1)
        ax.scatter([b], [yi], s=12, color=BLUE, lw=0, zorder=3)
    ax.scatter([a], [yi], s=12, color=MAG, lw=0, zorder=3)
ax.set_yticks(y)
ax.set_yticklabels([gene(s) + (" (loss)" if f == "loss" else " (copies)") for s, f in zip(h.symbol, h.feature)],
                   fontsize=5.5)
ax.set_xlim(0, 8.5)
ax.set_ylim(-0.7, len(h) - 0.3)
ax.set_xlabel(r"$-$log$_{10}$ P")
ax.scatter([], [], s=12, color=MAG, lw=0, label="All 65")
ax.scatter([], [], s=12, color=BLUE, lw=0, label="Without porpoise")
ax.scatter([], [], s=12, facecolor="white", edgecolor=BLUE, lw=0.6, label="Not testable")
ax.legend(loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, ax, "E", dx_mm=-21)

# (F) lineage of the genes behind the signal
dg = rd("driver_genes_lineage.tsv")
ax = mm_axes(fig, 129, BOT, 40, H)
style_axes(ax)
ax.hist(100 * dg.fracL_other_cetaceans.dropna(), bins=np.arange(0, 102.5, 5), color=MAG, lw=0)
ax.axvline(N["lineage_driver_median_fracL_pct"], color=DARK, lw=0.6, ls=(0, (2, 2)))
ax.set_xlim(0, 102)
ax.set_xlabel(f"Other cetacean assemblies\ncalling the gene lost (%)", linespacing=1.0)
ax.set_ylabel("Genes")
panel_letter(fig, ax, "F", dx_mm=-10)

audit_text(fig)
save(fig, str(FIG / "fig1"))

# ================================================================ Figure 2
fig = new_figure(height_mm=56)
B2, H2 = 12, 38

# (A) weighting and porpoise assembly
ax = mm_axes(fig, 12, B2, 34, H2)
style_axes(ax)
labels = [r"$\sqrt{n}$", "n", "None"]
for i, wn in enumerate(("sqrt_n", "n", "none")):
    a, b = N[f"w_{wn}_full_frac_p05_pct"], N[f"w_{wn}_no_porpoise_frac_p05_pct"]
    ax.plot([i, i], [b, a], color=LIGHT, lw=1.0, zorder=1)
    ax.scatter([i], [a], s=14, color=MAG, lw=0, zorder=3)
    ax.scatter([i], [b], s=14, color=BLUE, lw=0, zorder=3)
for j, asm in enumerate(("HLphoPho3", "HLphoPho1", "HLphoPho2")):
    ax.scatter([3.6 + 0.6 * j], [N[f"asm_{asm}_loss_frac_p05_pct"]], s=14, color=MAG, lw=0, zorder=3,
               marker="o" if j == 0 else "D")
ax.axhline(5, color=LIGHT, lw=0.6)
ax.set_xticks([0, 1, 2, 4.2])
ax.set_xticklabels(labels + ["Porpoise\nassembly"], linespacing=1.0)
ax.set_xlim(-0.5, 5.3)
ax.set_ylim(0, 16)
ax.text(1, -0.12, "Weights", ha="center", va="top", fontsize=7, transform=ax.get_xaxis_transform())
ax.scatter([], [], s=14, color=MAG, lw=0, label="All 65")
ax.scatter([], [], s=14, color=BLUE, lw=0, label="Without porpoise")
ax.legend(loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.0)
ax.set_ylabel("Loss tests with P < 0.05 (%)")
panel_letter(fig, ax, "A", dx_mm=-10)

# (B) count model, leave each species out
g = rd("glm_loso.tsv")
g1 = g[~g.dropped.isin(["none", "domestic_forms", "domestic_forms_and_porpoise"])]
g1 = g1.sort_values("glm_frac_p05", ascending=False).reset_index(drop=True)
ax = mm_axes(fig, 60, B2, 40, H2)
style_axes(ax)
x = np.arange(1, len(g1) + 1)
col = [MAG if s == PORP else (VIO if s == FERRET else GREY) for s in g1.dropped]
ax.scatter(x, 100 * g1.glm_frac_p05, s=[14 if s in (PORP, FERRET) else 6 for s in g1.dropped], c=col, lw=0, zorder=3)
ax.axhline(N["glm_full_frac_p05_pct"], color=DARK, lw=0.5, ls=(0, (2, 2)))
ax.axhline(5, color=LIGHT, lw=0.6)
rf = g1[g1.dropped == FERRET].index[0] + 1
ax.text(rf - 2, 100 * g1.glm_frac_p05.iloc[rf - 1], "Ferret left out", ha="right", va="center", fontsize=5.5)
rp = g1[g1.dropped == PORP].index[0] + 1
ax.annotate("Porpoise left out", (rp, 100 * g1.glm_frac_p05.iloc[rp - 1]), xytext=(52, 15.0), fontsize=5.5,
            ha="right", va="center", arrowprops=dict(arrowstyle="-", color=DARK, lw=0.4, shrinkA=0, shrinkB=2))
ax.set_xlim(-1, len(g1) + 2)
ax.set_ylim(0, 25)
ax.set_xticks([1, 20, 40, 65])
ax.set_xlabel("Species left out, ranked")
ax.set_ylabel("Count model: P < 0.05 (%)")
panel_letter(fig, ax, "B", dx_mm=-10)

# (C) genes with and without the porpoise in the minor class
ax = mm_axes(fig, 113, B2, 22, H2)
style_axes(ax)
for i, lab in enumerate(("porp_minor", "porp_major")):
    a, b = N[f"decomp_{lab}_frac_p05_full_pct"], N[f"decomp_{lab}_frac_p05_noporp_pct"]
    ax.bar([i - 0.18], [a], width=0.34, color=MAG, lw=0)
    ax.bar([i + 0.18], [b], width=0.34, color=BLUE, lw=0)
ax.axhline(5, color=DARK, lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([0, 1])
ax.set_xticklabels(["Minority", "Majority"])
ax.set_xlabel("Porpoise's class")
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 25)
ax.set_ylabel("Loss tests with P < 0.05 (%)")
panel_letter(fig, ax, "C", dx_mm=-10)

# (D) exploratory: prevalence in single-source and multi-source species
mm = rd("single_source_mammals.tsv")
bb = rd("single_source_birds.tsv")
ax = mm_axes(fig, 145, B2, 25, H2)
style_axes(ax)
rng = np.random.default_rng(3)  # jitter only
for i, (dd, lab) in enumerate(((mm, "Mammals"), (bb, "Birds"))):
    for j, s in enumerate((0, 1)):
        v = 100 * (dd.k / dd.n)[dd.src1 == s]
        xx = i * 2.4 + j + rng.uniform(-0.22, 0.22, len(v))
        ax.scatter(xx, v, s=4 if s == 0 else 9, color=GREY if s == 0 else MAG, lw=0, zorder=3, alpha=0.9)
        ax.plot([i * 2.4 + j - 0.3, i * 2.4 + j + 0.3], [np.median(v)] * 2, color=DARK, lw=0.8, zorder=4)
ax.set_xticks([0, 1, 2.4, 3.4])
ax.set_xticklabels(["Many", "One", "Many", "One"])
ax.text(0.5, -0.13, "Mammals", ha="center", va="top", fontsize=6, transform=ax.get_xaxis_transform())
ax.text(2.9, -0.13, "Birds", ha="center", va="top", fontsize=6, transform=ax.get_xaxis_transform())
ax.set_xlim(-0.6, 4.0)
ax.set_ylim(0, 65)
ax.set_ylabel("Neoplasia prevalence (%)")
panel_letter(fig, ax, "D", dx_mm=-10)

audit_text(fig)
save(fig, str(FIG / "fig2"))

SITE.mkdir(parents=True, exist_ok=True)
for f in ("fig1.png", "fig2.png"):
    shutil.copyfile(FIG / f, SITE / f)
print("figures written")
