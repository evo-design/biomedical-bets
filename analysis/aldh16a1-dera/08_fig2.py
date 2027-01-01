"""Step 8: Figure 2, which way the dependence may run (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

from common import A, FIG, SITE, read_tsv

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((A / "numbers.json").read_text())
fig = new_figure(112)
TOP, BOT, H = 66.0, 10.0, 40.0

# ------------------------------------------------------------------ A: CCLE dosage attenuation, all genes
ax = mm_axes(fig, 13, TOP, 42, H)
style_axes(ax)
at = read_tsv("ccle_attenuation.tsv")
ax.scatter(at.cn_rna, at.cn_prot, s=1.2, lw=0, color=PAL["mid2"], rasterized=True)
ax.plot([-0.2, 1], [-0.2, 1], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
for g, col in [("DERA", PAL["magenta"]), ("ALDH16A1", PAL["violet"])]:
    r = at[at.gene == g].iloc[0]
    ax.scatter(r.cn_rna, r.cn_prot, s=16, color=col, lw=0.4, edgecolor="white", zorder=3)
    ax.text(r.cn_rna + 0.03, r.cn_prot + (-0.07 if g == "DERA" else 0.04), g, fontsize=6, ha="left")
ax.set_xlim(-0.2, 1.0)
ax.set_ylim(-0.2, 1.0)
ax.set_xlabel("Copy number vs RNA (Spearman)")
ax.set_ylabel("Copy number vs protein (Spearman)")
panel_letter(fig, ax, "A", dx_mm=-11)

# ------------------------------------------------------------------ B: CPTAC attenuation per cohort
ax = mm_axes(fig, 72, TOP, 38, H)
style_axes(ax)
ta = read_tsv("tumor_cn_attenuation.tsv")
ta = ta[ta.covariates == "components"].pivot(index="cohort", columns="gene", values="attenuation")
ta = ta.sort_values("DERA")
x = np.arange(len(ta))
ax.axhline(0, color=PAL["mid"], lw=0.5)
for i, (c, r) in enumerate(ta.iterrows()):
    ax.plot([i, i], [r.ALDH16A1, r.DERA], color=PAL["light"], lw=0.8, zorder=1)
ax.scatter(x, ta.DERA, s=12, color=PAL["magenta"], zorder=3, label="DERA")
ax.scatter(x, ta.ALDH16A1, s=12, color=PAL["violet"], zorder=3, label="ALDH16A1")
ax.set_xticks(x)
ax.set_xticklabels(ta.index, rotation=90, fontsize=5.5)
ax.set_ylabel("Attenuation (RNA minus protein)")
ax.legend(loc="upper left", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: HipSci DERA protein by genotype
ax = mm_axes(fig, 126, TOP, 42, H)
style_axes(ax)
hl = read_tsv("hipsci_lines.tsv")
rng = np.random.default_rng(0)
for k in [0, 1, 2]:
    v = hl.loc[hl.L == k, "D_Prot_resid"].values
    ax.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=4, lw=0, color=PAL["blue"], alpha=0.65)
    ax.plot([k - 0.28, k + 0.28], [np.mean(v)] * 2, color=PAL["ink"], lw=1.0)
ax.set_xticks([0, 1, 2])
gr = N["hipsci"]["groups"]
ax.set_xticklabels([f"{k}\n({gr[str(k)]['lines']} lines)" for k in [0, 1, 2]], fontsize=6)
ax.set_xlabel(gene("ALDH16A1") + "-lowering alleles (rs13394)")
ax.set_ylabel("DERA protein, adjusted (log2)")
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: HipSci per-allele effects
ax = mm_axes(fig, 50, BOT, 50, H)
style_axes(ax)
hp = N["hipsci"]
items = [("ALDH16A1 protein", hp["aldh16a1_protein"], PAL["violet"]),
         ("DERA protein", hp["dera_total"], PAL["magenta"]),
         ("DERA protein, given " + gene("DERA") + " RNA", hp["dera_given_rna"], PAL["magenta"]),
         ("DERA protein, given both RNAs", hp["dera_both_rnas"], PAL["mid"]),
         ("HPRT1 protein", hp["hprt1_protein"], PAL["mid"])]
ax.axvline(0, color=PAL["mid"], lw=0.5)
for i, (lab, e, col) in enumerate(items[::-1]):
    ax.plot([e["lo"], e["hi"]], [i, i], color=col, lw=1.0)
    ax.scatter(e["pct"], i, s=14, color=col, zorder=3)
ax.set_yticks(range(len(items)))
ax.set_yticklabels([it[0] for it in items[::-1]], fontsize=6)
ax.set_xlabel("Change per allele (%)")
ax.set_xlim(-22, 12)
panel_letter(fig, ax, "D", dx_mm=-32)

# ------------------------------------------------------------------ E: the DERA-deleted line
ax = mm_axes(fig, 118, BOT, 50, H)
style_axes(ax)
c = read_tsv("ccle_lines_values.tsv")
ax.scatter(c.dera_protein_z, c.aldh16a1_resid_z, s=4, lw=0, color=PAL["mid"], alpha=0.8)
k = c[c.dera_deleted]
ax.scatter(k.dera_protein_z, k.aldh16a1_resid_z, s=18, color=PAL["red"], lw=0.4, edgecolor="white", zorder=3)
for _, r in k.iterrows():
    ax.text(r.dera_protein_z + 0.2, r.aldh16a1_resid_z - 0.15, N["dera_deleted_line"]["cell_line"], fontsize=6,
            va="top")
ax.set_xlabel("DERA protein (z)")
ax.set_ylabel("ALDH16A1 protein given RNA (z)")
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
