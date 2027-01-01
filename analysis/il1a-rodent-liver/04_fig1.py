"""Figure 1: IL1A RNA in healthy adult liver across species (bulk RNA-seq), and what it tracks in mouse liver."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from common import HERE, RES, FIG, SITE  # noqa: E402

n = json.load(open(HERE / "numbers.json"))
ROD, OTH = PAL["magenta"], PAL["blue"]
rng = np.random.default_rng(0)


def symlog_axis(ax):
    ax.set_yscale("symlog", linthresh=0.01, linscale=0.5)
    ax.set_ylim(-0.002, 40)
    ax.set_yticks([0, 0.01, 0.1, 1, 10])
    ax.set_yticklabels(["0", "0.01", "0.1", "1", "10"])


fig = new_figure(height_mm=62)
y0, hgt = 17, 40

# ---------- A: six species, one RNA-seq design (Cardoso-Moreira et al.)
cm = pd.read_csv(RES / "bulk_cm_adult_liver.tsv", sep="\t")
order = ["Human", "Macaque", "Mouse", "Rat", "Rabbit", "Opossum"]
ax = mm_axes(fig, 13, y0, 50, hgt)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-11)
for i, sp in enumerate(order):
    v = cm.loc[cm.species == sp, "rpkm"].values
    c = ROD if sp in ("Mouse", "Rat") else OTH
    ax.plot(i + rng.uniform(-0.18, 0.18, len(v)), v, "o", ms=2.3, color=c, mec="white", mew=0.25)
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=INK, lw=0.8)
symlog_axis(ax)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=90)
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel(f"{gene('IL1A')} in adult liver (RPKM)")

# ---------- B: independent per-sample sets
gt = pd.read_csv(RES / "bulk_gtex_liver_il1a.tsv", sep="\t").tpm.values
tm = pd.read_csv(RES / "bulk_tms_liver_tpm.tsv", sep="\t", index_col=0).Il1a.values
ra = pd.read_csv(RES / "bulk_rat_liver.tsv", sep="\t").ppm.values
sets = [("Human\n(GTEx)", gt, OTH), ("Mouse\n(Tabula\nMuris Senis)", tm, ROD), ("Rat\n(BodyMap)", ra, ROD)]
ax = mm_axes(fig, 77, y0, 36, hgt)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-11)
for i, (lab, v, c) in enumerate(sets):
    ax.plot(i + rng.uniform(-0.25, 0.25, len(v)), v, "o", ms=1.6, color=c, alpha=0.75, mew=0)
    ax.plot([i - 0.34, i + 0.34], [np.median(v)] * 2, color=INK, lw=0.8)
    ax.text(i, 30, f"n = {len(v)}", ha="center", va="center", fontsize=5.5, color=INK)
symlog_axis(ax)
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s[0] for s in sets], linespacing=1.0)
ax.set_xlim(-0.6, len(sets) - 0.4)
ax.set_ylabel(f"{gene('IL1A')} per sample (per million)")

# ---------- C: what Il1a tracks across the 48 mouse livers that pass library QC
rho = pd.read_csv(RES / "bulk_tms_il1a_correlations.tsv", sep="\t", index_col=0).rho_tpm
groups = [("Inflammation", ["Il1b", "Tnf", "Il6", "Cxcl1", "Cxcl2", "Ccl2", "Saa1", "Saa2", "Lcn2", "Orm2"]),
          ("Kupffer cell", ["Clec4f", "Vsig4", "Cd5l", "Adgre1"]),
          ("Other", ["Ptprc", "Alb"])]
col = {"Inflammation": PAL["ink2"], "Kupffer cell": ROD, "Other": OTH}
ax = mm_axes(fig, 133, y0 - 6, 36, hgt + 6)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-20)
ylab, yy, k = [], [], 0
for name, gs in groups:
    for g in gs:
        ax.barh(k, rho[g], height=0.7, color=col[name])
        ylab.append(gene(g))
        yy.append(k)
        k += 1
    k += 0.6
ax.set_yticks(yy)
ax.set_yticklabels(ylab, fontsize=6)
ax.set_ylim(k - 0.4, -0.8)
ax.axvline(0, color=INK, lw=0.5)
ax.set_xlim(-0.2, 0.7)
ax.set_xticks([0, 0.3, 0.6])
ax.set_xticklabels(["0", "0.3", "0.6"])
ax.set_xlabel(f"Spearman correlation with {gene('Il1a')}")
for name, gs in groups:
    ax.plot([], [], "s", ms=3, color=col[name], label=name)
ax.legend(loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1, frameon=False)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
