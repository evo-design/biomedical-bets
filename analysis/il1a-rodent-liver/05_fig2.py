"""Figure 2: which liver cells carry IL1A RNA in mouse, and the matched sinusoidal endothelial cells in human."""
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
sc = n["sc"]
ROD, HUM = PAL["magenta"], PAL["blue"]
s = pd.read_csv(RES / "sc_groups.tsv", sep="\t")

fig = new_figure(height_mm=61)
y0, hgt = 12, 40

# ---------- A: mouse cell source
ax = mm_axes(fig, 13, y0, 44, hgt)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-11)
cells = [("Hepatocytes", "hep"), ("Kupffer\ncells", "kupffer"), ("Sinusoidal\nendothelium", "lsec")]
sets = [("10x, all ages", "mouse_10x_{}", ROD, ROD), ("10x, 3 months or older", "mouse_10x_adult_{}", ROD, "white"),
        ("Smart-seq2, 3 months or older", "mouse_ss2_{}", PAL["ink2"], PAL["ink2"])]
w = 0.26
for j, (lab, key, ec, fc) in enumerate(sets):
    for i, (_, c) in enumerate(cells):
        ax.bar(i + (j - 1) * w, sc[key.format(c)]["il1a_pct"], width=w * 0.9, color=fc, edgecolor=ec, lw=0.6,
               label=lab if i == 0 else None)
ax.set_xticks(range(len(cells)))
ax.set_xticklabels([c[0] for c in cells], linespacing=1.0)
ax.set_ylim(0, 100)
ax.set_ylabel(f"Mouse cells with {gene('Il1a')} reads (%)")
ax.legend(loc="upper left", fontsize=5.5, handlelength=1.0, handletextpad=0.3, borderaxespad=0.1, frameon=False)

# ---------- B: sinusoidal endothelium, mouse against human
rows = [("Mouse, 10x (all ages)", "mouse_10x_lsec", ROD), ("Mouse, Smart-seq2", "mouse_ss2_lsec", ROD),
        ("Human 1, cells", "human_int_cell_lsec", HUM), ("Human 1, nuclei", "human_int_nuc_lsec", HUM),
        ("Human 2, cells", "human_atlas_cell_endo", HUM), ("Human 2, nuclei", "human_atlas_nuc_endo", HUM)]
ax = mm_axes(fig, 84, y0, 30, hgt)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-26)
for i, (lab, key, c) in enumerate(rows):
    v = sc[key]["il1a_pct"]
    ax.barh(i, v, height=0.65, color=c)
    ax.text(max(v, 0) + 2, i, f"{sc[key]['il1a_n_pos']:,} of {sc[key]['n']:,}", ha="left", va="center",
            fontsize=5.5, color=INK)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(len(rows) - 0.4, -0.6)
ax.set_xlim(0, 80)
ax.set_xticks([0, 25, 50])
ax.set_xlabel(f"Cells with {gene('IL1A')} reads (%)")

# ---------- C: same cells, endothelial markers against IL1A
DS = {"mouse_10x_lsec": ("mouse_10x", "cell", "endothelial cell of hepatic sinusoid"),
      "mouse_ss2_lsec": ("mouse_smartseq2", "cell", "endothelial cell of hepatic sinusoid"),
      "human_int_cell_lsec": ("human_integrated", "cell", "endothelial cell of pericentral hepatic sinusoid"),
      "human_int_nuc_lsec": ("human_integrated", "nucleus", "endothelial cell of pericentral hepatic sinusoid"),
      "human_atlas_cell_endo": ("human_atlas", "cell", "endothelial cell"),
      "human_atlas_nuc_endo": ("human_atlas", "nucleus", "endothelial cell")}
genes = ["IL1A", "KDR", "STAB2", "CLEC4G"]
mk = {"IL1A": "o", "KDR": "s", "STAB2": "^", "CLEC4G": "D"}
ax = mm_axes(fig, 138, y0, 32, hgt)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-8)
for i, (lab, key, c) in enumerate(rows):
    ds, su, ct = DS[key]
    q = s[(s.dataset == ds) & (s.suspension == su) & (s.cell_type == ct)].set_index("gene").mean_cp10k
    for g in genes:
        if g not in q.index:
            continue
        filled = g == "IL1A"
        ax.plot(q[g], i, mk[g], ms=2.8, color=c, mfc=c if filled else "white", mew=0.6)
ax.set_xscale("symlog", linthresh=0.01, linscale=0.5)
ax.set_xlim(-0.002, 300)
ax.set_xticks([0, 0.1, 10])
ax.set_xticklabels(["0", "0.1", "10"])
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([])
ax.set_ylim(len(rows) - 0.4, -0.6)
ax.set_xlabel("Mean reads per 10,000")
for g in genes:
    ax.plot([], [], mk[g], ms=2.8, color=PAL["ink2"], mfc=PAL["ink2"] if g == "IL1A" else "white", mew=0.6,
            label=gene(g))
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.16), ncol=4, fontsize=5.5, handletextpad=0.1,
          columnspacing=0.6, borderaxespad=0, frameon=False)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
