"""Figure 1: cytidine deaminase in human and mouse neutrophils and monocytes. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, FIG, RES, SITE  # noqa: E402

N = json.loads((AN / "numbers.json").read_text())
B = pd.read_csv(RES / "bulk_long.tsv", sep="\t")
HUM, MOU, REF = PAL["blue"], PAL["magenta"], PAL["ink2"]

fig = new_figure(height_mm=98)

# ---------------- A: Haemopedia, matched cell types ----------------
ax = mm_axes(fig, 30, 60, 42, 30)
style_axes(ax)
ORDER = ["Neut", "Mono", "NK", "CD4T", "CD8T"]
labels = {"Neut": "Neutrophil", "Mono": "Monocyte", "NK": "NK cell", "CD4T": "CD4 T cell", "CD8T": "CD8 T cell"}
for i, k in enumerate(ORDER):
    v = N["haemopedia_pairs"][k]
    y = len(ORDER) - 1 - i
    ax.plot([v["human_rank"], v["mouse_rank"]], [y, y], color=PAL["mid"], lw=0.8, zorder=1)
    ax.scatter([v["human_rank"]], [y], s=14, color=HUM, zorder=3, lw=0)
    ax.scatter([v["mouse_rank"]], [y], s=14, color=MOU, zorder=3, lw=0)
ax.set_yticks(range(len(ORDER)))
ax.set_yticklabels([labels[k] for k in ORDER][::-1])
ax.set_xlim(0, 1.02)
ax.set_ylim(-0.6, len(ORDER) - 0.4)
ax.set_xlabel(f"{gene('CDA')} / {gene('Cda')} percentile rank")
ax.tick_params(axis="y", length=0)
ax.scatter([], [], s=14, color=HUM, lw=0, label="Human")
ax.scatter([], [], s=14, color=MOU, lw=0, label="Mouse")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, handletextpad=0.1, columnspacing=0.8, borderaxespad=0.1)
panel_letter(fig, ax, "A", dx_mm=-27)

# ---------------- B: ImmGen microarray signal of the Cda probe ----------------
ax = mm_axes(fig, 102, 60, 64, 30)
style_axes(ax)
arr = B[(B.dataset == "ImmGen microarray") & (B.gene == "Cda")]
groups = [("All\npopulations", arr, PAL["mid"]),
          ("Neutrophils", arr[arr.celltype.str.match(r"^GN\.")], MOU),
          ("Monocytes", arr[arr.celltype.str.match(r"^Mo\.")], MOU),
          ("B and\nT cells", arr[arr.celltype.str.match(r"^(B\.|T\.)")], REF),
          ("Lymphatic\nendothelium", arr[arr.celltype.str.match(r"^LEC\.")], PAL["sage"])]
rng = np.random.default_rng(2)
for i, (lab, d, col) in enumerate(groups):
    x = i + rng.uniform(-0.18, 0.18, len(d))
    ax.scatter(x, d.value, s=5 if i == 0 else 9, color=col, lw=0, zorder=3, alpha=0.8)
ax.axhline(N["mouse_controls"]["immgen_array_median_all"], color=PAL["light"], lw=0.6, zorder=0)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[0] for g in groups])
ax.set_xlim(-0.5, len(groups) - 0.5)
ax.set_ylim(0, 300)
ax.set_ylabel(f"{gene('Cda')} array signal")
ax.tick_params(axis="x", length=0)
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------- C: CDA rank across datasets ----------------
ax = mm_axes(fig, 14, 10, 112, 34)
style_axes(ax)
CLASSES = [("neutrophil", "Neutrophils"), ("monocyte", "Monocytes")]
for i, (cls, lab) in enumerate(CLASSES):
    for key, dx, col, face in (("human", -0.28, HUM, HUM), ("mouse", 0.0, MOU, MOU), ("mouse_array", 0.28, MOU, "white")):
        vals = [e["rank"] for ds, cts in N[key].items() if isinstance(cts, dict)
                for ct, e in cts.items() if isinstance(e, dict) and e.get("class") == cls]
        x = i + dx + np.linspace(-0.08, 0.08, len(vals))
        ax.scatter(x, vals, s=12, facecolor=face, edgecolor=col, lw=0.7, zorder=3)
CTL = [("immgen_lec", "Lymph node\nlymphatic\nendothelium"), ("gnf_kidney", "Kidney"),
       ("gnf_small_intestine", "Small\nintestine"), ("gnf_liver", "Liver")]
CX = [2.3 + 0.62 * j for j in range(len(CTL))]
for xi, (k, lab) in zip(CX, CTL):
    face = MOU if k == "immgen_lec" else "white"
    ax.scatter([xi], [N["mouse_controls"][k]["rank"]], s=12, facecolor=face, edgecolor=MOU, lw=0.7, zorder=3)
ax.axvline(1.75, color=PAL["light"], lw=0.6)
ax.axhline(0.5, color=PAL["light"], lw=0.6, zorder=0)
ax.set_xticks([0, 1] + CX)
ax.set_xticklabels([lab for _, lab in CLASSES] + [lab for _, lab in CTL])
ax.set_xlim(-0.5, CX[-1] + 0.4)
ax.set_ylim(0, 1.03)
ax.set_ylabel(f"{gene('CDA')} / {gene('Cda')} percentile rank")
ax.tick_params(axis="x", length=0)
ax.scatter([], [], s=12, color=HUM, lw=0, label="Human, RNA-seq")
ax.scatter([], [], s=12, color=MOU, lw=0, label="Mouse, RNA-seq and single cell")
ax.scatter([], [], s=12, facecolor="white", edgecolor=MOU, lw=0.7, label="Mouse, microarray")
ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=6, handletextpad=0.2, labelspacing=0.5)
ax.text((CX[0] + CX[-1]) / 2, 0.06, "Mouse cells and tissues that express " + gene("Cda"), ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-10)

audit_text(fig)
out = FIG / "fig1"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig1.png")
print("wrote", out)
