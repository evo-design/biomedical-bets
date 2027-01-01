"""Figure 1: complement factor D in human and mouse granulocytes and monocytes. Reads results/ and numbers.json only."""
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
P = pd.read_csv(RES / "protein_long.tsv", sep="\t")
HD = pd.read_csv(RES / "hpa_donor_cfd.tsv", sep="\t")
HUM, MOU, REF = PAL["blue"], PAL["magenta"], PAL["ink2"]

fig = new_figure(height_mm=100)

# ---------------- A: Haemopedia, matched cell types ----------------
ax = mm_axes(fig, 30, 60, 42, 32)
style_axes(ax)
ORDER = ["Neut", "Eo", "Mono", "NK", "CD4T", "CD8T"]
labels = {"Neut": "Neutrophil", "Eo": "Eosinophil", "Mono": "Monocyte", "NK": "NK cell", "CD4T": "CD4 T cell",
          "CD8T": "CD8 T cell"}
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
ax.set_xlabel(f"{gene('CFD')} percentile rank")
ax.tick_params(axis="y", length=0)
ax.scatter([], [], s=14, color=HUM, lw=0, label="Human")
ax.scatter([], [], s=14, color=MOU, lw=0, label="Mouse")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, handletextpad=0.1, columnspacing=0.8, borderaxespad=0.1)
panel_letter(fig, ax, "A", dx_mm=-27)

# ---------------- B: HPA per-donor CFD ----------------
ax = mm_axes(fig, 92, 60, 74, 32)
style_axes(ax)
CTS = [("neutrophil", "Neutrophil"), ("eosinophil", "Eosinophil"), ("basophil", "Basophil"),
       ("classical monocyte", "Classical\nmonocyte"), ("NK-cell", "NK cell"), ("naive CD4 T-cell", "Naive\nCD4 T cell")]
rng = np.random.default_rng(1)
for i, (ct, lab) in enumerate(CTS):
    v = HD[HD["Immune cell"] == ct].nTPM.values
    x = i + rng.uniform(-0.12, 0.12, len(v))
    col = HUM if i < 4 else REF
    ax.scatter(x, np.maximum(v, 0.05), s=9, color=col, lw=0, zorder=3, alpha=0.9)
    ax.plot([i - 0.25, i + 0.25], [v.mean()] * 2, color=PAL["ink"], lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.05, 5000)
ax.set_xticks(range(len(CTS)))
ax.set_xticklabels([lab for _, lab in CTS])
ax.set_xlim(-0.5, len(CTS) - 0.5)
ax.set_ylabel(f"{gene('CFD')} nTPM per donor")
ax.tick_params(axis="x", length=0)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------- C: CFD rank across datasets, by cell class and species ----------------
ax = mm_axes(fig, 14, 10, 80, 36)
style_axes(ax)
CLASSES = [("neutrophil", "Neutrophils"), ("eosinophil", "Eosinophils"), ("basophil", "Basophils"),
           ("monocyte", "Monocytes")]
for i, (cls, lab) in enumerate(CLASSES):
    for sp, dx, col in (("human", -0.17, HUM), ("mouse", 0.17, MOU)):
        vals = [e["rank"] for ds, cts in N[sp].items() if isinstance(cts, dict)
                for ct, e in cts.items() if isinstance(e, dict) and e.get("class") == cls]
        x = i + dx + np.linspace(-0.07, 0.07, len(vals)) if len(vals) > 1 else [i + dx]
        ax.scatter(x, vals, s=11, color=col, lw=0, zorder=3, alpha=0.9)
# mouse populations where Cfd is expressed (detectability controls)
CX = [len(CLASSES) + 0.2, len(CLASSES) + 1.4]
ctl = [(N["mouse_controls"]["immgen_adipose_macrophage"]["rank"], "Adipose\nmacrophages"),
       (N["mouse_controls"]["gnf_white_adipose"]["rank"], "White\nadipose")]
for xi, (v, lab) in zip(CX, ctl):
    ax.scatter([xi], [v], s=13, facecolor="white", edgecolor=MOU, lw=0.7, zorder=3)
ax.axvline(len(CLASSES) - 0.5, color=PAL["light"], lw=0.6)
ax.axhline(0.5, color=PAL["light"], lw=0.6, zorder=0)
ax.set_xticks(list(range(len(CLASSES))) + CX)
ax.set_xticklabels([lab for _, lab in CLASSES] + [lab for _, lab in ctl])
ax.set_xlim(-0.5, len(CLASSES) + 2.0)
ax.set_ylim(0, 1.03)
ax.set_ylabel(f"{gene('CFD')} / {gene('Cfd')} percentile rank")
ax.tick_params(axis="x", length=0)
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D: protein ----------------
ax = mm_axes(fig, 128, 10, 30, 38)
style_axes(ax)
rk = P[(P.dataset == "Rieckmann 2017 proteome") & (P.gene == "CFD") & (P.celltype != "Library_single.shot")]
so = P[(P.dataset == "Sollberger 2024 neutrophil proteome") & (P.gene == "CFD")]
ROWS = [(9, "Rieckmann", "Neutrophil", "Neutrophils", HUM), (8, "Rieckmann", "Eosinophil", "Eosinophils", HUM),
        (7, "Rieckmann", "Basophil", "Basophils", HUM), (6, "Rieckmann", "MO.classical", "Classical monocytes", HUM),
        (5, "Rieckmann", "NK.dim", "CD56dim NK cells", HUM),
        (2, "Sollberger", ("human", "blood neutrophils"), "Human neutrophils", HUM),
        (1, "Sollberger", ("mouse", "blood neutrophils"), "Mouse blood neutrophils", MOU),
        (0, "Sollberger", ("mouse", "bone marrow neutrophils"), "Mouse marrow neutrophils", MOU),
        (-1, "Sollberger", ("mouse", "peritoneal neutrophils"), "Mouse peritoneal neutrophils", MOU)]
others = rk[~rk.celltype.isin(["Neutrophil", "Eosinophil", "Basophil", "MO.classical", "NK.dim"])].pct_rank.dropna()
for y, src, key, lab, col in ROWS:
    row = rk[rk.celltype == key].iloc[0] if src == "Rieckmann" else so[(so.species == key[0]) & (so.celltype == key[1])].iloc[0]
    if pd.notna(row.pct_rank):
        ax.scatter([row.pct_rank], [y], s=13, color=col, lw=0, zorder=3)
    else:
        ax.text(0.02, y, "not detected", ha="left", va="center", fontsize=5.5)
    ax.text(1.04, y, f"{int(row.n_quantified)}/{int(row.n_rep)}", ha="left", va="center", fontsize=5.5,
            transform=ax.get_yaxis_transform())
    ax.text(-0.03, y, lab, ha="right", va="center", fontsize=6, transform=ax.get_yaxis_transform())
ax.scatter(others.values, [4] * len(others), s=7, facecolor="white", edgecolor=REF, lw=0.5, zorder=2)
ax.text(-0.03, 4, "Other human cell types", ha="right", va="center", fontsize=6, transform=ax.get_yaxis_transform())
ax.axhline(3.5, color=PAL["mid"], lw=0.4, ls=(0, (2, 2)))
ax.text(0.5, 10, "Rieckmann et al. (human)", ha="center", va="center", fontsize=6)
ax.text(0.5, 3, "Sollberger et al.", ha="center", va="center", fontsize=6)
ax.set_xlim(0, 1.02)
ax.set_ylim(-1.6, 10.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0, 0.5, 1])
ax.set_xlabel("Factor D protein percentile rank")
panel_letter(fig, ax, "D", dx_mm=-30)

audit_text(fig)
out = FIG / "fig1"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig1.png")
print("wrote", out)
