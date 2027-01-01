"""Figure 3 (cells: where breast FMO3 RNA sits and how the pre-matrix fibroblast state shifts after menopause; FMO3 in
laser-captured islets, islet stellate cells, and all islet cells against donor age) from results/ and numbers.json."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
F.mkdir(exist_ok=True)
SITE = A.parents[1] / "site" / "assets" / "figures" / "fmo3-age-rise"
N = json.load(open(A / "numbers.json"))

fig = new_figure(112)

# A: share of all breast cells and share of all FMO3 counts, by cell state
ax = mm_axes(fig, 36, 64, 44, 40)
style_axes(ax)
S = pd.read_csv(R / "hbca_states.tsv", sep="\t").set_index("author_cell_type")
show = ["Fibro-prematrix", "Fibro-major", "pericytes", "vsmc", "Fibro-matrix", "basal"]
names = {"Fibro-prematrix": "Pre-matrix fibroblasts", "Fibro-major": "Major fibroblasts", "pericytes": "Pericytes",
         "vsmc": "Vascular smooth muscle", "Fibro-matrix": "Matrix fibroblasts", "basal": "Basal epithelium"}
rest = S.drop(index=show)[["share_cells", "share_FMO3"]].sum()
T = pd.concat([S.loc[show, ["share_cells", "share_FMO3"]], pd.DataFrame([rest], index=["rest"])])
y = np.arange(len(T))[::-1]
h = 0.36
ax.barh(y + h / 2, 100 * T.share_FMO3, height=h, color=PAL["magenta"], lw=0, label=gene("FMO3") + " counts")
ax.barh(y - h / 2, 100 * T.share_cells, height=h, color=PAL["mid"], lw=0, label="Cells")
ax.set_yticks(y)
ax.set_yticklabels([names.get(i, "All other states") for i in T.index], fontsize=5.5)
ax.tick_params(axis="y", length=0, pad=1.5)
ax.set_xlim(0, 52)
ax.set_xlabel("Share of breast total (%)")
ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.5), fontsize=5.5, handlelength=1.0, handletextpad=0.3, borderaxespad=0.2)
panel_letter(fig, ax, "A", dx_mm=-34, dy_mm=2)

D = pd.read_csv(R / "hbca_donors.tsv", sep="\t")
D = D[D.donor_menopausal_status.isin(["premenopausal", "postmenopausal"])]
groups = [("premenopausal", "Before\nmenopause"), ("postmenopausal", "After\nmenopause")]
rng = np.random.default_rng(1)  # fixed horizontal jitter


def strip(ax, col, scale):
    for i, (g, _) in enumerate(groups):
        v = scale * D.loc[D.donor_menopausal_status == g, col].dropna().values
        x = i + rng.uniform(-0.22, 0.22, len(v))
        ax.scatter(x, v, s=5, color=PAL["sage"] if i == 0 else PAL["violet"], lw=0, alpha=0.85, zorder=1)
        ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=INK, lw=1.0, zorder=2)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([lab for _, lab in groups], fontsize=5.5)
    ax.set_xlim(-0.55, 1.55)


# B: pre-matrix share of fibroblasts per donor
ax = mm_axes(fig, 100, 64, 26, 40)
style_axes(ax)
strip(ax, "pm_share", 100)
ax.set_ylim(0, 101)
ax.set_ylabel("Pre-matrix share of\nfibroblasts (%)")
panel_letter(fig, ax, "B", dx_mm=-14, dy_mm=2)

# C: FMO3 counts per million in pre-matrix cells per donor
ax = mm_axes(fig, 145, 64, 26, 40)
style_axes(ax)
strip(ax, "pm_cpm", 1)
ax.set_ylim(0, max(80, float(D.pm_cpm.max()) + 4))
ax.set_ylabel(gene("FMO3") + " in pre-matrix\ncells (counts per million)")
panel_letter(fig, ax, "C", dx_mm=-14, dy_mm=2)

# D: laser-captured islets
ax = mm_axes(fig, 16, 10, 40, 34)
style_axes(ax)
L = pd.read_csv(R / "lcm_islets.tsv", sep="\t")
kid = L.age < 18
ax.scatter(L.age[kid], L.FMO3[kid], s=10, color="white", edgecolor=PAL["magenta"], lw=0.7, label="Under 18")
ax.scatter(L.age[~kid], L.FMO3[~kid], s=10, color=PAL["magenta"], lw=0, label="18 and over")
ax.set_xlim(-2, 85)
ax.set_ylim(-0.2, 4.4)
ax.set_xlabel("Donor age (years)")
ax.set_ylabel(gene("FMO3") + " in laser-captured\nislets (normalized)")
ax.legend(loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-14, dy_mm=2)

I = pd.read_csv(R / "islet48_donors.tsv", sep="\t")
# E: islet stellate cells, per donor
ax = mm_axes(fig, 74, 10, 40, 34)
style_axes(ax)
ax.scatter(I.age, I.stellate_cpm, s=10, color=PAL["sage"], lw=0)
ax.set_xlim(18, 70)
ax.set_ylim(-0.4, 13)
ax.set_xlabel("Donor age (years)")
ax.set_ylabel(gene("FMO3") + " in stellate cells\n(counts per million)")
panel_letter(fig, ax, "E", dx_mm=-14, dy_mm=2)

# F: all islet cells pooled per donor
ax = mm_axes(fig, 130, 10, 40, 34)
style_axes(ax)
ax.scatter(I.age, I.islet_cpm, s=10, color=PAL["ink2"], lw=0)
ax.set_xlim(18, 70)
ax.set_ylim(-0.04, 1.3)
ax.set_xlabel("Donor age (years)")
ax.set_ylabel(gene("FMO3") + " in all islet cells\n(counts per million)")
panel_letter(fig, ax, "F", dx_mm=-14, dy_mm=2)

audit_text(fig)
save(fig, str(F / "fig3"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(F / "fig3.png", SITE / "fig3.png")
print("wrote fig3")
