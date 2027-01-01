"""Figure 1: human and macaque testes carry IL13RA2 RNA that adult mouse and rat testes barely have, across five datasets,
and the gap holds per germ cell."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, REPO, RES, SLUG  # noqa: E402

FLOOR = 0.01
rng = np.random.default_rng(1)
SPC = {"human": PAL["magenta"], "macaque": PAL["violet"], "rhesus": PAL["violet"], "rabbit": PAL["wheat"],
       "cow": PAL["peach"], "opossum": PAL["mid"], "mouse": PAL["blue"], "rat": PAL["sage"]}
LAB = {"human": "Human", "macaque": "Macaque", "rhesus": "Macaque", "rabbit": "Rabbit", "cow": "Cow",
       "opossum": "Opossum", "mouse": "Mouse", "rat": "Rat"}
IL = gene("IL13RA2")


def logy(ax, lo=FLOOR, hi=300):
    ax.set_yscale("log")
    ax.set_ylim(lo * 0.7, hi)
    ax.set_yticks([0.01, 0.1, 1, 10, 100])
    ax.set_yticklabels(["≤0.01", "0.1", "1", "10", "100"])
    ax.minorticks_off()


def strip(ax, x, vals, color, w=0.28, s=6):
    raw = np.asarray(vals, float)
    v = np.maximum(raw, FLOOR)
    ax.scatter(x + rng.uniform(-w / 2, w / 2, len(v)), v, s=s, color=color, edgecolor="none", alpha=0.8, zorder=3)
    ax.plot([x - w * 0.8, x + w * 0.8], [max(np.median(raw), FLOOR)] * 2, color=PAL["ink"], lw=0.9, zorder=4)


def species_axis(ax, order):
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([LAB[s] for s in order], rotation=40, ha="right")
    ax.set_xlim(-0.6, len(order) - 0.4)


fig = new_figure(height_mm=104)

# A. Cardoso-Moreira adult testis, six species
cm = pd.read_csv(RES / "cm_testis_samples.tsv", sep="\t")
cm = cm[(cm.gene == "IL13RA2") & cm.adult]
order = ["human", "macaque", "rabbit", "opossum", "rat", "mouse"]
ax = mm_axes(fig, 12, 58, 40, 40)
style_axes(ax)
for i, sp in enumerate(order):
    strip(ax, i, cm[cm.species == sp].rpkm, SPC[sp])
species_axis(ax, order)
logy(ax)
ax.set_ylabel(f"Adult testis {IL} (RPKM)")
panel_letter(fig, ax, "A", dx_mm=-11)

# B. Developmental trajectories; filled markers are sexually mature stages
st = pd.read_csv(RES / "cm_testis_stages.tsv", sep="\t")
ax = mm_axes(fig, 66, 58, 44, 40)
style_axes(ax)
for sp in ["human", "macaque", "rat", "mouse"]:
    d = st[st.species == sp].sort_values("stage_index")
    pre, post = d[d.prenatal], d[~d.prenatal]
    # x: prenatal stages spread over [0, 1), postnatal over [1, 2]
    x = np.r_[np.linspace(0, 0.92, len(pre)), np.linspace(1, 2, len(post))]
    y = np.maximum(d.IL13RA2_median_rpkm.values, FLOOR)
    ax.plot(x, y, color=SPC[sp], lw=1.0, label=LAB[sp], zorder=2)
    ad = d.adult.values
    ax.scatter(x[~ad], y[~ad], s=5, facecolor="white", edgecolor=SPC[sp], lw=0.6, zorder=3)
    ax.scatter(x[ad], y[ad], s=6, color=SPC[sp], edgecolor="none", zorder=3)
ax.axvline(1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["Earliest\nsample", "Birth", "Adult"])
ax.set_xlim(-0.08, 2.08)
logy(ax)
ax.set_ylabel(f"Testis {IL} (RPKM)")
ax.legend(loc="upper center", ncol=4, fontsize=5.5, columnspacing=0.6, handlelength=0.9, bbox_to_anchor=(0.5, 1.04))
panel_letter(fig, ax, "B", dx_mm=-11)

# C. GTEx testis against rat BodyMap testis by age
g = pd.read_csv(RES / "gtex_testis.tsv", sep="\t")
rb = pd.read_csv(RES / "ratbodymap_testis.tsv", sep="\t")
groups = [("Human\nadult", g.IL13RA2, PAL["magenta"])]
for a in (2, 6, 21, 104):
    groups.append((f"Rat\n{a} wk", rb[rb.age_weeks == a].IL13RA2, PAL["sage"] if a >= 6 else PAL["sage_light"]))
ax = mm_axes(fig, 124, 58, 44, 40)
style_axes(ax)
for i, (lab, v, col) in enumerate(groups):
    strip(ax, i, v, col, w=0.5, s=2.5 if i == 0 else 7)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([x[0] for x in groups])
ax.set_xlim(-0.6, len(groups) - 0.4)
logy(ax, hi=600)
ax.set_ylabel(f"Testis {IL} (TPM)")
panel_letter(fig, ax, "C", dx_mm=-11)

# D. Brawand (Expression Atlas summaries)
b = pd.read_csv(RES / "brawand_testis.tsv", sep="\t")
b = b[b.gene == "IL13RA2"].set_index("species")
ax = mm_axes(fig, 12, 12, 30, 30)
style_axes(ax)
bo = ["human", "macaque", "opossum", "mouse"]
for i, sp in enumerate(bo):
    lo, hi, md = (max(b.at[sp, k], FLOOR) for k in ("fpkm_min", "fpkm_max", "fpkm_median"))
    ax.plot([i, i], [lo, hi], color=SPC[sp], lw=1.2)
    ax.scatter([i], [md], s=14, color=SPC[sp], edgecolor=PAL["ink"], lw=0.4, zorder=3)
species_axis(ax, bo)
logy(ax)
ax.set_ylabel(f"Testis {IL} (FPKM)")
panel_letter(fig, ax, "D", dx_mm=-11)

# E. Merkin (Cufflinks FPKM per animal)
mk = pd.read_csv(RES / "merkin_testis.tsv", sep="\t")
mk = mk[mk.gene == "IL13RA2"]
ax = mm_axes(fig, 56, 12, 30, 30)
style_axes(ax)
mo = ["rhesus", "cow", "rat", "mouse"]
for i, sp in enumerate(mo):
    strip(ax, i, mk[mk.species == sp].fpkm, SPC[sp], w=0.3, s=10)
species_axis(ax, mo)
logy(ax)
ax.set_ylabel(f"Testis {IL} (FPKM)")
panel_letter(fig, ax, "E", dx_mm=-11)

# F. IL13RA2 per germ-cell RNA (DDX4) in each dataset
gr = pd.read_csv(RES / "germ_cell_ratios.tsv", sep="\t")
RFLOOR = 1e-5
ax = mm_axes(fig, 106, 12, 48, 32)
style_axes(ax)
dsets = ["GTEx", "Cardoso-Moreira", "Brawand", "Merkin", "Rat BodyMap"]
for i, ds in enumerate(dsets):
    d = gr[gr.dataset == ds]
    for _, row in d.iterrows():
        v = max(row.IL13RA2_per_DDX4, RFLOOR)
        ax.scatter([i], [v], s=16, color=SPC[row.species], edgecolor=PAL["ink"], lw=0.3, zorder=3)
ax.set_yscale("log")
ax.set_ylim(RFLOOR * 0.6, 2)
ax.set_yticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1])
ax.set_yticklabels(["≤0.00001", "0.0001", "0.001", "0.01", "0.1", "1"])
ax.minorticks_off()
ax.set_xticks(range(len(dsets)))
ax.set_xticklabels(["GTEx", "Cardoso-\nMoreira", "Brawand", "Merkin", "Rat\nBodyMap"])
ax.set_xlim(-0.5, len(dsets) - 0.5)
ax.set_ylabel(f"{IL} / {gene('DDX4')}")
handles = [ax.scatter([], [], s=16, color=SPC[s], edgecolor=PAL["ink"], lw=0.3, label=LAB[s])
           for s in ["human", "macaque", "cow", "rabbit", "opossum", "rat", "mouse"]]
ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=5.5, handletextpad=0.2)
panel_letter(fig, ax, "F", dx_mm=-13)

audit_text(fig)
out = AN / "figures" / "fig1"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig1.png")
print("fig1 written")
