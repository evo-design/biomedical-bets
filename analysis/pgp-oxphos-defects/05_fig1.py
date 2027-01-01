"""Figure 1: PGP knockout and genetic OXPHOS defects in the HAP1 genetic interaction map. Reads results/ only."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse, FancyBboxPatch, Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

sys.path.insert(0, str(HERE))
from common import GENES, OXQ, RES, load  # noqa: E402

h = load("hap1.json")
q = pd.read_csv(RES / "hap1_queries.tsv", sep="\t")
G = pd.read_csv(RES / "hap1_gene_stats.tsv", sep="\t", index_col=0)
LABEL = {"ATP5J": "ATP5PF", "ATP5L": "ATP5MG"}   # current HGNC symbols for the two ATP synthase queries
OX_C, CAL_C, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]
rng = np.random.default_rng(0)

fig = new_figure(height_mm=118)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 4, 66, 50, 46)
ax.set_xlim(0, 50)
ax.set_ylim(0, 46)
ax.axis("off")
# cytosol: glycolysis with PGP clearing side products
ax.text(6, 43, "Glucose", ha="center", va="center")
ax.annotate("", xy=(6, 26), xytext=(6, 41), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=PAL["ink2"]))
ax.text(6, 24, "Pyruvate", ha="center", va="center")
ax.annotate("", xy=(14, 33), xytext=(7, 34), arrowprops=dict(arrowstyle="-|>", lw=0.5, color=PAL["ink2"], ls=(0, (2, 1.5))))
ax.text(15, 33, "Side\nproducts", ha="left", va="center", fontsize=6)
ax.add_patch(FancyBboxPatch((15, 21.5), 9, 5, boxstyle="round,pad=0.4", fc=PAL["magenta_light"], ec=OX_C, lw=0.6))
ax.text(19.5, 24, "PGP", ha="center", va="center")
ax.annotate("", xy=(19.5, 27.3), xytext=(18, 30.3), arrowprops=dict(arrowstyle="-|>", lw=0.5, color=PAL["ink2"]))
# mitochondrion with the lesion classes hit by the query knockouts
ax.add_patch(Ellipse((25, 10.5), 49, 20, fc=PAL["faint"], ec=PAL["ink2"], lw=0.6))
boxes = [(5, "I"), (12.5, "Q"), (20, "III"), (27.5, "IV"), (35, "V")]
hit = {"I", "Q", "V"}
for x, t in boxes:
    ax.add_patch(FancyBboxPatch((x, 11), 5, 5, boxstyle="round,pad=0.25", lw=0.6,
                                fc=PAL["magenta_light"] if t in hit else "white",
                                ec=OX_C if t in hit else PAL["ink2"], ls="-" if t not in hit else (0, (2, 1))))
    ax.text(x + 2.5, 13.5, t, ha="center", va="center", fontsize=6)
ax.add_patch(FancyBboxPatch((41.5, 11), 3.2, 5, boxstyle="round,pad=0.25", lw=0.6, fc=PAL["magenta_light"], ec=OX_C,
                            ls=(0, (2, 1))))
ax.text(43.1, 13.5, "R", ha="center", va="center", fontsize=6)
ax.text(25, 6.2, "Query knockouts: complex I, CoQ (Q),\nATP synthase (V), mitochondrial RNA (R)",
        ha="center", va="center", fontsize=5.5)

# ------------------------------------------------------------------ B: PGP qGI by query class
ax = mm_axes(fig, 68, 70, 50, 42)
style_axes(ax)
p = q[q.gene == "PGP"].copy()
xs = {"nonmito": 0, "other_mito": 1, "oxphos": 2}
for cls, x0 in xs.items():
    d = p[p["class"] == cls]
    if cls == "oxphos":
        continue
    jit = rng.uniform(-0.28, 0.28, len(d))
    ax.scatter(x0 + jit, d.qGI, s=4, c=GREY, lw=0, zorder=2)
    called = d[d.neg_call]
    ax.scatter(x0 + jit[d.neg_call.values], called.qGI, s=4, facecolor="none", edgecolor=PAL["ink2"], lw=0.4, zorder=3)
d = p[p["class"] == "oxphos"].sort_values("qGI")
ys = d.qGI.values
for i, (qq, y, c) in enumerate(zip(d["query"], d.qGI, d.neg_call)):
    ax.scatter(2 - 0.12, y, s=10, facecolor=OX_C if c else "white", edgecolor=OX_C, lw=0.6, zorder=4)
# labels spread vertically to avoid overlap
lab_y = np.array(ys, dtype=float)
for i in range(1, len(lab_y)):
    lab_y[i] = max(lab_y[i], lab_y[i - 1] + 0.155)
for qq, y, ly in zip(d["query"], ys, lab_y):
    ax.plot([2 - 0.06, 2.12], [y, ly], lw=0.3, color=PAL["ink2"])
    ax.text(2.15, ly, gene(LABEL.get(qq, qq)), ha="left", va="center", fontsize=5.5)
ax.axhline(-0.3, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels([f"Non-\nmitochondrial\n({h['n_nonmito_queries']})", f"Other\nmitochondrial\n({h['n_other_mito_queries']})",
                    f"OXPHOS-\nrelated\n({h['n_oxphos_queries']})"])
ax.set_xlim(-0.5, 2.85)
ax.set_ylabel(f"{gene('PGP')} interaction score (qGI)")
ax.set_ylim(-1.55, 1.25)

# ------------------------------------------------------------------ C: share of queries called, three genes
ax = mm_axes(fig, 136, 70, 33, 42)
style_axes(ax)
gs = ["PGP", "GOT1", "PFKP"]
w = 0.36
for i, g in enumerate(gs):
    r = h[g]
    ax.bar(i - w / 2, 100 * r["k_test"] / r["n_test"], w, color=OX_C if g == "PGP" else CAL_C, lw=0)
    ax.bar(i + w / 2, 100 * r["k_ref"] / r["n_ref"], w, color=GREY, lw=0)
ax.set_xticks(range(3))
ax.set_xticklabels([gene(g) for g in gs])
ax.set_ylabel("Query knockouts with a\nnegative interaction (%)")
ax.set_ylim(0, 112)
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.legend(handles=[Patch(color=OX_C, label=f"OXPHOS-related ({h['n_oxphos_queries']})"),
                   Patch(color=CAL_C, label="Calibrator, OXPHOS-related"),
                   Patch(color=GREY, label=f"Non-mitochondrial ({h['n_nonmito_queries']})")],
          loc="upper right", bbox_to_anchor=(1.08, 1.08), fontsize=5.5)

# ------------------------------------------------------------------ D: genome-wide, frequency vs OXPHOS calls
ax = mm_axes(fig, 14, 11, 72, 42)
style_axes(ax)
x = 100 * G.neg_rate_nonmito
y = G.k_ox + rng.uniform(-0.25, 0.25, len(G))
ax.scatter(x, y, s=1.2, c=GREY, lw=0, rasterized=True, zorder=2)
fm = h["genome_wide"]["freq_matched"]
ax.axvspan(100 * fm["lo"], 100 * fm["hi"], color=PAL["faint"], zorder=0, lw=0)
for g, c in (("PGP", OX_C), ("GOT1", CAL_C), ("PFKP", CAL_C)):
    e = GENES[g]
    ax.scatter(100 * G.at[e, "neg_rate_nonmito"], G.at[e, "k_ox"], s=14, c=c, lw=0, zorder=4)
    ax.text(100 * G.at[e, "neg_rate_nonmito"] + 0.5, G.at[e, "k_ox"] + 0.35, gene(g), fontsize=6, ha="left", va="bottom")
ax.set_xlabel("Negative interactions in non-mitochondrial query knockouts (%)")
ax.set_ylabel("OXPHOS-related query knockouts\nwith a negative interaction")
ax.set_ylim(-0.6, 10)
ax.set_yticks([0, 2, 4, 6, 8, 10])
ax.set_xlim(-0.5, float(np.ceil(x.max())) + 1)
ax.set_xticks(np.arange(0, x.max() + 1, 5))

# ------------------------------------------------------------------ E: matched genes, distribution of OXPHOS calls
ax = mm_axes(fig, 104, 11, 64, 42)
style_axes(ax)
fcounts = {int(k): v for k, v in fm["k_ox_counts"].items()}
freq_g = G[(G.neg_rate_nonmito >= fm["lo"]) & (G.neg_rate_nonmito <= fm["hi"])]
dmt = h["genome_wide"]["d_matched"]
fit_g = G[(G.d_baseline >= dmt["lo"]) & (G.d_baseline <= dmt["hi"])]
ks = np.arange(0, 11)
cf = np.array([(freq_g.k_ox == k).sum() for k in ks])
cd = np.array([(fit_g.k_ox == k).sum() for k in ks])
ax.bar(ks - 0.2, 100 * cf / cf.sum(), 0.4, color=PAL["violet_mid"], lw=0, label=f"Similar interaction rate ({len(freq_g)})")
ax.bar(ks + 0.2, 100 * cd / cd.sum(), 0.4, color=PAL["sage"], lw=0, label=f"Similar knockout cost ({len(fit_g)})")
kp = int(G.at[GENES["PGP"], "k_ox"])
ax.annotate(gene("PGP"), xy=(kp, 3), xytext=(kp, 16), ha="center", fontsize=6,
            arrowprops=dict(arrowstyle="-|>", lw=0.5, color=PAL["ink2"]))
ax.set_xticks(ks)
ax.set_xlabel("OXPHOS-related query knockouts with a negative interaction")
ax.set_ylabel("Genes (%)")
ax.set_ylim(0, 10 * np.ceil(max(100 * cf.max() / cf.sum(), 100 * cd.max() / cd.sum()) / 10) + 5)
ax.legend(loc="upper right", fontsize=5.5)

for a, l in zip(fig.axes, "ABCDE"):
    panel_letter(fig, a, l, dx_mm=-12 if l in "BCDE" else -3, dy_mm=0.5)
audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "pgp-oxphos-defects"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", site / "fig1.png")
print("fig1 written")
