"""Figure 1: the protein is found from lamprey to marsupials and monotremes, but placentals keep only remnants or nothing.

Inputs : results/panel_hits.tsv, results/genomes.tsv, results/hsps.tsv, results/lesions.tsv, numbers.json
Outputs: figures/fig1.{pdf,png}, site/assets/figures/nell3-placental-loss/fig1.png
"""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import FIG, HERE, RES, SITE

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
COMMON = {"Homo_sapiens": "Human", "Mus_musculus": "Mouse", "Oryctolagus_cuniculus": "Rabbit", "Canis_lupus": "Dog",
          "Sus_scrofa": "Pig", "Sorex_araneus": "Shrew", "Manis_javanica": "Pangolin", "Myotis_myotis": "Bat",
          "Loxodonta_africana": "Elephant", "Echinops_telfairi": "Tenrec", "Orycteropus_afer": "Aardvark",
          "Trichechus_manatus": "Manatee", "Chrysochloris_asiatica": "Golden mole", "Choloepus_didactylus": "Sloth",
          "Dasypus_novemcinctus": "Armadillo", "Tamandua_tetradactyla": "Tamandua", "Monodelphis_domestica": "Opossum",
          "Sarcophilus_harrisii": "Tasmanian devil", "Dromiciops_gliroides": "Monito del monte",
          "Phascolarctos_cinereus": "Koala", "Ornithorhynchus_anatinus": "Platypus", "Tachyglossus_aculeatus": "Echidna"}
COL = {"intact": PAL["sage"], "remnant": PAL["red"], "none": PAL["light"]}
L = N["protein_len"]

fig = new_figure(92)

# ---- A: best BLASTP hit per proteome, by clade ----
p = pd.read_csv(RES / "panel_hits.tsv", sep="\t")
order = ["lamprey", "cartilaginous fish", "ray-finned fish", "amphibian", "turtle", "bird", "monotreme", "marsupial", "placental"]
names = {"placental": "Placental mammals", "monotreme": "Monotremes", "marsupial": "Marsupials", "lamprey": "Lamprey",
         "cartilaginous fish": "Cartilaginous fish", "ray-finned fish": "Ray-finned fish", "amphibian": "Amphibians",
         "turtle": "Turtles", "bird": "Birds"}
axA = mm_axes(fig, 26, 12, 27, 72)
style_axes(axA)
axA.spines["left"].set_visible(False)
rng = np.random.default_rng(1)
for i, c in enumerate(order):
    d = p[p["clade"] == c]
    bits = d["bitscore"].fillna(0).to_numpy()
    jit = rng.uniform(-0.28, 0.28, len(d)) if len(d) > 1 else np.zeros(len(d))
    hit = bits > 0
    axA.scatter(bits[hit], i + jit[hit], s=7, color=PAL["blue"], lw=0, zorder=3)
    axA.scatter(bits[~hit], i + jit[~hit], s=7, facecolor="white", edgecolor=PAL["ink2"], lw=0.4, zorder=3)
axA.set_yticks(range(len(order)))
axA.set_yticklabels([f"{names[c]} ({int((p['clade'] == c).sum())})" for c in order], fontsize=6)
axA.tick_params(axis="y", length=0)
axA.set_ylim(len(order) - 0.4, -0.6)
axA.set_xlim(-60, 2100)
axA.set_xticks([0, 1000, 2000])
axA.set_xlabel("Best BLASTP hit (bits)", fontsize=7, labelpad=2)
panel_letter(fig, axA, "A", dx_mm=-25, dy_mm=2)

# ---- B: per genome, query coverage of the tblastn hits in the GAD2-APBB1IP interval ----
g = pd.read_csv(RES / "genomes.tsv", sep="\t")
gorder = ["Monotremata", "Marsupialia", "Euarchontoglires", "Laurasiatheria", "Afrotheria", "Xenarthra"]
g["o"] = g["group"].map({k: i for i, k in enumerate(gorder)})
g = g.sort_values(["o"], kind="stable").reset_index(drop=True)
axB = mm_axes(fig, 72, 12, 22, 72)
style_axes(axB)
axB.spines["left"].set_visible(False)
y, ys, prev = 0.0, [], None
for r in g.itertuples():
    if prev is not None and r.group != prev:
        y += 0.6
    ys.append(y)
    cov = r.tblastn_qcov
    axB.barh(y, cov if cov > 0 else 0.015, color=COL[r.status], height=0.75, lw=0)
    y += 1
    prev = r.group
axB.set_yticks(ys)
axB.set_yticklabels([COMMON[x] for x in g["genome"]], fontsize=6)
axB.tick_params(axis="y", length=0)
axB.set_ylim(y - 0.3, -0.7)
axB.set_xlim(0, 1.02)
axB.set_xticks([0, 0.5, 1])
axB.set_xticklabels(["0", "50", "100"])
axB.set_xlabel("Protein covered (%)", fontsize=7, labelpad=2)
grp_label = {"Monotremata": "Monotremes", "Marsupialia": "Marsupials", "Euarchontoglires": "Euarchontoglires",
             "Laurasiatheria": "Laurasiatheria", "Afrotheria": "Afrotheria", "Xenarthra": "Xenarthra"}
for grp in gorder:
    yy = [ys[i] for i in range(len(g)) if g.loc[i, "group"] == grp]
    axB.plot([1.08, 1.08], [min(yy) - 0.35, max(yy) + 0.35], color=INK, lw=0.5, clip_on=False, transform=axB.get_yaxis_transform())
    axB.text(1.12, (min(yy) + max(yy)) / 2, grp_label[grp], fontsize=5.5, va="center", ha="left", transform=axB.get_yaxis_transform())
hx = [Rectangle((0, 0), 1, 1, fc=COL[k], lw=0) for k in ["intact", "remnant", "none"]]
axB.legend(hx, ["Intact", "Remnant", "Not found"], frameon=False, fontsize=5.5, loc="upper center", ncol=3,
           bbox_to_anchor=(0.6, -0.11), handlelength=0.9, handletextpad=0.3, columnspacing=0.8)
panel_letter(fig, axB, "B", dx_mm=-22, dy_mm=2)

# ---- C: domain map and placental remnants ----
h = pd.read_csv(RES / "hsps.tsv", sep="\t")
les = pd.read_csv(RES / "lesions.tsv", sep="\t")
rem = g[g["status"] == "remnant"]["genome"].tolist()
axC = mm_axes(fig, 127, 12, 42, 72)
style_axes(axC)
axC.spines["left"].set_visible(False)
rows = ["Opossum"] + [COMMON[x] for x in rem]
# domains
axC.plot([1, L], [0, 0], color=PAL["mid"], lw=2.2, solid_capstyle="butt")
for d in N["pfam_domains"]:
    if d["domain"] == "TNFR_c6":   # TNFR cysteine-rich domains above the line, the overlapping EGF_CA below it
        axC.add_patch(Rectangle((d["start"], -0.42), d["end"] - d["start"], 0.38, fc=PAL["blue"], ec="none", zorder=3))
    else:
        axC.add_patch(Rectangle((d["start"], 0.04), d["end"] - d["start"], 0.38, fc=PAL["violet"], ec="none", zorder=3))
for s in N["afrotheria_shared3"]:
    axC.axvspan(s["pos"][0] - 6, s["pos"][-1] + 6, color=PAL["violet_light"], lw=0, zorder=0)
for i, gen in enumerate(rem, start=1):
    for r in h[h["genome"] == gen].itertuples():
        axC.plot([r.qstart, r.qend], [i, i], color=PAL["mid"], lw=2.2, solid_capstyle="butt", zorder=1)
    lf = les[(les["genome"] == gen) & (les["kind"] == "frameshift")]["pos"]
    for x in lf:
        axC.plot([x, x], [i - 0.33, i + 0.33], color=PAL["red"], lw=0.8, zorder=3)
    ls_ = les[(les["genome"] == gen) & (les["kind"] == "stop")]["pos"]
    axC.scatter(ls_, [i] * len(ls_), marker="v", s=7, color=INK, lw=0, zorder=4)
axC.set_yticks(range(len(rows)))
axC.set_yticklabels(rows, fontsize=6)
axC.tick_params(axis="y", length=0)
axC.set_ylim(len(rows) - 0.4, -0.6)
axC.set_xlim(0, L + 1)
axC.set_xticks([1, 300, 600, L])
axC.set_xlabel("Opossum protein residue", fontsize=7, labelpad=2)
panel_letter(fig, axC, "C", dx_mm=-20, dy_mm=2)

audit_text(fig)
out = str(FIG / "fig1")
save(fig, out)
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out + ".png", SITE / "fig1.png")
print("wrote", out + ".png", "and", SITE / "fig1.png")
