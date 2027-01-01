"""Figure 1: nearly all hits of the residue-level longevity scan come from the bowhead-right whale contrast.
Figure 2: bowhead residues at hits and published bowhead-specific residues in raw genomes.
Reads results/ and numbers.json only."""
import json
import shutil

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import BOW, EGL, FIGS, HERE, RES, SITE_FIGS
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

N = json.load(open(HERE / "numbers.json"))
FIGS.mkdir(exist_ok=True)
SITE_FIGS.mkdir(parents=True, exist_ok=True)
NAMES = {"Balaena_mysticetus": "Bowhead whale", "Eubalaena_glacialis": "Right whale", "Homo_sapiens": "Human",
         "Echinops_telfairi": "Tenrec", "Choloepus_didactylus": "Two-toed sloth", "Nannospalax_galili": "Blind mole-rat",
         "Trichechus_manatus": "Manatee", "Heterocephalus_glaber": "Naked mole-rat", "Pan_paniscus": "Bonobo",
         "Gorilla_gorilla": "Gorilla", "Pan_troglodytes": "Chimpanzee", "Myotis_brandtii": "Brandt's bat"}
BOWC, RWC, OTHER = PAL["magenta"], PAL["blue"], PAL["mid"]

# ================= Figure 1
fig = new_figure(height_mm=58)
sc = N["scan"]

# A: carriers of the hits
ax = mm_axes(fig, 21, 27, 30, 18)
style_axes(ax)
bars = [("Long-lived\nhits", sc["LL"], sc["LL_with_bowhead"], BOWC), ("Short-lived\nhits", sc["SL"], sc["SL_with_right_whale"], RWC)]
for i, (lab, tot, k, col) in enumerate(bars):
    ax.barh(i, k / tot, color=col, height=0.62, lw=0)
    ax.barh(i, 1 - k / tot, left=k / tot, color=OTHER, height=0.62, lw=0)
    ax.text(1.03, i, f"{tot:,}", va="center", fontsize=6)
ax.set_yticks([0, 1])
ax.set_yticklabels([b[0] for b in bars])
ax.set_ylim(1.6, -0.6)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50", "100"])
ax.set_xlabel("Hits (%)")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
handles = [mpatches.Patch(color=BOWC, label="Carried by the bowhead"), mpatches.Patch(color=RWC, label="Carried by the right whale"),
           mpatches.Patch(color=OTHER, label="Neither")]
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(5 / 171.9, 4 / 58), fontsize=6, ncol=1)
panel_letter(fig, ax, "A", dx_mm=-19, dy_mm=8)

# B: leave one species out
runs = pd.read_csv(RES / "runs_table.tsv", sep="\t")
tr = pd.read_csv(RES / "scan_traits.tsv", sep="\t").set_index("species")
lo = runs[runs.run.str.startswith("no_") | runs.run.isin(["nobow", "noEgl"])].copy()
lo["species"] = lo.exclude
lo["LR"] = [tr.LR[s] for s in lo.species]
ax = mm_axes(fig, 70, 11, 38, 40)
style_axes(ax)
col = [BOWC if s == BOW else RWC if s == EGL else OTHER for s in lo.species]
ax.axhline(sc["LL"], color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)))
ax.scatter(lo.LR, lo.LL, s=10, c=col, lw=0, zorder=3)
lab = {BOW: (0.02, 250, "left"), EGL: (0.02, 120, "left"), "Homo_sapiens": (-0.02, 0, "right"),
       "Echinops_telfairi": (0.0, -330, "center")}
for s, (dx, dy, ha) in lab.items():
    r = lo[lo.species == s].iloc[0]
    ax.text(r.LR + dx, r.LL + dy, NAMES[s], fontsize=6, ha=ha, va="center")
ax.text(0.83, sc["LL"] + 120, "All species", fontsize=6, ha="right", va="bottom")
ax.set_xlim(-0.1, 0.85)
ax.set_ylim(0, 4700)
ax.set_xlabel("Longevity residual of the species left out")
ax.set_ylabel("Long-lived hits left")
panel_letter(fig, ax, "B", dx_mm=-12, dy_mm=3)

# C: leverage of single species
sg = pd.read_csv(RES / "singletons_leverage.tsv", sep="\t").sort_values("leverage_t", ascending=False).reset_index(drop=True)
ax = mm_axes(fig, 119, 11, 18, 40)
style_axes(ax)
col = [BOWC if s == BOW else RWC if s == EGL else OTHER for s in sg.species]
ax.scatter(np.zeros(len(sg)) + np.random.default_rng(3).uniform(-0.25, 0.25, len(sg)), sg.leverage_t, s=8, c=col, lw=0)
for s, ha, dx in ((BOW, "left", 0.32), ("Homo_sapiens", "left", 0.32), (EGL, "left", 0.32)):
    r = sg[sg.species == s].iloc[0]
    ax.text(dx, r.leverage_t, {BOW: "Bowhead"}.get(s, NAMES[s]), fontsize=6, ha=ha, va="center")
ax.set_xlim(-0.5, 1.9)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylabel("t, longevity residual on one species")
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=3)

# D: permulation null
pc = pd.read_csv(RES / "permulation_counts.tsv", sep="\t")
ax = mm_axes(fig, 144, 11, 14, 40)
style_axes(ax)
bins = np.logspace(0, np.log10(max(pc.LL.max(), sc["LL"]) * 1.2), 16)
ax.hist(np.maximum(pc.LL, 1), bins=bins, orientation="horizontal", color=PAL["violet_mid"], lw=0)
ax.set_yscale("log")
ax.axhline(sc["LL"], color=BOWC, lw=0.8)
ax.axhline(N["leave_out"]["nobow_LL"], color=PAL["ink2"], lw=0.6, ls=(0, (2, 1.5)))
ax.set_ylabel("Long-lived hits")
ax.set_xlabel("Permutations")
ax.set_ylim(1, bins[-1])
ax.text(1.04, sc["LL"], "Observed", transform=ax.get_yaxis_transform(), fontsize=6, va="center", ha="left")
ax.text(1.04, N["leave_out"]["nobow_LL"], "Without the\nbowhead", transform=ax.get_yaxis_transform(), fontsize=6,
        va="center", ha="left")
panel_letter(fig, ax, "D", dx_mm=-11, dy_mm=3)
audit_text(fig)
save(fig, str(FIGS / "fig1"))

# ================= Figure 2
fig = new_figure(height_mm=52)
rc = N["rawcheck"]

# A: random bowhead-carried hits in raw genomes
ax = mm_axes(fig, 11, 7, 7, 40)
style_axes(ax)
# label offset (in hits) moves the label of the thin segment clear of its neighbors, with a leader line
parts = [("Present in the bowhead\ngenome only", rc["n_real"], PAL["sage"], 0),
         ("Bowhead only, one right\nwhale genome uncalled", rc["n_real_one_right_whale"], PAL["sage_light"], -6),
         ("Also in right whale\ngenomes", rc["n_shared"], PAL["blue_light"], 0),
         ("Absent from the\nbowhead scaffolds", rc["n_absent"], BOWC, 0)]
bottom = 0
for lab, k, c, dy in parts:
    ax.bar(0, k, bottom=bottom, color=c, width=0.7, lw=0)
    ax.text(0.55, bottom + k / 2 + dy, f"{lab} ({k})", fontsize=6, va="center", ha="left")
    if dy:
        ax.plot([0.37, 0.53], [bottom + k / 2, bottom + k / 2 + dy], color="0.4", lw=0.5, clip_on=False)
    bottom += k
ax.set_xlim(-0.5, 0.5)
ax.set_ylim(0, rc["n_callable"])
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylabel("Sampled bowhead-carried hits")
panel_letter(fig, ax, "A", dx_mm=-9, dy_mm=1.5)

# B: HDAC2, the published residues and the two kinds of copies (residues 40 to 175 shown)
h = pd.read_csv(RES / "published_hsps.tsv", sep="\t")
h = h[h.gene == "HDAC2"]
X0, X1 = 40, 175
ax = mm_axes(fig, 86, 6, 40, 40)
ax.set_xlim(X0, X1)
ax.set_ylim(-0.7, 5.3)
ax.axis("off")
rows = [("Human protein", None, None),
        ("Bowhead, intronless copy", "bowhead", "scaffold_1728"),
        ("Right whale, intronless copy", "E_glacialis", "NC_083723.1"),
        ("Bowhead, gene exons", "bowhead", "scaffold_1177"),
        ("Right whale, gene exons", "E_glacialis", "NC_083727.1")]
human = {68: "Y", 95: "F", 133: "A"}
for p in human:
    ax.plot([p, p], [-0.35, 4.75], color=PAL["mid"], lw=0.4, ls=(0, (1.5, 1.5)), zorder=0)
    ax.text(p, -0.6, str(p), fontsize=6, ha="center", va="center")
for k, (lab, gen, contig) in enumerate(rows):
    y = 4.5 - k
    ax.text(X0 - 3, y - 0.05, lab, fontsize=6, ha="right", va="center")
    if gen is None:
        spans, res = [(X0, X1)], human
        col = PAL["mid2"]
    else:
        sub = h[(h.genome == gen) & (h.contig == contig)]
        spans = [(max(r.qstart, X0), min(r.qend, X1)) for r in sub.drop_duplicates(["qstart", "qend"]).itertuples()]
        res = {r.pos: r.residue for r in sub.itertuples()}
        col = BOWC if "intronless" in lab else PAL["sage"]
    for a, b in spans:
        ax.add_patch(mpatches.Rectangle((a, y - 0.42), b - a, 0.22, color=col, lw=0))
    for p, a in res.items():
        ax.text(p, y + 0.05, a, fontsize=6, ha="center", va="center")
ax.text((X0 + X1) / 2, 5.25, f"{gene('HDAC2')} residues {X0} to {X1}", fontsize=6, ha="center", va="bottom")
panel_letter(fig, ax, "B", dx_mm=-40, dy_mm=3)

# C: other published residues, model and raw genomes
pubw = json.load(open(RES / "rawcheck_summary.json"))["published_windows"]
cols = [("MYT1_820", "MYT1", "820"), ("VEGFD_174", "VEGFD", "174")]
rlab = [("human", "Human"), ("bowhead_annotated", "Bowhead model"), ("bowhead_raw", "Bowhead genome"),
        ("E_japonica_raw", "Pacific right whale"), ("E_glacialis_raw", "Atlantic right whale")]
ax = mm_axes(fig, 155, 6, 15, 34)
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(len(rlab) - 0.5, -0.5)
ax.axis("off")
for j, (key, g, p) in enumerate(cols):
    ax.text(j, -0.75, f"{gene(g)}\n{p}", fontsize=6, ha="center", va="bottom")
    for i, (rk, _) in enumerate(rlab):
        a = pubw[key][rk]
        if rk != "human" and a != pubw[key]["human"]:
            ax.add_patch(mpatches.Rectangle((j - 0.35, i - 0.38), 0.7, 0.76, color=PAL["magenta_light"], lw=0))
        ax.text(j, i, a, fontsize=6, ha="center", va="center")
for i, (_, lab) in enumerate(rlab):
    ax.text(-0.55, i, lab, fontsize=6, ha="right", va="center")
panel_letter(fig, ax, "C", dx_mm=-24, dy_mm=8)
audit_text(fig)
save(fig, str(FIGS / "fig2"))

for f in ("fig1.png", "fig2.png"):
    shutil.copy(FIGS / f, SITE_FIGS / f)
print("figures written")
