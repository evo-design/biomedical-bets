"""Figure 1: HHLA2 and TMIGD2 are kept or lost together across mammals, repeatedly, and both are kept in many rodents.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import FIG, HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
C = pd.read_csv(RES / "classes.tsv", sep="\t").set_index("group")
F = pd.read_csv(RES / "rodent_families.tsv", sep="\t")
L = pd.read_csv(RES / "colossage.tsv", sep="\t")
L = L[L.rule == "main"]
CMP = pd.read_csv(RES / "comparators.tsv", sep="\t")
Q = pd.read_csv(RES / "refseq_check.tsv", sep="\t")
KEEP, ONE, LOST = PAL["blue"], PAL["mid"], PAL["magenta"]
H, T = gene("HHLA2"), gene("TMIGD2")

fig = new_figure(118)

# (A) joint calls, 2 x 2
ax = mm_axes(fig, 14, 70, 34, 34)
ax.set_xlim(0, 2)
ax.set_ylim(0, 2)
ax.set_aspect("equal")
ax.axis("off")
cells = {(0, 1): (N["all_both_I"], KEEP), (1, 1): (N["all_only_HHLA2_I"], ONE),
         (0, 0): (N["all_only_TMIGD2_I"], ONE), (1, 0): (N["all_both_L"], LOST)}
for (cx, cy), (v, c) in cells.items():
    ax.add_patch(Rectangle((cx + 0.04, cy + 0.04), 0.92, 0.92, facecolor=c, alpha=0.85 if c != ONE else 0.6, lw=0))
    ax.text(cx + 0.5, cy + 0.5, str(v), ha="center", va="center", fontsize=8)
ax.text(0.5, 2.08, "intact", ha="center", va="bottom", fontsize=6)
ax.text(1.5, 2.08, "lost", ha="center", va="bottom", fontsize=6)
ax.text(1.0, 2.32, f"{T} call", ha="center", va="bottom", fontsize=6)
ax.text(-0.08, 1.5, "intact", ha="right", va="center", fontsize=6)
ax.text(-0.08, 0.5, "lost", ha="right", va="center", fontsize=6)
ax.text(-0.62, 1.0, f"{H} call", ha="center", va="center", rotation=90, fontsize=6)
ax.text(1.0, -0.12, f"{N['all_n']} mammal species with definite calls", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-12, dy_mm=4)

# (B) by order and in high-quality assemblies
ax = mm_axes(fig, 80, 70, 34, 34)
style_axes(ax)
groups = [("Primates", "Primates"), ("Rodentia", "Rodents"), ("Carnivora", "Carnivores"), ("Chiroptera", "Bats"),
          ("other", "Other mammals"), ("high_quality", "High-quality\nassemblies")]
for i, (g, lab) in enumerate(groups):
    r = C.loc[g]
    y = len(groups) - 1 - i
    segs = [(r.both_I / r.n, KEEP), ((r.only_HHLA2_I + r.only_TMIGD2_I) / r.n, ONE), (r.both_L / r.n, LOST)]
    left = 0
    for v, c in segs:
        ax.barh(y, 100 * v, left=100 * left, height=0.66, color=c, lw=0)
        left += v
    ax.text(101.5, y, str(int(r.n)), va="center", fontsize=6)
ax.set_yticks(range(len(groups)))
ax.set_yticklabels([lab for _, lab in groups][::-1])
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_xlabel("Species (%)")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.text(101.5, len(groups) - 0.35, "n", fontsize=6, va="bottom")
for x, c, lab in [(0, KEEP, "both intact"), (40, ONE, "one lost"), (70, LOST, "both lost")]:
    ax.add_patch(Rectangle((x, len(groups) - 0.05), 4, 0.45, facecolor=c, lw=0, clip_on=False))
    ax.text(x + 5.5, len(groups) + 0.17, lab, fontsize=6, va="center")
panel_letter(fig, ax, "B", dx_mm=-24, dy_mm=4)

# (C) comparator genes
ax = mm_axes(fig, 136, 70, 32, 34)
style_axes(ax)
bins = np.linspace(-0.5, 0.9, 57)  # covers every comparator (lowest difference about -0.46)
if CMP["diff"].min() < bins[0] or CMP["diff"].max() > bins[-1]:
    raise SystemExit("comparator differences fall outside the histogram bins")
ax.hist(CMP["diff"], bins=bins, color=PAL["mid"], lw=0)
ax.set_yscale("log")
ax.set_ylim(0.7, 2e4)
hh = CMP[CMP["rank"] == 1].iloc[0]
ax.annotate(f"{H}\nrank {N['hhla2_rank']}", xy=(hh["diff"], 1), xytext=(hh["diff"], 40), ha="center", fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["ink"]))
ax.set_xlabel(f"Lost without {T} minus\nlost with it (fraction)")
ax.set_ylabel("Genes")
ax.set_xticks([-0.4, 0, 0.4, 0.8])
ax.set_xticklabels(["−0.4", "0", "0.4", "0.8"])
ax.text(-0.48, 2e4, f"{N['n_comparators']:,} genes", fontsize=6, va="top")
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=4)

# (D) co-loss lineages
ax = mm_axes(fig, 46, 10, 30, 46)
style_axes(ax)
names = {"Yangochiroptera": "Yangochiroptera bats", "Feliformia": "Cats, hyenas, mongooses",
         "Murinae": "Old World mice and rats", "Rhinolophoidea": "Horseshoe bats and relatives",
         "Sciuridae": "Squirrels", "Lagomorpha": "Rabbits, hares, pikas", "Canidae": "Dogs and foxes",
         "Heteromyidae": "Kangaroo rats, pocket mice", "Hyracoidea": "Hyraxes", "Deomyinae": "Golden spiny mouse",
         "Metatheria": "A cuscus (marsupial)", "Rousettus": "Egyptian fruit bat"}
Ls = L.sort_values("n_species", ascending=True)
ax.barh(range(len(Ls)), Ls.n_species, height=0.66, color=LOST, lw=0)
ax.set_yticks(range(len(Ls)))
ax.set_yticklabels([names[t] for t in Ls.taxon])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Species with both lost")
ax.set_xlim(0, 22)
ax.set_xticks([0, 10, 20])
ax.set_ylim(-0.6, len(Ls) - 0.4)
panel_letter(fig, ax, "D", dx_mm=-40, dy_mm=4)

# (E) rodent families
ax = mm_axes(fig, 104, 10, 26, 46)
style_axes(ax)
Fs = F.copy()
Fs["one"] = Fs.IL + Fs.LI
# top to bottom: families with both genes kept (most species first), then families with losses
Fs["grp"] = np.where(Fs.LL > 0, 1, np.where(Fs.II > 0, 0, 2))
Fs = Fs.sort_values(["grp", "n", "family"], ascending=[True, False, True]).iloc[::-1].reset_index(drop=True)
for y, r in enumerate(Fs.itertuples()):
    left = 0
    for v, c in [(r.II, KEEP), (r.one, ONE), (r.LL, LOST)]:
        ax.barh(y, v, left=left, height=0.66, color=c, lw=0)
        left += v
ax.set_yticks(range(len(Fs)))
ax.set_yticklabels(Fs.family)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Rodent species")
ax.set_xlim(0, 19)
ax.set_xticks([0, 5, 10, 15])
ax.set_ylim(-0.6, len(Fs) - 0.4)
panel_letter(fig, ax, "E", dx_mm=-25, dy_mm=4)

# (F) RefSeq protein models against TOGA calls
ax = mm_axes(fig, 146, 10, 22, 46)
style_axes(ax)
sp_order = ["Cavia porcellus", "Heterocephalus glaber", "Chinchilla lanigera", "Castor canadensis",
            "Mesocricetus auratus", "Cricetulus griseus", "Peromyscus maniculatus bairdii", "Meriones unguiculatus",
            "Mus musculus", "Rattus norvegicus", "Marmota marmota marmota", "Ictidomys tridecemlineatus",
            "Fukomys damarensis", "Felis catus", "Canis lupus familiaris", "Oryctolagus cuniculus"]
short = {"Cavia porcellus": "Guinea pig", "Heterocephalus glaber": "Naked mole-rat", "Chinchilla lanigera": "Chinchilla",
         "Castor canadensis": "Beaver", "Mesocricetus auratus": "Golden hamster", "Cricetulus griseus": "Chinese hamster",
         "Peromyscus maniculatus bairdii": "Deer mouse", "Meriones unguiculatus": "Gerbil", "Mus musculus": "Mouse",
         "Rattus norvegicus": "Rat", "Marmota marmota marmota": "Alpine marmot",
         "Ictidomys tridecemlineatus": "Ground squirrel", "Fukomys damarensis": "Damaraland mole-rat",
         "Felis catus": "Cat", "Canis lupus familiaris": "Dog", "Oryctolagus cuniculus": "Rabbit"}
hq = Q[Q.gene == "HHLA2"].set_index("species")
human = N["human_hhla2_aa"]
for i, s in enumerate(sp_order):
    y = len(sp_order) - 1 - i
    r = hq.loc[s]
    c = KEEP if r.toga == "I" else LOST
    if r.n_models == 0:
        ax.text(2, y, "no model", fontsize=5.5, va="center", ha="left", color=PAL["ink"])
        continue
    v = 100 * r.longest_aa / human
    ax.scatter([v], [y], s=12, marker="o", facecolor=c if not r.low_quality else "white", edgecolor=c, lw=0.8,
               zorder=3)
ax.axvline(100, ls="--", lw=0.5, color=PAL["ink2"])
ax.set_yticks(range(len(sp_order)))
ax.set_yticklabels([short[s] for s in sp_order][::-1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 140)
ax.set_xticks([0, 50, 100])
ax.set_ylim(-0.6, len(sp_order) - 0.4)
ax.set_xlabel(f"RefSeq {H} model\n(% of human length)")
panel_letter(fig, ax, "F", dx_mm=-22, dy_mm=4)
ax.text(0, len(sp_order) + 0.2, "open: flagged low quality", fontsize=5.5, va="bottom")

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", site / "fig1.png")
print("wrote", FIG / "fig1.png")
