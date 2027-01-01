"""Figure 1: human hepatocytes carry more ACVR1 (ALK2) than BMPR1A (ALK3) transcripts, mouse hepatocytes the reverse;
a known human-mouse switch (PRKAB1/PRKAB2) is recovered; other liver cells lean BMPR1A; bulk liver of five species and
liver of 22 rodent and mole species."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
HUM, MOU = PAL["violet"], PAL["sage"]
rng = np.random.default_rng(1)
fig = new_figure(112)

G = pd.read_csv(RES / "census_groups.tsv", sep="\t")
Dn = pd.read_csv(RES / "census_donors.tsv", sep="\t")
Dn = Dn[((Dn.ACVR1 + Dn.BMPR1A) >= 20) & ~Dn.duplicate]   # each animal once
CATS = [("homo_sapiens", "cell", "Human\ncells", HUM), ("homo_sapiens", "nucleus", "Human\nnuclei", HUM),
        ("mus_musculus", "cell", "Mouse\ncells", MOU)]


def half_line(ax, horizontal=True):
    (ax.axhline if horizontal else ax.axvline)(0.5, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=0)


def share_axis(ax, label, horizontal=True):
    ticks, lab = [0, 0.25, 0.5, 0.75, 1], ["0", "", "0.5", "", "1"]
    if horizontal:
        ax.set_ylim(0, 1.02); ax.set_yticks(ticks); ax.set_yticklabels(lab)
        if label:
            ax.set_ylabel(label)
    else:
        ax.set_xlim(0, 1.02); ax.set_xticks(ticks); ax.set_xticklabels(lab)
        if label:
            ax.set_xlabel(label)


def strip(ax, tab, col, size):
    for i, (org, susp, lab, c) in enumerate(CATS):
        v = tab[(tab.organism == org) & (tab.suspension_type == susp)][col].dropna()
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=size, color=c, edgecolor=INK, linewidth=0.3, zorder=3)
        ax.plot([i - 0.3, i + 0.3], [v.median()] * 2, color=INK, lw=0.8, zorder=4)
    ax.set_xticks(range(len(CATS))); ax.set_xticklabels([c[2] for c in CATS], fontsize=5.5)
    ax.set_xlim(-0.6, len(CATS) - 0.4)


# ---------------- A: Census hepatocyte groups
ax = mm_axes(fig, 13, 66, 29, 40); style_axes(ax)
strip(ax, G, "share", 9)
half_line(ax); share_axis(ax, "ALK2 share")
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------- B: donors
ax = mm_axes(fig, 51, 66, 29, 40); style_axes(ax)
strip(ax, Dn, "share", 4)
half_line(ax); share_axis(ax, None)
panel_letter(fig, ax, "B", dx_mm=-6)

# ---------------- C: control, PRKAB1 share of PRKAB1 + PRKAB2 in the same groups
ax = mm_axes(fig, 92, 66, 29, 40); style_axes(ax)
strip(ax, G, "prkab1_share", 9)
half_line(ax); share_axis(ax, f"{gene('PRKAB1')} share")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D: HPA liver cell types, ACVR1 and BMPR1A nCPM
ax = mm_axes(fig, 13, 12, 42, 38); style_axes(ax)
H = pd.read_csv(RES / "hpa_liver_cells.tsv", sep="\t")
names = {"hepatocytes": "Hepato-\ncytes", "cholangiocytes": "Cholangio-\ncytes", "hepatic stellate cells": "Stellate\ncells",
         "kupffer cells": "Kupffer\ncells"}
w = 0.36
for i, (_, r) in enumerate(H.iterrows()):
    ax.bar(i - w / 2, r.ACVR1, width=w, color=HUM, edgecolor=INK, linewidth=0.3, zorder=2)
    ax.bar(i + w / 2, r.BMPR1A, width=w, color=PAL["violet_light"], edgecolor=INK, linewidth=0.3, zorder=2)
ax.set_xticks(range(len(H))); ax.set_xticklabels([names[c] for c in H["Cell type"]], fontsize=5.5)
ax.set_ylabel("nCPM"); ax.set_xlim(-0.6, len(H) - 0.4); ax.set_ylim(0, 85)
ax.bar([0], [0], color=HUM, edgecolor=INK, linewidth=0.3, label=gene("ACVR1"))
ax.bar([0], [0], color=PAL["violet_light"], edgecolor=INK, linewidth=0.3, label=gene("BMPR1A"))
ax.legend(loc="upper left", fontsize=5.5, bbox_to_anchor=(0.0, 1.05))
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------- E: bulk liver of five species from one study
ax = mm_axes(fig, 67, 12, 32, 38); style_axes(ax)
Z = pd.read_csv(RES / "gse325522_liver.tsv", sep="\t")
order = [("cyno", "Macaque", PAL["lavender"]), ("dog", "Dog", PAL["mauve"]), ("pig", "Pig", PAL["magenta_light"]),
         ("mouse", "Mouse", MOU), ("rat", "Rat", MOU)]
if set(order_sp := [o[0] for o in order]) != set(Z.species):
    raise SystemExit(f"species in table {sorted(Z.species.unique())} differ from panel E order {order_sp}")
for i, (sp, lab, c) in enumerate(order):
    v = Z[Z.species == sp]["share"]
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=8, color=c, edgecolor=INK, linewidth=0.3, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [v.median()] * 2, color=INK, lw=0.8, zorder=4)
ax.set_xticks(range(len(order)))
ax.set_xticklabels([o[1] for o in order], fontsize=5.5, rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(order) - 0.4); half_line(ax); share_axis(ax, "ALK2 share")
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------------- F: liver of 22 rodent and mole species (one study), log2 ACVR1 / BMPR1A
ax = mm_axes(fig, 146, 12, 19, 94); style_axes(ax)
S = pd.read_csv(RES / "gse190756_species.tsv", sep="\t").sort_values("median_log2", ascending=False).reset_index(drop=True)
INFO = {"Cricetulus barabensis": ("Dwarf hamster", "muroid"), "Bramus lutescens": ("Mole vole", "muroid"),
        "Ondatra zibethicus": ("Muskrat", "muroid"), "Acomys russatus": ("Spiny mouse", "muroid"),
        "Mus musculus": ("House mouse", "muroid"), "Condylura cristata": ("Star-nosed mole", "mole"),
        "Rattus rattus": ("Black rat", "muroid"), "Sciurus carolinensis": ("Gray squirrel", "squirrel"),
        "Octodon degus": ("Degu", "cavy"), "Heterocephalus glaber": ("Naked mole-rat", "cavy"),
        "Scalopus aquaticus": ("Eastern mole", "mole"), "Castor canadensis": ("Beaver", "squirrel"),
        "Tamiasciurus hudsonicus": ("Red squirrel", "squirrel"), "Cuniculus paca": ("Paca", "cavy"),
        "Neotoma cinerea": ("Woodrat", "muroid"), "Mesocricetus auratus": ("Golden hamster", "muroid"),
        "Peromyscus maniculatus": ("Deer mouse", "muroid"), "Tamias striatus": ("Eastern chipmunk", "squirrel"),
        "Marmota monax": ("Woodchuck", "squirrel"), "Chinchilla lanigera": ("Chinchilla", "cavy"),
        "Cavia porcellus": ("Guinea pig", "cavy"), "Myocastor coypus": ("Coypu", "cavy")}
missing = set(S.species) - set(INFO)
if missing:
    raise SystemExit(f"no common name for {missing}")
GC = {"muroid": MOU, "cavy": PAL["blue"], "squirrel": PAL["wheat"], "mole": PAL["mid"]}
Smp = pd.read_csv(RES / "gse190756_samples.tsv", sep="\t")
Smp = Smp[(Smp.ACVR1 + Smp.BMPR1A) > 0]
y = np.arange(len(S))[::-1]
for yi, (_, r) in zip(y, S.iterrows()):
    v = Smp[Smp.species == r.species]["log2_alk2_alk3"]
    ax.plot([v.min(), v.max()], [yi, yi], color=PAL["mid"], lw=0.6, zorder=1)
    big = r.species == "Mus musculus"
    ax.scatter(r.median_log2, yi, s=18 if big else 10, color=GC[INFO[r.species][1]], edgecolor=INK,
               linewidth=0.8 if big else 0.3, zorder=3)
ax.set_yticks(y); ax.set_yticklabels([INFO[s][0] for s in S.species], fontsize=5.5)
ax.set_ylim(-0.7, len(S) - 0.3)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.set_xlim(-3.6, 3.2); ax.set_xticks([-3, -2, -1, 0, 1, 2, 3]); ax.set_xticklabels(["\u22123", "", "", "0", "", "", "3"])
ax.set_xlabel(f"log2 {gene('ACVR1')} / {gene('BMPR1A')}")
panel_letter(fig, ax, "F", dx_mm=-22)

# ---------------- legend for F
ax = mm_axes(fig, 102, 13, 20, 16); ax.axis("off")
for j, (lab, key) in enumerate([("Mouse-like rodents", "muroid"), ("Cavy-like rodents", "cavy"),
                                ("Other rodents", "squirrel"), ("Moles", "mole")]):
    ax.scatter(0.03, 0.92 - j * 0.28, s=10, color=GC[key], edgecolor=INK, linewidth=0.3, transform=ax.transAxes)
    ax.text(0.13, 0.92 - j * 0.28, lab, va="center", fontsize=5.5, transform=ax.transAxes)

audit_text(fig)
out = HERE / "figures" / "fig1"
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "alk2-hepatocyte-ratio"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
