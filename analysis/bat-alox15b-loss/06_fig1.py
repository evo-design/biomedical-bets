"""Figure 1: ALOX15B is lost across bats while its neighbors and paralogs are kept (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
t = pd.read_csv(RES / "toga_assemblies.tsv", sep="\t", keep_default_na=False)
rank = pd.read_csv(RES / "bat_rank.tsv", sep="\t")
slot = pd.read_csv(RES / "slot_by_genome.tsv", sep="\t", keep_default_na=False)

C_INTACT, C_UL, C_L, C_OTHER = PAL["blue"], PAL["magenta_light"], PAL["magenta"], PAL["mid2"]
fig = new_figure(height_mm=116)

# ---------------- A: schematic of the locus
ax = mm_axes(fig, 8, 70, 52, 40)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")


def box(x, y, w, label, color, hatch=None, text=True):
    ax.add_patch(FancyBboxPatch((x, y - 4.5), w, 9, boxstyle="round,pad=0,rounding_size=1.2", fc=color, ec=INK,
                                lw=0.4, hatch=hatch))
    if text:
        ax.text(x + w / 2, y - 8, label, ha="center", va="top", fontsize=6)


rows = [(78, "Human, dog, and pig", 30, True), (30, "Bats", 16, False)]
for y, name, gap, has in rows:
    ax.text(0, y + 17, name, ha="left", va="bottom", fontsize=7)
    x0 = 2
    box(x0, y, 16, gene("GUCY2D"), PAL["mid"])
    xs = x0 + 16
    ax.plot([xs, xs + gap], [y, y], color=INK, lw=0.6)
    if has:
        box(xs + gap / 2 - 8, y, 16, gene("ALOX15B"), C_INTACT)
    else:
        ax.add_patch(Rectangle((xs + 2, y - 4.5), gap - 4, 9, fc="none", ec=INK, lw=0.4, ls=(0, (2, 1.5))))
    xb = xs + gap
    box(xb, y, 16, gene("ALOX12B"), PAL["mid"])
    ax.plot([xb + 16, xb + 22], [y, y], color=INK, lw=0.6)
    box(xb + 22, y, 16, gene("ALOXE3"), PAL["mid"])
    ax.annotate("", xy=(xs, y + 7), xytext=(xs + gap, y + 7),
                arrowprops=dict(arrowstyle="<->", lw=0.4, color=INK, shrinkA=0, shrinkB=0))
lo, hi = N["raw_control_slot_kb_min"], N["raw_control_slot_kb_max"]
ax.text(2 + 16 + 15, 78 + 8.5, f"{lo:.1f} to {hi:.1f} kb", ha="center", va="bottom", fontsize=6)
lo, hi = N["raw_bat_slot_kb_min"], N["raw_bat_slot_kb_max"]
ax.text(2 + 16 + 8, 30 + 8.5, f"{lo:.1f} to {hi:.1f} kb", ha="center", va="bottom", fontsize=6)
ax.text(2 + 16 + 8, 30 - 17, "empty or a\ndisrupted remnant", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-6, dy_mm=-2)

# ---------------- B: TOGA ALOX15B calls by clade (high-quality placental set)
hq = t[t.hq == 1].copy()
LAU = {"Carnivora", "Perissodactyla", "Pholidota", "Ruminantia", "Suina", "Tylopoda", "Whippomorpha", "Eulipotyphla"}
EUA = {"Primates", "Rodentia", "Lagomorpha", "Scandentia", "Dermoptera"}


def clade(o):
    if o == "Chiroptera":
        return "Bats"
    if o in LAU:
        return "Other Laurasiatheria"
    if o in EUA:
        return "Euarchontoglires"
    return o


hq["clade"] = hq.order.map(clade)
order = ["Bats", "Other Laurasiatheria", "Euarchontoglires", "Afrotheria", "Xenarthra"]
cat = {"I": "intact", "PI": "intact", "UL": "uncertain loss", "L": "lost"}
hq["cat"] = hq.ALOX15B.map(lambda s: cat.get(s, "other"))
ax = mm_axes(fig, 92, 78, 34, 30)
style_axes(ax)
cols = [("intact", C_INTACT), ("uncertain loss", C_UL), ("lost", C_L), ("other", C_OTHER)]
for i, c in enumerate(order):
    g = hq[hq.clade == c]
    left = 0
    for name, col in cols:
        v = 100 * (g.cat == name).sum() / len(g)
        ax.barh(i, v, left=left, color=col, height=0.7, lw=0)
        left += v
    ax.text(101.5, i, f"{len(g)}", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order)
ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_xlabel(f"Species, {gene('ALOX15B')} call (%)")
ax.text(101.5, -0.95, "n", ha="left", va="center", fontsize=6)
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(fc=col, lw=0, label=name) for name, col in cols], loc="upper left",
          bbox_to_anchor=(-0.02, -0.36), ncol=2, columnspacing=0.8, handlelength=0.8, fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-29, dy_mm=1.5)

# ---------------- C: paralog controls in the 34 bats
genes = ["ALOX15B", "ALOX15", "ALOX12", "ALOX5", "ALOX12B", "ALOXE3"]
ax = mm_axes(fig, 145, 78, 24, 30)
style_axes(ax)
nb = N["hq_bats"]
for i, g in enumerate(genes):
    v = 100 * N[f"hq_bats_{g}_lost"] / nb
    ax.barh(i, v, color=C_L, height=0.65, lw=0)
    ax.text(v + 3, i, f"{N[f'hq_bats_{g}_lost']}", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(genes)))
ax.set_yticklabels([gene(g) for g in genes])
ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_xlabel(f"Bat species lost (%)")
panel_letter(fig, ax, "C", dx_mm=-15, dy_mm=1.5)

# ---------------- D: raw genomes, length of the slot and what it holds
s = slot.copy()
s["label"] = s.genome.str.replace("_", " ").str.replace("Canis lupus familiaris", "Canis familiaris")
ctl = s[s.group == "control"]
bt = s[s.group == "bat"].copy()
sub = {"Pteropodidae": 0, "Rhinolophidae": 1, "Hipposideridae": 1, "Megadermatidae": 1}
bt["k"] = bt.family.map(lambda f: sub.get(f, 2))
bt = bt.sort_values(["k", "family", "genome"])
s = pd.concat([ctl, bt])
ax = mm_axes(fig, 36, 9, 58, 47)
style_axes(ax)
colmap = {"intact": C_INTACT, "remnant": PAL["mauve"], "empty": PAL["light"]}
for i, (_, r) in enumerate(s.iterrows()):
    if r.evaluable == 1:
        ax.barh(i, float(r.slot_kb), color=colmap[r.call], height=0.7, lw=0.3, ec=INK if r.call == "empty" else "none")
    else:
        ax.text(1, i, "not evaluable", va="center", ha="left", fontsize=6, color=INK)
ax.set_yticks(range(len(s)))
ax.set_yticklabels([f"$\\it{{{x.replace(' ', '~')}}}$" for x in s.label], fontsize=6)
ax.invert_yaxis()
ax.axhline(len(ctl) - 0.5, color=PAL["mid"], lw=0.4)
ax.set_xlim(0, 60)
ax.set_xlabel(f"{gene('GUCY2D')} to {gene('ALOX12B')} interval (kb)")
ax.legend(handles=[Patch(fc=colmap["intact"], lw=0, label=f"intact {gene('ALOX15B')}"),
                   Patch(fc=colmap["remnant"], lw=0, label="disrupted remnant"),
                   Patch(fc=colmap["empty"], ec=INK, lw=0.3, label="empty")],
          loc="lower right", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-29, dy_mm=1.5)

# ---------------- E: genome-wide ranking
ax = mm_axes(fig, 118, 9, 48, 47)
style_axes(ax)
ax.scatter(100 * rank.other_lost_share, 100 * rank.bat_lost_share, s=1.2, color=PAL["mid"], lw=0, alpha=0.5,
           rasterized=True)
ax.plot([0, 100], [0, 100], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
r = rank[rank.gene == "ENSG00000179593"].iloc[0]
ax.scatter([100 * r.other_lost_share], [100 * r.bat_lost_share], s=12, color=C_L, lw=0.4, ec=INK, zorder=3)
ax.annotate(gene("ALOX15B"), (100 * r.other_lost_share, 100 * r.bat_lost_share), xytext=(14, -14),
            textcoords="offset points", fontsize=6, arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
ax.set_xlim(-2, 100)
ax.set_ylim(-2, 102)
ax.set_xticks([0, 50, 100])
ax.set_yticks([0, 50, 100])
ax.set_xlabel("Other placental species lost (%)")
ax.set_ylabel("Bat species lost (%)")
panel_letter(fig, ax, "E", dx_mm=-9, dy_mm=1.5)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "bat-alox15b-loss"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("fig1 written")
