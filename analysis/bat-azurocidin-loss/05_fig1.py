"""Figure 1: azurocidin (AZU1) is intact in one bat lineage and lost at least four times (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, save, audit_text, gene  # noqa: E402
from tree import TREE, loss_branches, tips  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
t = pd.read_csv(RES / "toga_assemblies.tsv", sep="\t", keep_default_na=False)
g = pd.read_csv(RES / "azu1_by_genome.tsv", sep="\t", keep_default_na=False).set_index("genome")

C = {"intact": PAL["blue"], "disrupted": PAL["magenta"], "remnants": PAL["magenta_light"], "none": PAL["light"]}
LABEL = {"intact": "intact copy", "disrupted": "disrupted copy", "remnants": "fragments only",
         "none": "nothing detected"}
fig = new_figure(height_mm=128)

# ---------------- A: the human locus
ax = mm_axes(fig, 8, 108, 70, 16)
ax.set_xlim(0, 100)
ax.set_ylim(0, 30)
ax.axis("off")
genes = [("PLPPR3", 2, 14, PAL["mid"]), ("AZU1", 30, 12, C["intact"]), ("PRTN3", 48, 12, PAL["mid"]),
         ("ELANE", 64, 12, PAL["mid"]), ("CFD", 80, 12, PAL["mid"])]
ax.plot([2, 92], [18, 18], color=INK, lw=0.6)
for name, x, w, col in genes:
    ax.add_patch(FancyBboxPatch((x, 14), w, 8, boxstyle="round,pad=0,rounding_size=1.2", fc=col, ec=INK, lw=0.4))
    ax.text(x + w / 2, 11, gene(name), ha="center", va="top", fontsize=6)
ax.annotate("", xy=(16, 25), xytext=(48, 25), arrowprops=dict(arrowstyle="<->", lw=0.4, color=INK, shrinkA=0, shrinkB=0))
ax.text(32, 26.5, "slot searched in each genome", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-6, dy_mm=-1)

# ---------------- B: bat tree with raw-genome calls, and AZU1 codons left in the slot
order = tips(TREE)
controls = [x for x in g.index if g.loc[x, "group"] == "control"]
rows = order + [None, None] + controls
ny = len(rows)
X0, Y0, H = 2, 6, 100
axt = mm_axes(fig, X0, Y0, 22, H)        # tree
axn = mm_axes(fig, X0 + 22.5, Y0, 30, H)  # species names
axb = mm_axes(fig, X0 + 55, Y0, 22, H)    # bars
axf = mm_axes(fig, X0 + 78, Y0, 22, H)    # family labels
for a in (axt, axn, axf):
    a.set_ylim(ny - 0.5, -0.5)
    a.axis("off")
axb.set_ylim(ny - 0.5, -0.5)
ypos = {name: i for i, name in enumerate(rows) if name}
intact = {x: int(g.loc[x, "azu1_intact_anywhere"]) for x in order}
loss_nodes = loss_branches(TREE, intact)
is_loss = lambda c: any(c is x for x in loss_nodes)


def depth(node):
    return 0 if isinstance(node, str) else 1 + max(depth(c) for c in node[1])


XT = 10.0
step = XT / depth(TREE)


def draw(node, d):
    if isinstance(node, str):
        return ypos[node]
    x = d * step
    ys = []
    for c in node[1]:
        cy = draw(c, d + 1)
        cx = XT if isinstance(c, str) else (d + 1) * step
        axt.plot([x, cx], [cy, cy], color=INK, lw=0.5, solid_capstyle="butt")
        if is_loss(c):
            xm = x + min(cx - x, step) * 0.5
            axt.plot([xm, xm], [cy - 0.45, cy + 0.45], color=PAL["red"], lw=1.6, solid_capstyle="butt")
        ys.append(cy)
    axt.plot([x, x], [min(ys), max(ys)], color=INK, lw=0.5)
    return (min(ys) + max(ys)) / 2


draw(TREE, 0)
axt.set_xlim(-0.2, XT + 0.1)
for name in order + controls:
    lab = name.replace("_", " ").replace("Canis lupus familiaris", "Canis familiaris")
    axn.text(0.5, ypos[name], lab, ha="left", va="center", fontsize=5.5, style="italic")
axn.set_xlim(0, 30)
axn.text(0.5, ypos[controls[0]] - 1.3, "Other mammals", ha="left", va="center", fontsize=6)
for name in order + controls:
    y = ypos[name]
    r = g.loc[name]
    if not r["evaluable"]:
        axb.text(3, y, "not evaluable", ha="left", va="center", fontsize=5.5)
        continue
    axb.barh(y, int(r["azu1_codons"]), height=0.72, color=C[r["call"]], ec=INK, lw=0.3)
    if r["call"] == "none":
        axb.plot([0], [y], marker="|", color=INK, ms=3, mew=0.5)
    if int(r["slot_N"] or 0) > 0:
        axb.text(max(int(r["azu1_codons"]), 0) + 6, y, "gap", ha="left", va="center", fontsize=5)
axb.set_xlim(0, 251)
axb.set_xticks([0, 125, 250])
axb.set_yticks([])
axb.spines["left"].set_visible(False)
axb.set_xlabel(f"{gene('AZU1')} codons in slot")
# family labels with brackets
fams = []
for name in order + controls:
    f = g.loc[name, "family"]
    if fams and fams[-1][0] == f and g.loc[name, "group"] == "bat":
        fams[-1][2] = ypos[name]
    elif g.loc[name, "group"] == "bat":
        fams.append([f, ypos[name], ypos[name]])
for f, a, b in fams:
    axf.plot([0.5, 0.5], [a - 0.3, b + 0.3], color=INK, lw=0.4)
    axf.text(1.5, (a + b) / 2, f, ha="left", va="center", fontsize=5.5)
axf.set_xlim(0, 22)
handles = [Rectangle((0, 0), 1, 1, fc=C[k], ec=INK, lw=0.3) for k in ("intact", "disrupted", "remnants")]
fig.legend(handles + [Line2D([], [], color=PAL["red"], lw=1.6)],
           [LABEL[k] for k in ("intact", "disrupted", "remnants")] + ["inferred loss"],
           loc="lower left", bbox_to_anchor=(80 / 171.9, 7 / 128), fontsize=5.5)
panel_letter(fig, axt, "B", dx_mm=0, dy_mm=3)

# ---------------- C: TOGA AZU1 loss by order (high-quality placental set)
hq = t[t.hq == 1]
orders = [("Bats", hq[hq.bat == 1])] + [(o, hq[hq.order == o]) for o in
                                        ("Rodentia", "Carnivora", "Lagomorpha", "Pholidota", "Primates", "Ruminantia",
                                         "Whippomorpha", "Perissodactyla")]
axc = mm_axes(fig, 132, 62, 30, 46)
for i, (o, s) in enumerate(orders):
    lost = s.AZU1.isin(["L", "UL"]).mean() * 100
    axc.barh(i, lost, height=0.7, color=PAL["magenta"] if o == "Bats" else PAL["mid"], ec=INK, lw=0.3)
    axc.text(101, i, f"{int(s.AZU1.isin(['L', 'UL']).sum())}/{len(s)}", ha="left", va="center", fontsize=5.5)
axc.set_yticks(range(len(orders)))
axc.set_yticklabels([o for o, _ in orders])
axc.set_ylim(len(orders) - 0.5, -0.5)
axc.set_xlim(0, 100)
axc.set_xticks([0, 50, 100])
axc.set_xlabel(f"Species with {gene('AZU1')} lost (%)")
panel_letter(fig, axc, "C", dx_mm=-20, dy_mm=2)

# ---------------- D: the neighboring paralogs stay intact in bats (TOGA, high-quality set)
axd = mm_axes(fig, 132, 14, 30, 30)
bats = hq[hq.bat == 1]
gl = ["AZU1", "PRTN3", "ELANE", "CFD", "PLPPR3"]
for i, x in enumerate(gl):
    k = int((bats[x] == "I").sum())
    axd.barh(i, 100 * k / len(bats), height=0.7, color=C["intact"] if x != "AZU1" else PAL["magenta"], ec=INK, lw=0.3)
    axd.text(101, i, f"{k}/{len(bats)}", ha="left", va="center", fontsize=5.5)
axd.set_yticks(range(len(gl)))
axd.set_yticklabels([gene(x) for x in gl])
axd.set_ylim(len(gl) - 0.5, -0.5)
axd.set_xlim(0, 100)
axd.set_xticks([0, 50, 100])
axd.set_xlabel("Bat species intact (%)")
panel_letter(fig, axd, "D", dx_mm=-20, dy_mm=2)

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "bat-azurocidin-loss"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(out / "fig1.png", site / "fig1.png")
print("fig1 written")
