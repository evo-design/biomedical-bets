"""Figure 1: TOGA calls of NLRP3 across mammals, the inactivating mutations in the three free-tailed bat assemblies,
the check in further bat genomes with NLRP12 and ZNF496 controls, and the human burden associations.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png}.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Rectangle, FancyBboxPatch

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
STOP, FS, KEEP = PAL["magenta"], PAL["blue"], PAL["sage"]


def read(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


calls = read("toga_calls.tsv")
lesions = read("toga_lesions.tsv")
pairs = read("toga_pairs.tsv")
mp = read("miniprot.tsv")

fig = new_figure(height_mm=100)

# ------------------------------------------------------------------ A: TOGA calls by group
order = ["free-tailed bats", "other bats", "other mammals"]
label = {"free-tailed bats": "Free-tailed bats", "other bats": "Other bats", "other mammals": "Other mammals"}
cats = [("Intact", ("I", "PI"), PAL["blue_light"]), ("Uncertain loss", ("UL",), PAL["lavender"]),
        ("Lost", ("L",), STOP), ("Missing or other", ("M", "PM", "PG", "NA"), PAL["mid2"])]
bg = N["toga"]["by_group"]
ax = mm_axes(fig, 30, 66, 28, 14)
style_axes(ax)
for i, g in enumerate(order):
    d = bg[g]
    n = d["n"]
    left = 0.0
    for name, keys, col in cats:
        v = sum(d.get(k, 0) for k in keys) / n
        if v > 0:
            ax.barh(i, v, left=left, height=0.65, color=col, ec="none")
        left += v
    ax.text(1.04, i, f"{d['lost']}/{n}", ha="left", va="center", fontsize=5.5)
ax.text(1.04, -0.95, "Lost", ha="left", va="center", fontsize=5.5)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([label[g] for g in order])
ax.set_ylim(len(order) - 0.5, -0.6)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50", "100"])
ax.set_xlabel("Share of TOGA assemblies (%)")
for k, (name, keys, col) in enumerate(cats):
    xx, yy = -0.85 + (k % 2) * 0.95, -2.75 + (k // 2) * 0.8
    ax.add_patch(Rectangle((xx, yy - 0.25), 0.08, 0.5, fc=col, ec="none", clip_on=False))
    ax.text(xx + 0.12, yy, name, ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-27.0, dy_mm=12.0)

# ------------------------------------------------------------------ B: TOGA lesions in the three free-tailed bats
mol = sorted((r for r in calls if r["family"] == "Molossidae"), key=lambda r: r["species"])
ax = mm_axes(fig, 76, 54, 94, 40)
ax.set_xlim(0, 94)
ax.set_ylim(0, 40)
ax.axis("off")
L = 1036
x0, w = 25.0, 66.0
u = w / L
ax.text(x0, 39.0, f"TOGA inactivating mutations in human {gene('NLRP3')} (ENST00000391828)", ha="left", va="center",
        fontsize=6)
ys = {r["dir"]: 29.0 - 8.0 * k for k, r in enumerate(mol)}
shared_fs = {(p[k], int(p["codon"])) for p in pairs if p["type"].startswith("FS") for k in ("assembly_a", "assembly_b")}
for r in mol:
    y = ys[r["dir"]]
    ax.add_patch(Rectangle((x0, y - 1.3), w, 2.6, fc=PAL["light"], ec=INK, lw=0.4))
    ax.text(x0 - 1.0, y, r["species"], ha="right", va="center", fontsize=5.5, style="italic")
    for l in lesions:
        if l["dir"] != r["dir"] or l["codon"] == "0":
            continue
        xx = x0 + (int(l["codon"]) - 0.5) * u
        if l["type"] == "STOP":
            ax.plot([xx, xx], [y - 1.6, y + 1.6], color=STOP, lw=1.2, solid_capstyle="butt")
        elif l["type"].startswith("FS"):
            sh = (r["dir"], int(l["codon"])) in shared_fs
            ax.plot([xx], [y + 2.1], marker="v", ms=3.6 if sh else 3.0, color=FS, mec=INK if sh else "none", mew=0.6)
    ex = [l for l in lesions if l["dir"] == r["dir"] and l["type"] in ("Deleted exon", "Missing exon")]
    txt = "; ".join(f"exon {l['exon']} {'deleted' if l['type'] == 'Deleted exon' else 'not found'}" for l in ex)
    if txt:
        ax.text(x0 + w, y - 2.4, txt, ha="right", va="top", fontsize=5)
for tick in (1, 500, 1036):
    xx = x0 + (tick - 0.5) * u
    ax.plot([xx, xx], [6.6, 5.8], color=INK, lw=0.5)
    ax.text(xx, 5.2, f"{tick:,}", ha="center", va="top", fontsize=5.5)
ax.text(x0 + w / 2, 1.8, "Codon", ha="center", va="top", fontsize=6)
ax.plot([x0 + 0.5, x0 + 2.3], [34.5] * 2, color=STOP, lw=1.2)
ax.text(x0 + 3.0, 34.5, "Stop", ha="left", va="center", fontsize=5.5)
ax.plot([x0 + 12.5], [34.5], marker="v", ms=3.0, color=FS, mec="none")
ax.text(x0 + 13.8, 34.5, "Frameshift (outlined: identical in two genera)", ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-3.0, dy_mm=-1.0)

# ------------------------------------------------------------------ C: direct alignment to further bat genomes
rows = [("tadbra_mtadbra1", "Brazilian free-tailed bat, mTadBra1"), ("molmol_mmolmol1", "Pallas's mastiff bat, mMolMol1"),
        ("molalv_mmolalv2", gene(r"Molossus\ alvarezi") + ", mMolAlv2"), ("myodau_mmyodau2", "Daubenton's bat, mMyoDau2"),
        ("phyhas_pe091", "Greater spear-nosed bat, PE091"), ("cynsph_cyspwhu", "Greater short-nosed fruit bat, CYSPWHU")]
get = {(r["label"], r["region_gene"], r["query"]): r for r in mp}
cols = [("NLRP3", "hs_NLRP3", "Human\nNLRP3"), ("NLRP3", "mm_NLRP3", "Bat\nNLRP3"), ("NLRP12", "hs_NLRP12", "Human\nNLRP12"),
        ("NLRP3", "hs_ZNF496", "Human\nZNF496")]
ax = mm_axes(fig, 50, 6, 56, 38)
ax.set_xlim(-0.6, len(cols) - 0.4)
ax.set_ylim(len(rows) + 0.1, -2.2)
ax.axis("off")
cell = dict(boxstyle="round,pad=0,rounding_size=0.08")
for i, (key, lab) in enumerate(rows):
    y = i + (0.3 if i >= 3 else 0)
    ax.text(-0.75, y, lab, ha="right", va="center", fontsize=5.5)
    for j, (g, q, _) in enumerate(cols):
        r = get[(key, g, q)]
        bad = int(r["fs"]) + int(r["st"]) > 0
        ax.add_patch(FancyBboxPatch((j - 0.45, y - 0.38), 0.9, 0.76, fc=STOP if bad else KEEP, ec="none",
                                    alpha=0.35, **cell))
        ax.text(j, y, f"{r['fs']}, {r['st']}", ha="center", va="center", fontsize=5.5)
for j, (g, q, lab) in enumerate(cols):
    ax.text(j, -0.6, lab, ha="center", va="bottom", fontsize=5.5)
ax.text((len(cols) - 1) / 2, -1.9, "Frameshifts, stops in the best alignment", ha="center", va="bottom", fontsize=5.5)
ax.plot([-3.3, len(cols) - 0.4], [2.65] * 2, color=PAL["mid"], lw=0.5, clip_on=False)
panel_letter(fig, ax, "C", dx_mm=-47.0, dy_mm=-1.0)

# ------------------------------------------------------------------ D: human burden
B = N["burden"]
rows = [("CRP, UK Biobank", B["crp_az"]), ("CRP, Genes & Health", B["crp_gh"]),
        ("Neutrophils, Genes & Health", B["neutrophils_gh"])]
ax = mm_axes(fig, 142, 12, 26, 24)
style_axes(ax)
for i, (trait, d) in enumerate(rows):
    ax.plot([d["lo"], d["hi"]], [i, i], color=FS, lw=1.0)
    ax.plot([d["beta"]], [i], "o", ms=3.0, color=FS, mec="none")
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([t for t, _ in rows])
ax.set_ylim(len(rows) - 0.5, -0.6)
ax.set_xlim(-0.5, 0.05)
ax.set_xticks([-0.4, -0.2, 0])
ax.set_xticklabels(["\u22120.4", "\u22120.2", "0"])
ax.set_xlabel("Effect in carriers (\u03b2)")
ax.set_title(f"{gene('NLRP3')} variant carriers", fontsize=6, loc="left")
panel_letter(fig, ax, "D", dx_mm=-34.0, dy_mm=6.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
