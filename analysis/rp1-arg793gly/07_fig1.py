"""Figure 1: glycine at RP1 793 recurs across mammals, at a variable, low-confidence site outside the domains that
hold most disease-causing RP1 missense variants. Reads results/ and numbers.json only."""
import json
import shutil

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade

from common import FIGS, HERE, RES, SITE, SITE_FIGS, residue_groups
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes

N = json.load(open(HERE / "numbers.json"))
gen = pd.read_csv(RES / "genome_residues_793.tsv", sep="\t")
gen = gen[gen.valid]
prot = pd.read_csv(RES / "residues_793.tsv", sep="\t", dtype={"gene_id": str})
ctx = dict(zip(gen.genome, gen.ctx_786_800))
res = dict(zip(gen.genome, gen.res793))
bw = prot[prot.species == "Balaena mysticetus"].iloc[0]
ctx["Balaena_mysticetus"], res["Balaena_mysticetus"] = bw.ctx_786_800, bw.res793
pos = pd.read_csv(RES / "rp1_positions.tsv", sep="\t", index_col=0)
plp = pd.read_csv(RES / "rp1_missense_plp.tsv", sep="\t")
am = pd.read_csv(RES / "alphamissense_used.tsv", sep="\t")   # written by 04_variant.py
am["pos"] = am.protein_variant.str[1:-1].astype(int)

RESCOL = {"G": PAL["magenta"], "R": PAL["mid2"], "K": PAL["blue_light"], "Q": PAL["sage_light"], "N": PAL["wheat"]}
OTHER = PAL["lavender"]

TIPS = [("Homo_sapiens", "Human"), ("Hylobates_agilis", "Agile gibbon"), ("Hylobates_abbotti", "Abbott's gray gibbon"),
        ("Papio_anubis", "Olive baboon"), ("Papio_kindae", "Kinda baboon"), ("Mus_musculus", "Mouse"),
        ("Nannospalax_galili", "Blind mole-rat"), ("Ctenodactylus_gundi", "Gundi"), ("Heterocephalus_glaber", "Naked mole-rat"),
        ("Fukomys_damarensis", "Damaraland mole-rat"), ("Cavia_porcellus", "Guinea pig"), ("Dasyprocta_punctata", "Agouti"),
        ("Myotis_lucifugus", "Little brown bat"), ("Pteropus_vampyrus", "Large flying fox"), ("Canis_lupus_familiaris", "Dog"),
        ("Bos_taurus", "Cow"), ("Hippopotamus_amphibius", "Hippopotamus"), ("Balaenoptera_acutorostrata", "Minke whale"),
        ("Eubalaena_japonica", "Right whale"), ("Balaena_mysticetus", "Bowhead whale"), ("Kogia_breviceps", "Pygmy sperm whale"),
        ("Platanista_gangetica", "Ganges river dolphin"), ("Ziphius_cavirostris", "Cuvier's beaked whale"),
        ("Monodon_monoceros", "Narwhal"), ("Tursiops_truncatus", "Bottlenose dolphin")]
names = dict(TIPS)
for k, _ in TIPS:
    assert k in ctx, k

# ---- pruned cladogram
tree = Phylo.read(RES / "hg38.447way.scientificNames.nh.txt", "newick")
keep = set(names) - {"Balaena_mysticetus"}
for t in list(tree.get_terminals()):
    if t.name not in keep:
        tree.prune(t)
ej = next(c for c in tree.get_terminals() if c.name == "Eubalaena_japonica")
ej.name = None
ej.clades = [Clade(name="Eubalaena_japonica"), Clade(name="Balaena_mysticetus")]
order = [k for k, _ in TIPS]
rank = {k: i for i, k in enumerate(order)}


def sort_clades(c):
    for ch in c.clades:
        sort_clades(ch)
    c.clades.sort(key=lambda ch: min(rank[t.name] for t in ch.get_terminals()))


sort_clades(tree.root)
tip_order = [t.name for t in tree.get_terminals()]
height = {}


def h(c):
    height[id(c)] = 0 if c.is_terminal() else 1 + max(h(ch) for ch in c.clades)
    return height[id(c)]


H = h(tree.root)

fig = new_figure(height_mm=116)
nt = len(tip_order)
row = 2.55
top = 111
ax_t = mm_axes(fig, 5, top - nt * row, 26, nt * row)
ax_t.set_xlim(-0.3, H + 0.2)
ax_t.set_ylim(nt - 0.5, -0.5)
ax_t.axis("off")
ypos = {t: i for i, t in enumerate(tip_order)}


def draw(c):
    x = H - height[id(c)]
    if c.is_terminal():
        return ypos[c.name]
    ys = [draw(ch) for ch in c.clades]
    for ch, y in zip(c.clades, ys):
        xc = H - height[id(ch)] if not ch.is_terminal() else H
        g = ch.is_terminal() and res[ch.name] == "G"
        ax_t.plot([x, xc], [y, y], color=PAL["magenta"] if g else PAL["ink2"], lw=0.9 if g else 0.5, solid_capstyle="butt")
    ax_t.plot([x, x], [min(ys), max(ys)], color=PAL["ink2"], lw=0.5)
    return float(np.mean([min(ys), max(ys)]))


draw(tree.root)
panel_letter(fig, ax_t, "A", dx_mm=-4.5, dy_mm=1.0)

ax_n = mm_axes(fig, 31.5, top - nt * row, 27, nt * row)
ax_n.set_xlim(0, 1)
ax_n.set_ylim(nt - 0.5, -0.5)
ax_n.axis("off")
for t in tip_order:
    ax_n.text(0.02, ypos[t], names[t], fontsize=5.6, va="center", ha="left")

ax_s = mm_axes(fig, 59, top - nt * row, 40, nt * row)
ax_s.set_xlim(-0.5, 14.5)
ax_s.set_ylim(nt - 0.5, -0.5)
ax_s.axis("off")
human = ctx["Homo_sapiens"]
for t in tip_order:
    y = ypos[t]
    for k, a in enumerate(ctx[t]):
        if k == 7:
            ax_s.add_patch(mpatches.Rectangle((k - 0.5, y - 0.45), 1, 0.9, color=RESCOL.get(a, OTHER), lw=0))
        elif a != human[k] and a != "-":
            ax_s.add_patch(mpatches.Rectangle((k - 0.5, y - 0.45), 1, 0.9, color=PAL["faint"], lw=0))
        ax_s.text(k, y, a, fontsize=5.4, ha="center", va="center")
for k, lab in ((0, "786"), (7, "793"), (14, "800")):
    ax_s.text(k, -1.25, lab, fontsize=5.4, ha="center", va="bottom")

# ---- B: residue at 793 across 442 genomes, by group
full = Phylo.read(RES / "hg38.447way.scientificNames.nh.txt", "newick")
groups = residue_groups(full, res)
gl = []
for name, mem in groups:
    rs = [res[x] for x in mem if x in res]
    gl.append((name, len(rs), {a: rs.count(a) for a in set(rs)}))
cats = ["R", "K", "Q", "N", "G"]
ax_b = mm_axes(fig, 128, 57, 37, 48)
style_axes(ax_b)
for i, (name, n, c) in enumerate(gl):
    left = 0
    for a in cats + ["other"]:
        v = c.get(a, 0) if a != "other" else sum(x for k, x in c.items() if k not in cats)
        if v:
            ax_b.barh(i, v / n, left=left, height=0.72, color=RESCOL.get(a, OTHER), lw=0)
            left += v / n
    ax_b.text(1.02, i, f"{n}", fontsize=5.6, va="center")
ax_b.set_yticks(range(len(gl)))
ax_b.set_yticklabels([g[0] for g in gl])
ax_b.set_ylim(len(gl) - 0.5, -0.5)
ax_b.set_xlim(0, 1)
ax_b.set_xticks([0, 0.5, 1])
ax_b.set_xticklabels(["0", "50", "100"])
ax_b.set_xlabel("Genomes with each residue at 793 (%)")
ax_b.tick_params(axis="y", length=0)
ax_b.spines["left"].set_visible(False)
handles = [mpatches.Patch(color=RESCOL[a], label={"R": "Arg", "K": "Lys", "Q": "Gln", "N": "Asn", "G": "Gly"}[a]) for a in cats]
handles.append(mpatches.Patch(color=OTHER, label="Other"))
ax_b.legend(handles=handles, ncol=6, loc="lower left", bbox_to_anchor=(-0.02, 1.0), fontsize=5.6, handlelength=0.8,
            columnspacing=0.6, handletextpad=0.3)
panel_letter(fig, ax_b, "B", dx_mm=-25, dy_mm=4.5)

# ---- C: along the protein
ax_c = mm_axes(fig, 12, 9, 100, 31)
style_axes(ax_c)
x = pos.index.values
amr = pos.am_mean.rolling(15, center=True, min_periods=1).mean()
pl = pos.plddt.rolling(15, center=True, min_periods=1).mean() / 100
for a, b in N["protein"]["dcx_domains"]:   # UniProt P56715 doublecortin domains, read by 04_variant.py
    ax_c.axvspan(a, b, color=PAL["blue_light"], alpha=0.45, lw=0)
ax_c.plot(x, amr, color=PAL["violet"], lw=0.8, label="AlphaMissense, mean of all changes")
ax_c.plot(x, pl, color=PAL["dusty"], lw=0.8, label="AlphaFold confidence (pLDDT / 100)")
ax_c.axvline(SITE, color=PAL["magenta"], lw=0.8, ls=(0, (2, 1.5)))
for p0 in plp.pos:
    ax_c.plot([p0, p0], [1.03, 1.11], color=PAL["magenta"] if p0 == SITE else PAL["ink"], lw=0.7, clip_on=False)
ax_c.set_xlim(1, N["protein"]["length"])
ax_c.set_ylim(0, 1.0)
ax_c.set_xlabel("RP1 residue")
ax_c.set_ylabel("Score (15-residue mean)")
ax_c.legend(loc="upper right", fontsize=5.6, bbox_to_anchor=(1.0, 0.98))
panel_letter(fig, ax_c, "C", dx_mm=-9, dy_mm=3.5)

# ---- D: AlphaMissense of R793G against disease-causing missense and other changes at 793
ax_d = mm_axes(fig, 135, 9, 34, 31)
style_axes(ax_d)
key = {(r.pos, r.alt) for r in plp.itertuples()}
three = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
         "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
plp_v = [f"{three[r.ref]}{r.pos}{three[r.alt]}" for r in plp.itertuples() if r.pos != SITE]
s_plp = am.set_index("protein_variant").am_pathogenicity.reindex(plp_v).values
s_site = am[(am.pos == SITE) & (am.protein_variant != f"R{SITE}G")].am_pathogenicity.values
s_g = float(am.loc[am.protein_variant == f"R{SITE}G", "am_pathogenicity"].iloc[0])
rng = np.random.default_rng(7)
ax_d.scatter(rng.uniform(-0.15, 0.15, len(s_plp)), s_plp, s=7, color=PAL["ink2"], lw=0)
ax_d.scatter(1 + rng.uniform(-0.15, 0.15, len(s_site)), s_site, s=7, color=PAL["mid"], lw=0)
ax_d.scatter([1], [s_g], s=16, color=PAL["magenta"], lw=0)
ax_d.axhline(0.564, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)))
ax_d.axhline(0.34, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)))
ax_d.set_xticks([0, 1])
ax_d.set_xticklabels(["Other P/LP\nmissense", "Changes\nat 793"])
ax_d.set_xlim(-0.5, 1.5)
ax_d.set_ylim(0, 1)
ax_d.set_ylabel("AlphaMissense score")
panel_letter(fig, ax_d, "D", dx_mm=-9, dy_mm=3.5)

audit_text(fig)
FIGS.mkdir(exist_ok=True)
save(fig, str(FIGS / "fig1"))
SITE_FIGS.mkdir(parents=True, exist_ok=True)
shutil.copy(FIGS / "fig1.png", SITE_FIGS / "fig1.png")
print("fig1 written;", "groups:", [(g[0], g[1]) for g in gl], "AM P/LP:", np.round(s_plp, 3).tolist(),
      "AM 793 others max:", round(float(s_site.max()), 3))
