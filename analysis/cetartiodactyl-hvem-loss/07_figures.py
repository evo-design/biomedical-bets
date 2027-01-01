"""Figures 1 and 2.

Figure 1: TOGA calls of TNFRSF14 (HVEM) across mammals, the lesions of the main lineages on the human coding sequence,
the shared exon-3 frameshift, and the calls of HVEM's partners.
Figure 2: the direct reading of the locus in pig, cattle, and dolphin assemblies with human and horse as controls, and
pig spleen RNA-seq reads across the locus.

Reads only results/*.tsv (domain boundaries of human HVEM from results/hvem_domains.tsv) and numbers.json. Writes
figures/fig{1,2}.{pdf,png} and copies the PNGs to site/assets/figures/cetartiodactyl-hvem-loss/.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Rectangle, FancyBboxPatch

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
LOST, FS, STOPC, KEEP = PAL["magenta"], PAL["blue"], PAL["magenta"], PAL["blue_light"]
CATS = [("Intact", ("I", "PI"), PAL["blue_light"]), ("Uncertain loss", ("UL",), PAL["lavender"]),
        ("Lost", ("L",), PAL["magenta"]), ("Missing or other", ("M", "PM", "PG", "NA"), PAL["mid2"])]
GROUP_LABEL = {"Ruminantia": "Ruminants", "Suina": "Pigs, peccaries", "Tylopoda": "Camelids",
               "Whippomorpha": "Whales, hippos", "other": "Other mammals"}
GROUPS = ["Ruminantia", "Suina", "Tylopoda", "Whippomorpha", "other"]


def read(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


feat = {(r["type"], r["description"]): (int(r["start"]), int(r["end"])) for r in read("hvem_domains.tsv")}
LEN = N["locus"]["human_protein_aa"]
ex_rows = [r for r in read("locus_exons.tsv") if r["label"] == "human"]
EXLEN = [int(r["exon_nt"]) for r in ex_rows]
CODON_BOUNDS = []
acc = 0
for n in EXLEN:
    CODON_BOUNDS.append((acc / 3, (acc + n) / 3))
    acc += n

# =========================================================================================================== Figure 1
fig = new_figure(height_mm=100)

# ---------------------------------------------- A: human coding sequence, domains, and lesions of the main lineages
ax = mm_axes(fig, 4, 52, 100, 44)
ax.set_xlim(0, 100)
ax.set_ylim(0, 44)
ax.axis("off")
x0, w = 22.0, 74.0
u = w / (LEN + 1)


def cx(c):
    return x0 + (c - 0.5) * u


# exons
ye, he = 30.0, 4.0
for i, (a, b) in enumerate(CODON_BOUNDS):
    ax.add_patch(Rectangle((x0 + a * u, ye), (b - a) * u, he, fc=PAL["light"] if i % 2 == 0 else PAL["mid2"],
                           ec=INK, lw=0.4))
    ax.text(x0 + (a + b) / 2 * u, ye + he / 2, str(i + 1), ha="center", va="center", fontsize=5)
ax.text(x0 - 1.5, ye + he / 2, "Exons", ha="right", va="center", fontsize=5.5)
# domains
yd, hd = 36.5, 2.6
dom = [("Signal", feat[("Signal", "")], PAL["mid"]),
       ("CRD1", feat[("Repeat", "TNFR-Cys 1")], PAL["violet_mid"]),
       ("CRD2", feat[("Repeat", "TNFR-Cys 2")], PAL["violet_mid"]),
       ("CRD3", feat[("Repeat", "TNFR-Cys 3")], PAL["violet_mid"]),
       ("TM", feat[("Transmembrane", "Helical")], PAL["ink2"])]
ax.plot([x0, x0 + w], [yd + hd / 2] * 2, color=INK, lw=0.5)
for lab, (a, b), col in dom:
    ax.add_patch(Rectangle((cx(a) - u / 2, yd), (b - a + 1) * u, hd, fc=col, ec="none"))
    ax.text(cx((a + b) / 2), yd + hd + 0.8, lab, ha="center", va="bottom", fontsize=5)
ax.text(x0 - 1.5, yd + hd / 2, "Protein", ha="right", va="center", fontsize=5.5)
for tick in (1, 100, 200, LEN):
    ax.plot([cx(tick)] * 2, [ye, ye - 0.9], color=INK, lw=0.4)
    ax.text(cx(tick), ye - 1.3, f"{tick}", ha="center", va="top", fontsize=5)
ax.text(x0 + w / 2, ye - 4.6, "Human codon", ha="center", va="top", fontsize=5.5)

# lesion rows (TOGA, unmasked frameshifts and stops; deleted exons dotted)
ex = N["toga"]["examples"]
sf = N["toga"]["shared_fs"]
rows = [(f"Ruminants, whales ({sf['cetruminantia_with']})", [89], [], []),
        ("Pig", ex["susScr11"]["frameshift_codons"], ex["susScr11"]["stop_codons"], ex["susScr11"]["deleted_exons"]),
        ("Dromedary", ex["HLcamDro3A"]["frameshift_codons"], ex["HLcamDro3A"]["stop_codons"],
         ex["HLcamDro3A"]["deleted_exons"])]
for k, (lab, fss, sts, dels) in enumerate(rows):
    yy = 17.0 - k * 4.6
    for i, (a, b) in enumerate(CODON_BOUNDS):
        ls = (0, (1, 1.2)) if i + 1 in dels else "-"
        ax.plot([x0 + a * u, x0 + b * u], [yy, yy], color=PAL["ink2"] if i + 1 in dels else PAL["mid"],
                lw=0.6 if i + 1 in dels else 0.4, ls=ls, solid_capstyle="butt")
    ax.text(x0 - 1.5, yy, lab, ha="right", va="center", fontsize=5.5)
    for c in fss:
        ax.plot([cx(c)], [yy], marker="^", ms=3.4, color=FS, mec="none")
    for c in sts:
        ax.plot([cx(c)] * 2, [yy - 1.3, yy + 1.3], color=STOPC, lw=1.3, solid_capstyle="butt")
ax.plot([x0 + 0.5], [1.5], marker="^", ms=3.4, color=FS, mec="none")
ax.text(x0 + 1.8, 1.5, "Frameshift", ha="left", va="center", fontsize=5.5)
ax.plot([x0 + 17.0] * 2, [0.3, 2.7], color=STOPC, lw=1.3, solid_capstyle="butt")
ax.text(x0 + 18.2, 1.5, "Stop codon", ha="left", va="center", fontsize=5.5)
ax.plot([x0 + 34.0, x0 + 37.0], [1.5, 1.5], color=PAL["ink2"], lw=0.6, ls=(0, (1, 1.2)))
ax.text(x0 + 38.2, 1.5, "Deleted exon", ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-3.0)

# ---------------------------------------------- B: TOGA calls of TNFRSF14 by group
T = N["toga"]["TNFRSF14"]
ax = mm_axes(fig, 135, 58, 26, 28)
style_axes(ax)
for i, g in enumerate(GROUPS):
    d = T[g]
    left = 0.0
    for name, keys, col in CATS:
        v = sum(d[k] for k in keys) / d["n"]
        if v > 0:
            ax.barh(i, v, left=left, height=0.7, color=col, ec="none")
        left += v
    ax.text(1.04, i, f"{d['intact']}/{d['n']}", ha="left", va="center", fontsize=5.5)
ax.text(1.04, -0.95, "Intact", ha="left", va="center", fontsize=5.5)
ax.set_yticks(range(len(GROUPS)))
ax.set_yticklabels([GROUP_LABEL[g] for g in GROUPS])
ax.set_ylim(len(GROUPS) - 0.5, -0.6)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50", "100"])
ax.set_xlabel("Share of TOGA assemblies (%)")
panel_letter(fig, ax, "B", dx_mm=-28.0, dy_mm=7.0)

# ---------------------------------------------- C: the shared exon-3 frameshift
ax = mm_axes(fig, 28, 14, 34, 28)
style_axes(ax)
for i, g in enumerate(GROUPS):
    s = sf[g]
    v = s["with"] / s["projected"]
    ax.barh(i, v, height=0.7, color=FS if v > 0 else PAL["mid2"], ec="none")
    if v == 0:
        ax.plot([0.004], [i], marker="|", ms=4, color=PAL["mid"])
    ax.text(v + 0.03, i, f"{s['with']}/{s['projected']}", ha="left", va="center", fontsize=5.5)
ax.set_yticks(range(len(GROUPS)))
ax.set_yticklabels([GROUP_LABEL[g] for g in GROUPS])
ax.set_ylim(len(GROUPS) - 0.5, -0.6)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50", "100"])
ax.set_xlabel("Assemblies with the shared\ncodon-89 deletion (%)")
panel_letter(fig, ax, "C", dx_mm=-25.0, dy_mm=4.0)

# ---------------------------------------------- D: partners (grid of stacked bars)
genes = [("TNFRSF14", "HVEM"), ("BTLA", "BTLA"), ("CD160", "CD160"), ("TNFSF14", "LIGHT"), ("LTBR", "LTBR")]
ax = mm_axes(fig, 92, 14, 76, 28)
ax.set_xlim(-0.1, len(genes))
ax.set_ylim(len(GROUPS) - 0.4, -1.0)
ax.axis("off")
for j, (sym, prot) in enumerate(genes):
    ax.text(j + 0.45, -0.75, prot, ha="center", va="center", fontsize=5.5)
    for i, g in enumerate(GROUPS):
        d = N["toga"][sym][g]
        left = j
        for name, keys, col in CATS:
            v = sum(d[k] for k in keys) / d["n"] * 0.9
            if v > 0:
                ax.add_patch(Rectangle((left, i - 0.33), v, 0.66, fc=col, ec="none"))
            left += v
for i, g in enumerate(GROUPS):
    ax.text(-0.15, i, GROUP_LABEL[g], ha="right", va="center", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-1.0, dy_mm=1.0)
leg = mm_axes(fig, 92, 3, 76, 5)
leg.set_xlim(0, 76)
leg.set_ylim(0, 5)
leg.axis("off")
for k, (name, keys, col) in enumerate(CATS):
    xx = (2.0, 16.0, 37.0, 49.0)[k]
    leg.add_patch(Rectangle((xx, 1.4), 2.4, 2.2, fc=col, ec="none"))
    leg.text(xx + 3.4, 2.5, name, ha="left", va="center", fontsize=5.5)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))

# =========================================================================================================== Figure 2
loc = {r["label"]: r for r in read("locus.tsv")}
exs = read("locus_exons.tsv")
L = N["locus"]
order = [("human", "Human, GRCh38"), ("horse", "Horse, TB-T2T"), ("pig", "Pig, Sscrofa11.1"),
         ("pig_hxyl", "Pig, HxYL v2.0"), ("cattle", "Cattle, ARS-UCD2.0"), ("dolphin", "Dolphin, mTurTru1")]


def exon_color(x):
    """Color of a human exon in a window, shared by panels A to C: blue found, magenta found with a frameshift."""
    if x["found"] != "1":
        return PAL["faint"]
    return PAL["magenta"] if x["frameshifts"] not in ("", "0") else PAL["blue"]


fig = new_figure(height_mm=92)

# ---------------------------------------------- A: the locus between the flanking genes, drawn to scale
ax = mm_axes(fig, 30, 50, 66, 38)
ax.axis("off")
span = 0
geo = {}
for lab, _ in order:
    r = loc[lab]
    fl = {g: (int(r[f"{g}_start"]), int(r[f"{g}_end"])) for g in ("PANK4", "HES5", "PRXL2B", "MMEL1")}
    flip = fl["HES5"][0] > fl["PRXL2B"][0]      # orient every locus with HES5 on the left

    def tx(p, r=r, flip=flip):
        return (int(r["window_end"]) - p) if flip else (p - int(r["window_start"]))
    geo[lab] = (fl, tx)
xmin, xmax = -14000, 108000
ax.set_xlim(xmin, xmax)
ax.set_ylim(len(order) - 0.4, -0.9)
for i, (lab, name) in enumerate(order):
    r = loc[lab]
    fl, tx = geo[lab]
    wl = int(r["window_len"])
    ax.plot([tx(fl["HES5"][0] if tx(fl["HES5"][0]) < 0 else fl["HES5"][1]) - 4000, wl + 12000], [i, i], color=PAL["mid"], lw=0.5)
    for g, col in (("HES5", PAL["sage_light"]), ("PRXL2B", PAL["sage_light"])):
        a, b = sorted((tx(fl[g][0]), tx(fl[g][1])))
        ax.add_patch(Rectangle((a, i - 0.22), b - a, 0.44, fc=col, ec="none"))
    ax.add_patch(Rectangle((0, i - 0.3), wl, 0.6, fc="none", ec=PAL["mid"], lw=0.4, ls=(0, (2, 1.5))))
    for x in exs:
        if x["label"] == lab and x["found"] == "1":
            a, b = sorted((tx(int(x["start"])), tx(int(x["end"]))))
            ax.add_patch(Rectangle((a, i - 0.22), max(b - a, 500), 0.44, fc=exon_color(x), ec="none"))
    ax.text(xmin, i, name, ha="right", va="center", fontsize=5.5)
    ax.text(wl + 13000, i, f"{wl / 1000:.1f} kb, {int(r['window_N'])} N", ha="left", va="center", fontsize=5)
ax.text(-2500, -0.75, gene("HES5"), ha="center", va="center", fontsize=5.5)
ax.text(int(loc["human"]["window_len"]) + 2500, -0.75, gene("PRXL2B"), ha="center", va="center", fontsize=5.5)
ax.plot([88000, 98000], [len(order) - 1.0] * 2, color=INK, lw=0.6)
ax.text(93000, len(order) - 1.2, "10 kb", ha="center", va="bottom", fontsize=5)
panel_letter(fig, ax, "A", dx_mm=-27.0, dy_mm=0.0)

# ---------------------------------------------- B: exons found, frameshifts, protein alignment, whole genome
rows_b = [x for x in order if x[0] != "horse"]
ax = mm_axes(fig, 124, 50, 46, 34)
ax.set_xlim(-0.6, 13.6)
ax.set_ylim(len(order) - 0.4, -1.6)
ax.axis("off")
cell = dict(boxstyle="round,pad=0,rounding_size=0.08")
for i, (lab, name) in enumerate(order):
    mine = {int(x["exon"]): x for x in exs if x["label"] == lab}
    if lab != "horse":
        for e in range(1, 9):
            fc = exon_color(mine[e])
            ax.add_patch(FancyBboxPatch((e - 1 - 0.4, i - 0.36), 0.8, 0.72, fc=fc, ec=PAL["mid"] if fc == PAL["faint"] else "none",
                                        lw=0.3, **cell))
    else:
        ax.text(3.5, i, "second copy in window", ha="center", va="center", fontsize=5)
    d = L[lab]
    ax.text(9.6, i, f"{d['mp_qcov_pct']:.0f}", ha="center", va="center", fontsize=5.5)
    gh = N["genome"].get(lab)
    ax.text(12.6, i, f"{gh['n_intact']}" if gh else "n/a", ha="center", va="center", fontsize=5.5)
    ax.text(-0.75, i, name, ha="right", va="center", fontsize=5.5)
for e in range(1, 9):
    ax.text(e - 1, -0.75, str(e), ha="center", va="center", fontsize=5.5)
ax.text(3.5, -1.5, "Human coding exon", ha="center", va="center", fontsize=5.5)
ax.text(9.6, -1.5, "Aligned", ha="center", va="center", fontsize=5.5)
ax.text(9.6, -0.75, "(%)", ha="center", va="center", fontsize=5.5)
ax.text(12.6, -1.5, "Intact", ha="center", va="center", fontsize=5.5)
ax.text(12.6, -0.75, "copies", ha="center", va="center", fontsize=5.5)
for xx, (lab, fc) in zip((-0.4, 2.4, 8.6), (("Found", PAL["blue"]), ("Found, frameshift", PAL["magenta"]),
                                            ("Not found", PAL["faint"]))):
    ax.add_patch(FancyBboxPatch((xx, len(order) - 0.05), 0.55, 0.45, fc=fc, ec=PAL["mid"] if fc == PAL["faint"] else "none",
                                lw=0.3, clip_on=False, **cell))
    ax.text(xx + 0.75, len(order) + 0.18, lab, ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-26.0, dy_mm=3.5)

# ---------------------------------------------- C: pig spleen RNA-seq reads across the locus
cov = read("rna_coverage.tsv")
r = loc["pig"]
fl, tx = geo["pig"]
ax = mm_axes(fig, 30, 12, 140, 22)
style_axes(ax)
xs = [tx(int(c["bin_start"]) + 125) / 1000 for c in cov]
ys = [int(c["reads"]) for c in cov]
ax.bar(xs, ys, width=0.25, color=PAL["blue"], ec="none")
wl = int(r["window_len"]) / 1000
ax.axvspan(0, wl, color=PAL["faint"], zorder=0, lw=0)
ymax = max(ys)
step = 20 if ymax < 100 else 50
ax.set_ylim(0, ymax * 1.6)
ax.set_yticks(range(0, ymax + 1, step))
ax.set_ylabel("Reads per 250 bp")
lo = min(tx(int(r["locus_start"])), tx(int(r["locus_end"]))) / 1000
hi = max(tx(int(r["locus_start"])), tx(int(r["locus_end"]))) / 1000
ax.set_xlim(lo, hi)
ax.set_xlabel("Position relative to the end of " + gene("HES5") + " (kb)")
ytop = ymax * 1.3
for g in ("PANK4", "HES5", "PRXL2B", "MMEL1"):
    a, b = sorted((tx(fl[g][0]) / 1000, tx(fl[g][1]) / 1000))
    ax.plot([a, b], [ytop] * 2, color=PAL["sage"], lw=2.2, solid_capstyle="butt", clip_on=False)
    ax.text((a + b) / 2, ytop * 1.07, gene(g), ha="center", va="bottom", fontsize=5.5)
for x in exs:
    if x["label"] == "pig" and x["found"] == "1":
        a, b = sorted((tx(int(x["start"])) / 1000, tx(int(x["end"])) / 1000))
        ax.plot([a, max(b, a + 0.15)], [ytop] * 2, color=exon_color(x), lw=2.2, solid_capstyle="butt", clip_on=False)
ax.text(wl / 2, ytop * 1.07, "HVEM remnant", ha="center", va="bottom", fontsize=5.5)
win_reads = N["rna"]["window"]["reads"]
spl = N["rna"]["window_spliced"]["reads"]
ax.text(wl / 2, ymax * 0.3, f"{win_reads} reads, " + ("none spliced" if spl == 0 else f"{spl} spliced"),
        ha="center", va="center", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-27.0, dy_mm=5.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))

site = REPO / "site" / "assets" / "figures" / "cetartiodactyl-hvem-loss"
site.mkdir(parents=True, exist_ok=True)
for f in ("fig1", "fig2"):
    shutil.copyfile(HERE / "figures" / f"{f}.png", site / f"{f}.png")
