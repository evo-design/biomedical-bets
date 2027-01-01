"""Figures 1 and 2. Reads only results/ and numbers.json; writes figures/fig{1,2}.{pdf,png} and copies the PNGs to
site/assets/figures/adamts5-connective-tissue/."""
import csv
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
import figstyle as fs  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "adamts5-connective-tissue"
N = json.load(open(HERE / "numbers.json"))
GC, GT, FG, PU = (N[k] for k in ("gwas_catalog (01_gwas_catalog.py)", "gtex (02_gtex.py)", "finngen (03_finngen.py)",
                                 "panukb (04_panukb.py)"))
P = fs.PAL
CT, CT2, OA, OA2, PC = P["magenta"], P["blue"], P["ink2"], P["mid"], P["violet"]
# Literature value drawn as a reference mark: statins raised the odds of new-onset type 2 diabetes in randomised trials,
# OR 1.12 (95% CI 1.06-1.18), Swerdlow et al. 2015, Lancet (abstract). Listed in cited_numbers.tsv.
STATIN_TRIALS = (1.12, 1.06, 1.18)


def tsv(name):
    with open(RES / name) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def mm(fig, x, y, w, h):
    return fs.style_axes(fs.mm_axes(fig, x, y, w, h))


def letter(fig, x, y, s):
    W, H = fig.get_size_inches() / fs.MM
    fig.text(x / W, y / H, s, fontsize=9, fontweight="bold", color=fs.INK, ha="left", va="bottom")


def forest(ax, rows, xlim, ticks):
    """rows: list of dicts with y, or, lo, hi, color, marker, filled."""
    for r in rows:
        ax.plot([r["lo"], r["hi"]], [r["y"], r["y"]], color=r["color"], lw=0.8, zorder=2, solid_capstyle="butt")
        ax.scatter([r["or"]], [r["y"]], marker=r["marker"], s=r.get("s", 14), zorder=3,
                   facecolor=r["color"] if r.get("filled", True) else "white", edgecolor=r["color"], linewidth=0.7)
    ax.axvline(1, color=P["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_yticks([])


# ======================================================================================= Figure 1
fig = fs.new_figure(84)
W = fs.FULL_W_MM

# ---- A: schematic of the locus
ax = fs.mm_axes(fig, 4, 50, 62, 30)
ax.set_xlim(26.80, 27.31)
ax.set_ylim(-1.6, 1.25)
ax.axis("off")
ax.plot([26.80, 27.31], [0, 0], color=P["ink2"], lw=0.8, zorder=1)
g = GC["genes"]
for name, col in (("ADAMTS1", P["mid"]), ("ADAMTS5", CT2)):
    s, e = g[name]["start"] / 1e6, g[name]["end"] / 1e6
    ax.add_patch(Rectangle((s, -0.16), e - s, 0.32, facecolor=col, edgecolor="none", zorder=2))
    ax.text((s + e) / 2, 0.32, fs.gene(name), ha="center", va="bottom", fontsize=6)
    # minus-strand genes: transcription runs leftward
    ax.add_patch(FancyArrowPatch((e, -0.32), (s - 0.012, -0.32), arrowstyle="-|>", mutation_scale=4, lw=0.5,
                                 color=P["ink2"], zorder=2))
hap = sorted({v["pos"] / 1e6 for v in FG["per_snp"]["ABDOM_HERNIA"].values()})   # the six haplotype variants (Mb)
for h in hap:
    ax.plot([h, h], [-0.2, 0.2], color=CT, lw=0.6, zorder=3)
ax.text(np.mean(hap), 0.32, "haplotype", ha="center", va="bottom", fontsize=6)
e5 = g["ADAMTS5"]["end"] / 1e6
ax.annotate("", xy=(e5, -0.62), xytext=(hap[0], -0.62),
            arrowprops=dict(arrowstyle="<->", lw=0.5, color=P["ink2"], shrinkA=0, shrinkB=0))
ax.text((e5 + hap[0]) / 2, -0.7, f"{GC['hap_to_adamts5_tss_kb']:.0f} kb", ha="center", va="top", fontsize=6)
e1, s5 = g["ADAMTS1"]["end"] / 1e6, g["ADAMTS5"]["start"] / 1e6
ax.annotate("", xy=(e1, 0.86), xytext=(s5, 0.86),
            arrowprops=dict(arrowstyle="<->", lw=0.5, color=P["ink2"], shrinkA=0, shrinkB=0))
ax.text((e1 + s5) / 2, 0.92, f"{GC['adamts1_adamts5_gap_kb']:.0f} kb", ha="center", va="bottom", fontsize=6)
ax.text(26.80, -1.25, "G allele: less " + fs.gene("ADAMTS5") + " in ovary and testis,\nmore prolapse and hernia",
        ha="left", va="center", fontsize=6, linespacing=1.15)
letter(fig, 2, 77, "A")

# ---- B: forest plot, odds ratio per ADAMTS5-lowering allele
fa = {r["endpoint"]: r for r in tsv("finngen_assoc.tsv")}
ua = {r["pheno"].split("-")[1]: r for r in tsv("panukb_assoc.tsv")}
MK = {"meta": "D", "fg": "o", "ukb": "s"}
rows, labels, y = [], [], 0.0


def add(label, est, lo, hi, n, cohort, col):
    global y
    rows.append({"y": y, "or": est, "lo": lo, "hi": hi, "color": col, "marker": MK[cohort], "n": n,
                 "s": 11 if cohort == "meta" else 13})
    labels.append((y, label))
    y += 1


def gap(h=0.55):
    global y
    y += h


def fgrow(label, code, col=CT):
    r = fa[code]
    add(label, float(r["or_lowering"]), float(r["ci_lo"]), float(r["ci_hi"]), int(r["n_case"]), "fg", col)


def ukrow(label, code, col=CT):
    r = ua[code]
    add(label, float(r["or_lowering"]), float(r["ci_lo"]), float(r["ci_hi"]), int(r["n_case_EUR"]), "ukb", col)


pgl = GC["pujol_gualdo_ci_lowering"]
add("Pelvic organ prolapse", GC["pujol_gualdo_or_lowering"], pgl[0], pgl[1], GC["pujol_gualdo_cases_controls"][0], "meta", CT)
fgrow("Female genital prolapse", "N14_FEMGENPROL")
ukrow("Female genital prolapse", "N81")
gap()
fgrow("Abdominal wall hernia", "ABDOM_HERNIA")
fgrow("Umbilical hernia", "K11_UMBHER")
ukrow("Umbilical hernia", "K42")
fgrow("Ventral hernia", "K11_VENTHER")
ukrow("Ventral hernia", "K43")
fgrow("Inguinal hernia", "K11_HERING")
ukrow("Inguinal hernia", "K40")
fgrow("Diaphragmatic hernia", "K11_DIAHER", OA)
gap()
rml = GC["riesmeijer_ci_lowering"]
add("Dupuytren's disease", GC["riesmeijer_or_lowering"], rml[0], rml[1], GC["riesmeijer_initial_numbers"][0], "meta", CT)
fgrow("Dupuytren's contracture", "M13_DUPUTRYEN")
ukrow("Dupuytren's contracture", "728.71")
gap()
fgrow("Osteoarthritis, any", "M13_ARTHROSIS", OA)
fgrow("Knee osteoarthritis", "M13_ARTHROSIS_KNEE", OA)
fgrow("Hip osteoarthritis", "M13_ARTHTROSIS_COX", OA)
ukrow("Osteoarthritis, any", "740", OA)
ymax = y - 1

ax = mm(fig, 106, 9, 44, 70)
forest(ax, rows, (0.93, 1.19), [0.95, 1.0, 1.05, 1.1, 1.15])
ax.set_ylim(ymax + 0.7, -0.7)
ax.set_xlabel(f"Odds ratio per {fs.gene('ADAMTS5')}-lowering allele")
for yy, lab in labels:
    ax.text(-0.03, yy, lab, ha="right", va="center", fontsize=6, transform=ax.get_yaxis_transform())
for r in rows:
    ax.text(1.03, r["y"], f"{r['n']:,}", ha="left", va="center", fontsize=6, transform=ax.get_yaxis_transform())
ax.text(1.03, -1.25, "Cases", ha="left", va="center", fontsize=6, transform=ax.get_yaxis_transform())
h = [Line2D([], [], marker=MK[k], ls="", markerfacecolor=P["ink2"], markeredgecolor=P["ink2"], markersize=3.2, label=l)
     for k, l in (("meta", "Published meta-analysis"), ("fg", "FinnGen R12"), ("ukb", "UK Biobank"))]
ax.legend(handles=h, loc="lower right", bbox_to_anchor=(1.0, 0.0), fontsize=6, handletextpad=0.2, borderaxespad=0.1)
letter(fig, 71, 77, "B")

# ---- C: phenome-wide associations of rs235929 in FinnGen
ph = tsv("finngen_phewas.tsv")
rng = np.random.default_rng(7)
ax = mm(fig, 14, 9, 50, 33)
cats = sorted({int(r["category_index"]) for r in ph})
# connective-tissue endpoints: names mentioning hernia, prolapse, or Dupuytren's contracture, except diaphragmatic hernia
CT_NAME = re.compile(r"hernia|prolapse|dupuytren", re.I)
for r in ph:
    ci = int(r["category_index"])
    x = ci + rng.uniform(-0.38, 0.38)
    yv = -np.log10(float(r["p"]))
    code = r["phenocode"]
    is_ct = bool(CT_NAME.search(r["phenostring"])) and not re.search(r"diaphragm", r["phenostring"], re.I)
    col = CT if is_ct else (P["mid"] if ci % 2 else P["ink2"])
    ax.scatter([x], [yv], s=8 if is_ct else 4, color=col, lw=0, zorder=3 if is_ct else 2)
    if int(r["rank"]) <= 3:
        short = {"N14_FEMGENPROL": "Genital prolapse", "ABDOM_HERNIA": "Abdominal wall hernia",
                 "K11_UMBHER": "Umbilical hernia"}[code]
        off = {"N14_FEMGENPROL": (4, 0), "ABDOM_HERNIA": (4, 0), "K11_UMBHER": (4, -7)}[code]
        ax.annotate(short, (x, yv), xytext=off, textcoords="offset points", fontsize=6,
                    ha="left" if off[0] > 0 else "right", va="center")
ax.axhline(-np.log10(5e-8), color=P["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
ax.set_xlim(min(cats) - 0.8, max(cats) + 0.8)
ax.set_ylim(1.2, 9.6)
ax.set_xticks([])
ax.set_xlabel(f"{FG['phewas_n_endpoints']:,} FinnGen endpoints, by disease chapter")
ax.set_ylabel("−log10 P, rs235929")
letter(fig, 2, 43, "C")

fs.audit_text(fig)
FIG.mkdir(exist_ok=True)
fs.save(fig, str(FIG / "fig1"))

# ======================================================================================= Figure 2
fig = fs.new_figure(62)

# ---- A: GTEx v8 eQTL effects of rs235929-C on ADAMTS5 and ADAMTS1 across tissues
gx = tsv("gtex_rs235929_by_tissue.tsv")
bonf = GT["rs235929_bonferroni_threshold"]
ax = mm(fig, 19, 11, 35, 44)
rng = np.random.default_rng(11)
for i, gene_ in enumerate(("ADAMTS5", "ADAMTS1")):
    rr = [r for r in gx if r["gene"] == gene_]
    for r in rr:
        sig = float(r["p"]) < bonf
        yy = i + rng.uniform(-0.22, 0.22)
        ax.scatter([float(r["nes_C_allele"])], [yy], s=12 if sig else 6, color=CT if sig else P["mid"], lw=0,
                   zorder=3 if sig else 2)
        if sig:
            ax.annotate(r["tissue"].capitalize(), (float(r["nes_C_allele"]), yy), xytext=(0, 5),
                        textcoords="offset points", fontsize=6, ha="center", va="bottom")
ax.axvline(0, color=P["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
ax.set_yticks([0, 1])
ax.set_yticklabels([fs.gene("ADAMTS5"), fs.gene("ADAMTS1")])
ax.set_ylim(1.5, -0.6)
ax.set_xlim(-0.32, 0.55)
ax.set_xlabel("eQTL effect of rs235929-C (NES)")
letter(fig, 3, 57, "A")

# ---- B: FinnGen regional associations within 1 Mb of ADAMTS5 (connective tissue upward, osteoarthritis downward)
reg = tsv("finngen_region.tsv")
pos = np.array([int(r["pos"]) for r in reg]) / 1e6
ax = mm(fig, 68, 21, 46, 36)
series = [("ABDOM_HERNIA", CT2, "Abdominal wall hernia", 1), ("N14_FEMGENPROL", CT, "Female genital prolapse", 1),
          ("M13_ARTHTROSIS_COX", OA2, "Hip osteoarthritis", -1), ("M13_ARTHROSIS_KNEE", OA, "Knee osteoarthritis", -1)]
for code, col, lab, sign in series:
    yv = np.array([float(r[f"mlogp_{code}"]) for r in reg])
    ax.scatter(pos, sign * yv, s=1.4, color=col, lw=0, rasterized=True)
gw = -np.log10(5e-8)
for sgn in (1, -1):
    ax.axhline(sgn * gw, color=P["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
ax.axhline(0, color=fs.INK, lw=0.5, zorder=1)
ax.set_xlim(GC["window"][0] / 1e6, GC["window"][1] / 1e6)
ax.set_ylim(-10.5, 10.5)
ax.set_yticks([-10, -5, 0, 5, 10])
ax.set_yticklabels(["10", "5", "0", "5", "10"])
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylabel("−log10 P")
hl = [Line2D([], [], marker="o", ls="", color=c, markersize=2.6, label=l) for _, c, l, _ in series]
top = ax.legend(handles=hl[:2], loc="upper left", fontsize=6, handletextpad=0.1, borderaxespad=0.1)
ax.add_artist(top)
ax.legend(handles=hl[2:], loc="lower left", fontsize=6, handletextpad=0.1, borderaxespad=0.1)
gax = fs.mm_axes(fig, 68, 10, 46, 10)
gax.set_xlim(GC["window"][0] / 1e6, GC["window"][1] / 1e6)
gax.set_ylim(-1, 1)
for sp in ("top", "right", "left"):
    gax.spines[sp].set_visible(False)
gax.set_yticks([])
# (gene, row, label side)
for name, yy, side in (("APP", 0.45, "right"), ("ADAMTS5", 0.45, "left"), ("CYYR1", -0.45, "left"),
                       ("ADAMTS1", -0.45, "right")):
    s0, e0 = g[name]["start"] / 1e6, g[name]["end"] / 1e6
    gax.add_patch(Rectangle((s0, yy - 0.2), e0 - s0, 0.4, facecolor=CT2 if name == "ADAMTS5" else P["mid"],
                            edgecolor="none"))
    gax.text(e0 + 0.02 if side == "right" else s0 - 0.02, yy, fs.gene(name), fontsize=6, va="center",
             ha="left" if side == "right" else "right")
gax.add_patch(Rectangle((hap[0], 0.25), hap[-1] - hap[0] + 0.004, 0.4, facecolor=CT, edgecolor="none"))
gax.text(hap[-1] + 0.03, 0.45, "haplotype", fontsize=6, va="center", ha="left")
gax.set_xlabel("Chromosome 21 position (Mb, GRCh38)")
gax.tick_params(axis="x", pad=1)
letter(fig, 56, 57, "B")

# ---- C: calibration against HMGCR, the statin target
hm_f, hm_u = FG["hmgcr_t2d"], PU["hmgcr_t2d"]
rows, labels, y = [], [], 0.0
for rs in ("rs12916", "rs17238484"):
    al = hm_f[rs]["ldl_lowering_allele"]
    for src, d, mk in (("FinnGen", hm_f, "o"), ("UK Biobank", hm_u, "s")):
        rows.append({"y": y, "or": d[rs]["or"], "lo": d[rs]["lo"], "hi": d[rs]["hi"], "color": PC, "marker": mk})
        labels.append((y, f"{rs}-{al}, {src}"))
        y += 1
rows.append({"y": y, "or": STATIN_TRIALS[0], "lo": STATIN_TRIALS[1], "hi": STATIN_TRIALS[2], "color": PC,
             "marker": "D", "filled": False, "s": 13})
labels.append((y, "Statin trials"))
y += 1.6
for code, lab in (("N14_FEMGENPROL", "Genital prolapse"), ("ABDOM_HERNIA", "Abdominal wall hernia")):
    r = FG["assoc"][code]
    rows.append({"y": y, "or": r["or"], "lo": r["lo"], "hi": r["hi"], "color": CT, "marker": "o"})
    labels.append((y, lab))
    y += 1
ax = mm(fig, 147, 11, 22, 44)
forest(ax, rows, (0.985, 1.22), [1.0, 1.1, 1.2])
ax.set_ylim(y - 0.4, -1.9)
for yy, lab in labels:
    ax.text(-0.04, yy, lab, ha="right", va="center", fontsize=6, transform=ax.get_yaxis_transform())
ax.text(-0.04, -1.25, fs.gene("HMGCR") + ", type 2 diabetes", ha="right", va="center", fontsize=6,
        transform=ax.get_yaxis_transform())
ax.text(-0.04, 5.0, fs.gene("ADAMTS5") + " rs235929-G", ha="right", va="center", fontsize=6,
        transform=ax.get_yaxis_transform())
ax.set_xlabel("Odds ratio")
letter(fig, 118, 57, "C")

fs.audit_text(fig)
fs.save(fig, str(FIG / "fig2"))

SITE.mkdir(parents=True, exist_ok=True)
for f in ("fig1.png", "fig2.png"):
    shutil.copyfile(FIG / f, SITE / f)
print("figures written")
