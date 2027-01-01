"""Figure 1: the upstream in-frame donor carries most EBF3 exon 8 splicing in adult and prenatal tissues."""
import csv
import json
import shutil

import numpy as np
from matplotlib.patches import Rectangle, FancyArrowPatch

from common import HERE, RES, FIG, SITE, MIN_READS, HDBR_NON_CNS
from figstyle import new_figure, mm_axes, style_axes, panel_letter, save, audit_text, PAL, INK, gene

N = json.load(open(HERE / "numbers.json"))


def tsv(name):
    with open(RES / name) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def shares(rows, pre="", kind="alt"):
    out = []
    for r in rows:
        m, a, l = int(r[pre + "main"]), int(r[pre + "alt"]), int(r[pre + "local"])
        if l >= MIN_READS:
            if kind == "main_local":
                out.append(m / l)
            elif m + a:
                out.append(a / (m + a) if kind == "alt" else m / (m + a))
    return np.array(out)


g = tsv("gtex_units.tsv")
gt_ebf3 = shares([r for r in g if r["locus"] == "EBF3"])
gt_wt1 = shares([r for r in g if r["locus"] == "WT1"], kind="main_plus")
gt_e7 = shares([r for r in g if r["locus"] == "EBF3_e7ctrl"], kind="main_local")
sra = shares(tsv("sra_runs.tsv"), pre="EBF3_")
h = [r for r in tsv("hdbr_units.tsv") if r["part"] not in HDBR_NON_CNS]   # prenatal central nervous system only

fig = new_figure(height_mm=110)

# ---------- A: schematic ----------
ax = mm_axes(fig, 6, 68, 76, 36)
ax.set_xlim(0, 100)
ax.set_ylim(0, 60)
ax.axis("off")
y0, hgt = 22, 9
ax.add_patch(Rectangle((6, y0), 30, hgt, fc=PAL["blue_light"], ec=INK, lw=0.5))       # exon 8, shared part
ax.add_patch(Rectangle((36, y0), 8, hgt, fc=PAL["magenta_light"], ec=INK, lw=0.5))    # last 27 nt of exon 8
ax.add_patch(Rectangle((80, y0), 16, hgt, fc=PAL["blue_light"], ec=INK, lw=0.5))      # exon 9
ax.plot([44, 80], [y0 + hgt / 2] * 2, color=INK, lw=0.5)
ax.text(21, y0 + hgt / 2, "exon 8", ha="center", va="center", fontsize=6)
ax.text(88, y0 + hgt / 2, "exon 9", ha="center", va="center", fontsize=6)
# junctions
ax.add_patch(FancyArrowPatch((36, y0 + hgt), (80, y0 + hgt), connectionstyle="arc3,rad=-0.45",
                             arrowstyle="-", lw=2.2, color=PAL["blue"]))
ax.add_patch(FancyArrowPatch((44, y0), (80, y0), connectionstyle="arc3,rad=0.45",
                             arrowstyle="-", lw=0.8, color=PAL["magenta"]))
ax.text(58, 51, f"upstream donor, {N['gtex_ebf3']['pooled_pct']:.0f}% of GTEx reads", ha="center", va="bottom",
        fontsize=6)
ax.text(62, 2.5, f"MANE donor (c.781), {100 - N['gtex_ebf3']['pooled_pct']:.0f}%", ha="center", va="bottom",
        fontsize=6)
# variant
ax.plot([45.6], [y0 + hgt / 2 + 2.0], marker="v", ms=3.5, color=INK)
ax.text(47.2, y0 + hgt / 2 + 1.2, "c.781+1", ha="left", va="bottom", fontsize=6)
ax.annotate("", xy=(36, y0 - 4.5), xytext=(44, y0 - 4.5), arrowprops=dict(arrowstyle="<->", lw=0.5, color=INK,
                                                                           shrinkA=0, shrinkB=0))
ax.text(40, y0 - 6.5, "27 nt,\nresidues 252-260", ha="center", va="top", fontsize=6, linespacing=1.0)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-2)

# ---------- B: GTEx units ----------
bins = np.linspace(0, 1, 41)
ax = mm_axes(fig, 95, 72, 31, 28)
style_axes(ax)
ax.hist(gt_ebf3, bins=bins, color=PAL["blue"], lw=0)
ax.axvline(0.5, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_xlim(0, 1)
ax.set_xlabel("Upstream donor share")
ax.set_ylabel("GTEx donor-tissue samples")
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------- C: all SRA runs ----------
ax = mm_axes(fig, 137, 72, 31, 28)
style_axes(ax)
ax.hist(sra, bins=bins, color=PAL["dusty"], lw=0)
ax.axvline(0.5, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_xlim(0, 1)
ax.set_xlabel("Upstream donor share")
ax.set_ylabel("Sequencing runs")
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------- D: medians by tissue (GTEx adult) and by part (HDBR prenatal) ----------
tm = tsv("gtex_tissue_medians.tsv")
labels, med, q1, q3, col = [], [], [], [], []
for r in tm:
    labels.append(r["tissue"].replace("Cells - ", "").replace(" - ", ", ").replace("Brain, ", "Brain, ")
                  .replace("(cervical c-1)", "(cervical)").replace("Cultured fibroblasts", "Fibroblasts (cultured)"))
    med.append(float(r["median"]))
    q1.append(float(r["q1"]))
    q3.append(float(r["q3"]))
    col.append(PAL["blue"])
for part, d in sorted(N["hdbr_parts"].items(), key=lambda kv: kv[1]["median"]):
    labels.append(f"Prenatal {part}")
    med.append(d["median"])
    q1.append(d["q1"])
    q3.append(d["q3"])
    col.append(PAL["violet"])
ax = mm_axes(fig, 47, 9, 34, 52)
style_axes(ax)
yy = np.arange(len(labels))
ax.hlines(yy, q1, q3, color=col, lw=1.0)
ax.scatter(med, yy, s=7, color=col, zorder=3, lw=0)
ax.axvline(0.5, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_yticks(yy)
ax.set_yticklabels(labels, fontsize=5.5)
ax.set_ylim(-0.7, len(labels) - 0.3)
ax.set_xlim(0.4, 1.0)
ax.set_xlabel("Median upstream donor share")
ax.tick_params(axis="y", length=0, pad=1)
panel_letter(fig, ax, "D", dx_mm=-41)

# ---------- E: HDBR prenatal units by stage ----------
def stage_bin(s):
    if s.startswith("Carnegie Stage") or s == "Late 8 post conception weeks":
        return 0
    if not s.endswith("post conception weeks"):
        return None
    w = int(s.split()[0])
    return 1 if w <= 12 else (2 if w <= 16 else 3)


ax = mm_axes(fig, 95, 15, 31, 43)
style_axes(ax)
rng = np.random.default_rng(1)
names = ["up to 8", "9-12", "13-16"]
for k in range(3):
    v = shares([r for r in h if stage_bin(r["stage"]) == k], pre="EBF3_")
    ax.scatter(k + rng.uniform(-0.28, 0.28, len(v)), v, s=2.5, color=PAL["violet"], lw=0, alpha=0.8)
    ax.hlines(np.median(v), k - 0.36, k + 0.36, color=INK, lw=0.8)
ax.axhline(0.5, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_xticks(range(3))
ax.set_xticklabels(names)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(0.4, 1.0)
ax.set_xlabel("Post-conception weeks")
ax.set_ylabel("Upstream donor share")
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------- F: controls in GTEx ----------
ax = mm_axes(fig, 137, 15, 31, 43)
style_axes(ax)
sets = [(gt_e7, "EBF3 exon 7\nmain donor", PAL["sage"]), (gt_wt1, "WT1 +KTS\ndonor", PAL["peach"]),
        (gt_ebf3, "EBF3 exon 8\nupstream donor", PAL["blue"])]
for k, (v, lab, c) in enumerate(sets):
    ax.scatter(k + rng.uniform(-0.3, 0.3, len(v)), v, s=1.2, color=c, lw=0, alpha=0.5, rasterized=True)
    ax.hlines(np.median(v), k - 0.38, k + 0.38, color=INK, lw=0.8)
ax.set_xticks(range(3))
ax.set_xticklabels([f"{gene('EBF3')}\nexon 7", f"{gene('WT1')}\n+KTS", f"{gene('EBF3')}\nupstream"], fontsize=6)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(0, 1.03)
ax.set_ylabel("Share of local reads")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
