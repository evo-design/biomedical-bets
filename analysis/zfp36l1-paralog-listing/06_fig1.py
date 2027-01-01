"""Figure 1: the record trail behind the GenCC ZFP36L1 listing, the independent resources, and the GenCC scan."""
import datetime
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from common import HERE, RES, FIG, SITE  # noqa: E402

n = json.load(open(HERE / "numbers.json"))
mat = pd.read_csv(RES / "resource_matrix.tsv", sep="\t")
L1C, L2C = PAL["magenta"], PAL["blue"]


def long_date(iso):
    d = datetime.date.fromisoformat(iso)
    return f"{d:%B} {d.day}, {d.year}"

fig = new_figure(height_mm=92)

# ---------- A: record trail schematic
ax = mm_axes(fig, 3, 4, 76, 80)
ax.set_xlim(0, 76)
ax.set_ylim(0, 80)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=1.0)


def box(x, y, w, h, fc, lines, ec=None):
    ax.add_patch(mpatches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec=ec or fc, lw=0.6))
    for i, (txt, size) in enumerate(lines):
        ax.text(x + 1.6, y + h - 2.6 - sum(l[1] * 0.5 for l in lines[:i]), txt, fontsize=size, va="top", ha="left", color=INK)


def arrow(y0, y1, x=10):
    ax.annotate("", xy=(x, y1), xytext=(x, y0), arrowprops=dict(arrowstyle="-|>", lw=0.7, color=PAL["ink2"], mutation_scale=7))


box(1, 64, 74, 14, PAL["blue_light"], [
    ("Cited papers (both on " + gene("ZFP36L2") + ")", 6.5),
    ("2012: mouse " + r"$\mathcal{Zfp36l2}$" + " mutant with early embryo arrest", 6),
    ("2022: two women with biallelic " + gene("ZFP36L2") + " variants and embryo arrest", 6)])
arrow(63.4, 58.6)
box(1, 41, 74, 17, PAL["magenta_light"], [
    ("PanelApp Australia record for " + gene("ZFP36L1") + " (Red, low evidence)", 6.5),
    ("Review of " + long_date(n["pa_l1_review_disease_date"]) + ", adding oocyte maturation defect 13:", 6),
    ("\u201cTwo women reported with bi-allelic variants in this gene ...", 6),
    ("One was homozygous for an in-frame 9bp deletion ...\u201d", 6)])
arrow(40.4, 35.6)
box(1, 24, 74, 11, PAL["magenta_light"], [
    ("GenCC: " + gene("ZFP36L1") + ", oocyte maturation defect 13, Limited", 6.5),
    (f"One of {n['gencc_panelapp_aus_rows_top_date']:,} PanelApp Australia records imported "
     + long_date(n["gencc_panelapp_aus_top_date"]), 6)])
arrow(23.4, 18.6)
box(1, 9, 74, 9, PAL["magenta_light"], [
    ("Displayed by the UCSC Genome Browser GenCC track", 6.5),
    ("Same class as " + gene("ZFP36L2") + ", the only other gene listed", 6)])
ax.text(1, 3.2, gene("ZFP36L2") + " was added to that panel (Green) on " + long_date(n["pa_l2_first_activity_mendeliome"]),
        fontsize=6, va="center", color=INK)

# ---------- B: gene names in the cited abstracts
axb = mm_axes(fig, 113, 66, 55, 16)
style_axes(axb)
panel_letter(fig, axb, "B", dx_mm=-24)
by = n["cited_l2_mentions_by_pmid"]
labels = ["Mouse study, 2012", "Patient report, 2022"]
vals2 = [by["22367205"], by["34611029"]]
vals1 = [n["cited_l1_mentions_by_pmid"]["22367205"], n["cited_l1_mentions_by_pmid"]["34611029"]]
ys = [1, 0]
axb.barh([y + 0.18 for y in ys], vals2, height=0.34, color=L2C, label=gene("ZFP36L2") + " or alias")
axb.barh([y - 0.18 for y in ys], vals1, height=0.34, color=L1C, label=gene("ZFP36L1") + " or alias")
for y, v in zip(ys, vals1):
    axb.plot([v], [y - 0.18], marker="|", ms=5, mew=1.2, color=L1C)
    axb.text(v + 0.25, y - 0.18, f"{v}", fontsize=6, va="center", color=INK)
axb.set_yticks(ys)
axb.set_yticklabels(labels)
axb.set_xlabel("Gene names in title and abstract")
axb.set_xlim(0, 1.1 * max(vals1 + vals2))
axb.set_ylim(-0.6, 1.9)
axb.legend(loc="upper right", ncol=2, fontsize=6, bbox_to_anchor=(1.02, 1.12), columnspacing=0.8)

# ---------- C: resources linking each gene to the disease
axc = mm_axes(fig, 113, 6, 17, 42)
panel_letter(fig, axc, "C", dx_mm=-30)
order = [("GenCC", "GenCC"), ("PanelApp Australia", "PanelApp Australia"), ("UCSC Genome Browser GenCC track", "UCSC GenCC track"),
         ("MedGen (OMIM)", "OMIM (via MedGen)"), ("HPO annotations", "HPO"), ("Orphanet", "Orphanet"), ("Monarch", "Monarch"),
         ("ClinGen gene validity", "ClinGen"), ("Genomics England PanelApp", "Genomics England PanelApp")]
for i, (res, lab) in enumerate(order):
    y = len(order) - 1 - i
    for j, gname in enumerate(["ZFP36L1", "ZFP36L2"]):
        m = mat[(mat.resource == res) & (mat.gene == gname)]
        if m.empty:
            axc.text(j, y, "n/a", fontsize=5.5, ha="center", va="center", color=INK)
            continue
        linked = bool(m.links_disease.iloc[0]) or bool(m.links_reproductive.iloc[0])
        col = L1C if gname == "ZFP36L1" else L2C
        axc.scatter([j], [y], s=26, marker="o", facecolor=col if linked else "white", edgecolor=col if linked else PAL["mid"], lw=0.7, zorder=3)
axc.set_xlim(-0.7, 1.7)
axc.set_ylim(-0.7, len(order) - 0.3)
axc.set_yticks(range(len(order)))
axc.set_yticklabels([lab for _, lab in order][::-1])
axc.set_xticks([0, 1])
axc.set_xticklabels([gene("ZFP36L1"), gene("ZFP36L2")], rotation=45, ha="left")
axc.xaxis.tick_top()
for s in ("top", "right", "bottom", "left"):
    axc.spines[s].set_visible(False)
axc.tick_params(length=0)
axc.axhline(len(order) - 3.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))

# ---------- D: the scan across GenCC
axd = mm_axes(fig, 149, 14, 20, 34)
style_axes(axd)
panel_letter(fig, axd, "D", dx_mm=-12)
steps = [n["scan_universe_rows"], n["scan_flagged_ta"], n["scan_sample_n"], n["scan_sample_labels"]["apparent misattribution"]]
labs = ["Scanned", "Flagged", "Read", "Wrong\ngene"]
axd.bar(range(4), steps, color=[PAL["mid"], PAL["violet_mid"], PAL["violet_mid"], L1C], width=0.7)
axd.set_yscale("log")
axd.set_ylim(0.7, 30000)
axd.set_xticks(range(4))
axd.set_xticklabels(labs, rotation=90, fontsize=6)
axd.set_ylabel("GenCC assertions")
for i, v in enumerate(steps):
    axd.text(i, v * 1.25, f"{v:,}", ha="center", va="bottom", fontsize=5.5, color=INK)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
