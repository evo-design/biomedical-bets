"""Figure 1: the three reagents printed under legacy names measure MFAP2, DLK1 and SIGLEC5.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CONFLICT, FIG, HERE, RES, SITE, read_tsv  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import NullLocator  # noqa: E402

num = json.load(open(HERE / "numbers.json"))
sweep = {r["SeqId"]: r for r in read_tsv(RES / "label_sweep.tsv")}
psweep = read_tsv(RES / "pqtl_sweep.tsv")
det = read_tsv(RES / "pqtl_conflicts.tsv")
olink = read_tsv(RES / "olink_line.tsv")
C_PR, C_ME = PAL["blue"], PAL["magenta"]
L_PR, L_ME = PAL["blue_light"], PAL["magenta_light"]
fig = new_figure(height_mm=124)

# ------------------------------------------------------------------ A: evidence grid
axA = mm_axes(fig, 15, 80, 86, 32)
axA.set_xlim(0, 8)
axA.set_ylim(0, 3)
axA.invert_yaxis()
axA.axis("off")
cols = ["Printed\nlabel", "Study\ntable", "Assay\nlist", "Menu\nv4.0", "Menu\nv4.1", "Menu\nv5.0", "Top\npQTL",
        "Olink\ncis lead"]
for j, c in enumerate(cols):
    axA.text(j + 0.5, -0.12, c, ha="center", va="bottom", fontsize=6)
olk = {(o["SeqId"], o["role"]): o for o in olink}
rs = {r["SeqId"]: r for r in psweep}
for i, (sid, printed, measured) in enumerate(CONFLICT):
    s = sweep[sid]
    menus = [s["menu_v4.0"], s["menu_v4.1"], s["menu_v5.0"]]
    o = olk[(sid, "measured")]
    olink_cell = (measured, L_ME) if o["distance_bp"] == "0" else ("no assay", PAL["faint"])
    r = rs[sid]   # strongest pQTL of the reagent: near the annotated gene, near the printed gene, or elsewhere
    if r["strongest_log10p"] == r["best_near_measured_log10p"]:
        top_cell = (r["measured_gene"], L_ME)
    elif r["strongest_log10p"] == r["best_near_printed_log10p"]:
        top_cell = (r["printed_gene"], L_PR)
    else:
        top_cell = ("elsewhere", PAL["faint"])
    cells = [(printed, L_PR), (s["D36_gene"], L_ME), (s["ST2_gene"], L_ME)] + \
            [((s["vendor_gene"], L_ME) if m == "1" else ("absent", PAL["faint"])) for m in menus] + \
            [top_cell, olink_cell]
    for j, (txt, col) in enumerate(cells):
        axA.add_patch(Rectangle((j + 0.04, i + 0.08), 0.92, 0.84, color=col, lw=0))
        axA.text(j + 0.5, i + 0.5, txt if txt in ("no assay", "absent", "elsewhere") else gene(txt), ha="center", va="center", fontsize=6)
    axA.text(-0.1, i + 0.5, sid.replace("_", "-"), ha="right", va="center", fontsize=6.5)
axA.text(-0.1, -0.12, "Reagent", ha="right", va="bottom", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-14, dy_mm=5)

# ------------------------------------------------------------------ B: calibration of the genetic line
axB = mm_axes(fig, 129, 80, 40, 32)
style_axes(axB)
rng = np.random.default_rng(1)
NONE = 3.0
agree = [float(x["best_near_printed_log10p"]) for x in psweep if x["class"] == "agree"]
conf_p = [float(x["best_near_printed_log10p"]) for x in psweep if x["class"] == "conflict"]
conf_m = [float(x["best_near_measured_log10p"]) for x in psweep if x["class"] == "conflict"]
xa = np.array([v if v > 0 else NONE for v in agree])
axB.scatter(xa, 2 + rng.uniform(-0.28, 0.28, len(xa)), s=3, color=PAL["mid"], lw=0, alpha=0.8)
axB.scatter([v if v > 0 else NONE for v in conf_p], [1, 1, 1] + rng.uniform(-0.12, 0.12, 3), s=14, color=C_PR, lw=0)
axB.scatter(conf_m, [0.1, -0.1, 0], s=14, color=C_ME, lw=0)
axB.set_xscale("log")
xmax = max(xa.max(), max(conf_m))
axB.set_xlim(2.2, xmax * 1.6)        # every reagent drawn (strongest agreeing reagent near 10,000)
ticks = [t for t in (10, 100, 1000, 10000) if t <= xmax * 1.6]
axB.set_xticks([NONE] + ticks)
axB.set_xticklabels(["none"] + [f"{t:,}" for t in ticks])
axB.axvline(5.5, color=PAL["light"], lw=0.6, zorder=0)
axB.set_yticks([0, 1, 2])
axB.set_yticklabels([f"{len(conf_m)} conflicting,\nannotated gene", f"{len(conf_p)} conflicting,\nprinted gene",
                     f"{len(agree)} agreeing,\nprinted gene"])
axB.set_ylim(-0.6, 2.5)
axB.set_xlabel("Strongest pQTL within 1 Mb (−log$_{10}$ P)")
axB.tick_params(axis="y", length=0)
axB.xaxis.set_minor_locator(NullLocator())
panel_letter(fig, axB, "B", dx_mm=-23, dy_mm=2)

# ------------------------------------------------------------------ C: genome positions of each reagent's pQTLs
CHR_LEN = {  # GRCh38 chromosome lengths (bp), for the concatenated x axis only
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555, "chr5": 181538259, "chr6": 170805979,
    "chr7": 159345973, "chr8": 145138636, "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345, "chr17": 83257441, "chr18": 80373285,
    "chr19": 58617616, "chr20": 64444167, "chr21": 46709983, "chr22": 50818468}
offset, acc = {}, 0
for c, L in CHR_LEN.items():
    offset[c] = acc
    acc += L
GEN = acc
for k, (sid, printed, measured) in enumerate(CONFLICT):
    ax = mm_axes(fig, 15, 50 - k * 17, 108, 11)
    style_axes(ax)
    for n, c in enumerate(CHR_LEN):
        if n % 2 == 0:
            ax.axvspan(offset[c] / 1e6, (offset[c] + CHR_LEN[c]) / 1e6, color=PAL["faint"], lw=0, zorder=0)
    pts = [d for d in det if d["SeqId"] == sid]
    xs = np.array([(offset[d["chr"]] + int(d["pos"])) / 1e6 for d in pts if d["chr"] in offset])
    ys = np.array([float(d["log10p"]) for d in pts if d["chr"] in offset])
    cis = np.array([d["cis_trans"] == "cis" for d in pts if d["chr"] in offset])
    ax.scatter(xs[~cis], ys[~cis], s=6, color=PAL["ink2"], lw=0, zorder=3)
    ax.scatter(xs[cis], ys[cis], s=10, color=C_ME, lw=0, zorder=3)
    r = rs[sid]
    for chr_, tss, col in ((r["printed_chr"], r["printed_TSS"], C_PR), (r["measured_chr"], r["measured_TSS"], C_ME)):
        xg = (offset[chr_] + int(tss)) / 1e6
        ax.scatter([xg], [1.6], marker="^", s=16, color=col, lw=0, zorder=4, clip_on=False)
    ax.set_yscale("log")
    ax.set_ylim(1.6, 6000)
    ax.set_yticks([10, 100, 1000])
    ax.set_yticklabels(["10", "100", "1,000"])
    ax.set_xlim(0, GEN / 1e6)
    ax.text(0, 6000 * 1.25, f"{sid.replace('_', '-')}: printed {gene(printed)}, annotated {gene(measured)}", ha="left", va="bottom", fontsize=6)
    ax.yaxis.set_minor_locator(NullLocator())
    if k < 2:
        ax.set_xticks([])
    else:
        mids = [(offset[c] + CHR_LEN[c] / 2) / 1e6 for c in CHR_LEN]
        ax.set_xticks([m for n, m in enumerate(mids) if n % 2 == 0 or n < 12 and n % 2 == 0])
        ax.set_xticklabels([c.replace("chr", "") for n, c in enumerate(CHR_LEN) if n % 2 == 0])
        ax.set_xlabel("Chromosome (GRCh38)")
    if k == 1:
        ax.set_ylabel("pQTL −log$_{10}$ P")
    if k == 0:
        panel_letter(fig, ax, "C", dx_mm=-14, dy_mm=5)

# ------------------------------------------------------------------ D: cross-platform check
axD = mm_axes(fig, 144, 13, 25, 43)
style_axes(axD)
order = []
for sid, printed, measured in CONFLICT:
    order += [(sid, measured, "measured"), (sid, printed, "printed")]
NONE_D = 20
for i, (sid, g, role) in enumerate(order):
    y = len(order) - 1 - i + (0 if role == "printed" else 0)
    r = rs[sid]
    soma = float(r["best_near_measured_log10p"] if role == "measured" else r["best_near_printed_log10p"])
    o = olk[(sid, role)]
    olv = float(o["olink_cis_log10p"])
    col = C_ME if role == "measured" else C_PR
    axD.scatter([soma if soma > 0 else NONE_D], [y + 0.12], s=16, marker="o", color=col, lw=0, zorder=3)
    if int(o["olink_rows"]) > 0:
        axD.scatter([olv if olv > 0 else NONE_D], [y - 0.12], s=16, marker="s", facecolor="white", edgecolor=col, lw=0.8, zorder=3)
    else:
        axD.text(NONE_D * 1.15, y - 0.12, "no Olink assay", fontsize=5.5, va="center", ha="left")
    if i % 2 == 1 and i < len(order) - 1:
        axD.axhline(y - 0.5, color=PAL["light"], lw=0.5)
axD.set_yticks(range(len(order)))
axD.set_yticklabels([gene(g) for _, g, _ in order][::-1])
axD.set_ylim(-0.6, len(order) - 0.4)
axD.set_xscale("log")
axD.set_xlim(14, 8000)
axD.set_xticks([NONE_D, 100, 1000])
axD.set_xticklabels(["none", "100", "1,000"])
axD.set_xlabel("Cis lead at gene (−log$_{10}$ P)")
axD.tick_params(axis="y", length=0)
axD.scatter([], [], s=14, marker="o", color=PAL["ink2"], lw=0, label="SomaScan reagent")
axD.scatter([], [], s=14, marker="s", facecolor="white", edgecolor=PAL["ink2"], lw=0.8, label="Olink assay")
axD.legend(loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=1, fontsize=5.5)
axD.xaxis.set_minor_locator(NullLocator())
panel_letter(fig, axD, "D", dx_mm=-15, dy_mm=9)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1")
