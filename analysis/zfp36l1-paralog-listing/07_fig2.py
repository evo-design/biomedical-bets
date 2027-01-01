"""Figure 2: ZFP36L1 and ZFP36L2 RNA in human oocytes, early embryos, and ovarian cells."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from common import HERE, RES, FIG, SITE  # noqa: E402

n = json.load(open(HERE / "numbers.json"))
L1C, L2C = PAL["magenta"], PAL["blue"]
st = ["primordial", "primary", "secondary", "antral", "preovulatory"]
stlab = ["Primordial", "Primary", "Secondary", "Antral", "Pre-\novulatory"]
S = pd.read_csv(RES / "expr_gse107746_stage.tsv", sep="\t")
C = pd.read_csv(RES / "expr_gse107746_cells.tsv", sep="\t")
P95 = pd.read_csv(RES / "expr_gse95477_samples.tsv", sep="\t")
E36 = pd.read_csv(RES / "expr_gse36552_stage.tsv", sep="\t")
H = pd.read_csv(RES / "expr_hpa.tsv", sep="\t", index_col=0)
OFF = 0.01  # added before log scaling so that zeros can be drawn

fig = new_figure(height_mm=58)
W = [28, 24, 16, 28, 18]
x0 = [11, 50, 85, 112, 151]
y0, hgt = 15, 38

# ---------- A: oocyte stage means, GSE107746
ax = mm_axes(fig, x0[0], y0, W[0], hgt)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-9)
for gname, col in (("ZFP36L1", L1C), ("ZFP36L2", L2C)):
    q = S[(S.gene == gname) & (S.celltype == "oocyte") & (S.stage != "all")].set_index("stage").loc[st]
    ax.plot(range(5), q.mean_fpkm + OFF, "-o", color=col, ms=2.5, lw=0.9, label=gene(gname))
    g = S[(S.gene == gname) & (S.celltype == "granulosa") & (S.stage != "all")].set_index("stage").loc[st]
    ax.plot(range(5), g.mean_fpkm + OFF, "--", color=col, lw=0.7, alpha=0.8)
ax.set_yscale("log")
ax.set_ylim(0.02, 100)
ax.set_xticks(range(5))
ax.set_xticklabels(stlab, rotation=90)
ax.set_ylabel("Mean FPKM + 0.01")
ax.plot([], [], "--", color=PAL["ink2"], lw=0.7, label="Granulosa cells")
ax.legend(loc="lower left", fontsize=6, handlelength=1.6)

# ---------- B: single oocytes, GSE107746
ax = mm_axes(fig, x0[1], y0, W[1], hgt)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-9)
oc = C[C.celltype == "oocyte"]
rng = np.random.default_rng(1)
for j, (gname, col) in enumerate((("ZFP36L1", L1C), ("ZFP36L2", L2C))):
    v = oc[gname].values + OFF
    ax.scatter(j + rng.uniform(-0.22, 0.22, len(v)), v, s=4, color=col, alpha=0.8, lw=0)
    ax.plot([j - 0.3, j + 0.3], [np.median(v)] * 2, color=INK, lw=0.8)
ax.axhline(5 + OFF, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yscale("log")
ax.set_ylim(0.007, 100)
ax.set_xlim(-0.6, 1.6)
ax.set_xticks([0, 1])
ax.set_xticklabels([gene("ZFP36L1"), gene("ZFP36L2")])
ax.set_ylabel("FPKM + 0.01")
for j, k in enumerate(("gse107746_l1_oocytes_ge5", "gse107746_l2_oocytes_ge5")):
    ax.text(j, 60, f"{n[k]}/{n['gse107746_n_oocytes']}", ha="center", fontsize=6, color=INK)

# ---------- C: GV and MII oocytes, GSE95477
ax = mm_axes(fig, x0[2], y0, W[2], hgt)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-9)
for r in P95.itertuples():
    ax.plot([0, 1], [r.ZFP36L1 + OFF, r.ZFP36L2 + OFF], color=PAL["mid"], lw=0.4, zorder=1)
ax.scatter(np.zeros(len(P95)), P95.ZFP36L1 + OFF, s=5, color=L1C, lw=0, zorder=2)
ax.scatter(np.ones(len(P95)), P95.ZFP36L2 + OFF, s=5, color=L2C, lw=0, zorder=2)
ax.set_yscale("log")
ax.set_ylim(0.007, 100)
ax.set_xlim(-0.5, 1.5)
ax.set_xticks([0, 1])
ax.set_xticklabels([gene("ZFP36L1"), gene("ZFP36L2")], rotation=90)
ax.set_ylabel("RPKM + 0.01")

# ---------- D: oocyte to blastocyst, GSE36552
ax = mm_axes(fig, x0[3], y0, W[3], hgt)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-9)
order = ["oocyte", "zygote", "2-cell", "4-cell", "8-cell", "morula", "blastocyst"]
olab = ["Oocyte", "Zygote", "2-cell", "4-cell", "8-cell", "Morula", "Blastocyst"]
for gname, col in (("ZFP36L1", L1C), ("ZFP36L2", L2C)):
    q = E36[E36.gene == gname].set_index("stage").loc[order]
    ax.plot(range(7), q.mean_rpkm + OFF, "-o", color=col, ms=2.5, lw=0.9)
ax.set_yscale("log")
ax.set_ylim(0.007, 100)
ax.set_xticks(range(7))
ax.set_xticklabels(olab, rotation=90)
ax.set_ylabel("Mean RPKM + 0.01")
ax.axvspan(3.5, 6.4, color=PAL["faint"], zorder=0, lw=0)
ax.text(5, 50, "embryo's own\ngenes active", fontsize=5.5, ha="center", va="top", color=INK)

# ---------- E: HPA single-cell types
ax = mm_axes(fig, x0[4], y0, W[4], hgt)
style_axes(ax)
panel_letter(fig, ax, "E", dx_mm=-9)
types = ["oocytes", "granulosa cells", "ovarian stromal cells"]
tlab = ["Oocytes", "Granulosa", "Stromal"]
for j, (gname, col) in enumerate((("ZFP36L1", L1C), ("ZFP36L2", L2C))):
    ax.bar(np.arange(3) + (j - 0.5) * 0.38, H.loc[gname, types].values, width=0.38, color=col)
ax.set_yscale("log")
ax.set_ylim(5, 1000)
ax.set_xticks(range(3))
ax.set_xticklabels(tlab, rotation=90)
ax.set_ylabel("nCPM")

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
