"""Figure 1: the PIGC haplotype moves GPI-anchored plasma proteins in both directions, shifts held-out GPI-anchored
proteins more than random proteins, and lowers PIGC RNA. Reads results/ only; writes figures/fig1.{pdf,png} and the
site copy."""
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site/assets/figures/pigc-gpi-proteins"
OTHER = ["RGMA", "RTN4R", "CTSE", "KEL"]
GPI_C, NON_C = PAL["magenta"], PAL["mid"]


def swarm_x(vals, center, width=0.38, bin_w=0.5, step=0.05):
    vals = np.asarray(vals, float)
    order = np.argsort(vals, kind="stable")
    xs = np.zeros(len(vals))
    bins = {}
    for i in order:
        b = int(np.floor(vals[i] / bin_w))
        k = bins.get(b, 0)
        bins[b] = k + 1
        off = ((k + 1) // 2) * (1 if k % 2 else -1) * step
        xs[i] = center + max(-width, min(width, off))
    return xs


fig = new_figure(height_mm=66)

# ---- A: signed z of the fine-mapped targets and the other catalog signals ---------------------------------------------
t = pd.read_csv(RES / "targets.tsv", sep="\t")
fm = t[t.fine_mapped].sort_values("z")
ot = t[t.protein.isin(OTHER)].set_index("protein").loc[OTHER].reset_index()
rows = list(fm.itertuples()) + [None] + list(ot.itertuples())
ax = mm_axes(fig, 16, 12, 44, 48)
style_axes(ax)
labels, ys = [], []
for k, r in enumerate(rows):
    y = len(rows) - 1 - k
    if r is None:
        continue
    ax.barh(y, r.z, height=0.65, color=GPI_C if r.gpi_any else NON_C, lw=0, zorder=3)
    labels.append(r.protein)
    ys.append(y)
ax.axvline(0, color=PAL["ink2"], lw=0.6, zorder=2)
ax.set_yticks(ys)
ax.set_yticklabels(labels, fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-30, 18)
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.set_xlabel("z, rs1063412-A")
ax.text(17, len(rows) - 1, "Fine-mapped", ha="right", va="center", fontsize=5.5)
ax.text(17, len(OTHER), "Other signals", ha="right", va="center", fontsize=5.5)
ax.barh([1.2], [3], left=[-29], height=0.5, color=GPI_C, lw=0)
ax.text(-25.5, 1.2, "GPI-anchored", va="center", fontsize=5.5)
ax.barh([0.2], [3], left=[-29], height=0.5, color=NON_C, lw=0)
ax.text(-25.5, 0.2, "Other", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-14)

# ---- B: held-out GPI-anchored proteins against random proteins --------------------------------------------------------
held = pd.read_csv(RES / "heldout_gpi.tsv", sep="\t")
ps = pd.read_csv(RES / "plasma_scan.tsv", sep="\t")
named = set(t.protein)
bg = ps[ps.background.astype(bool) & ~ps.protein.isin(named)]
ax = mm_axes(fig, 80, 12, 36, 48)
style_axes(ax)
for x, vals, c in [(0, held.z, GPI_C), (1, bg.z, NON_C)]:
    ax.scatter(swarm_x(vals, x, bin_w=0.35, step=0.035), vals, s=4, color=c, lw=0, alpha=0.85, zorder=3)
ax.axhline(0, color=PAL["mid2"], lw=0.6, zorder=1)
ax.set_xticks([0, 1])
ax.set_xticklabels([f"Other GPI-\nanchored ({len(held)})", f"Random\n({len(bg)})"], fontsize=6)
ax.set_xlim(-0.6, 1.6)
ax.set_ylabel("z, rs1063412-A")
for r in held[held.bonferroni].itertuples():   # proteins passing the Bonferroni threshold (04_plasma.py)
    ax.text(0.12, r.z, r.protein, va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-14)

# ---- C: PIGC expression credible sets by quantification level (gene, exon, transcript) ------------------------------
q = pd.read_csv(RES / "ot_qtl_rs1063412.tsv", sep="\t")
ex = q[(q.gene == "PIGC") & (q.studyType == "eqtl")].copy()
ex["level"] = ex.studyId.str.extract(r"_(ge|exon|tx)_", expand=False)
if ex.level.isna().any():
    raise SystemExit("PIGC expression set of unknown level")
ax = mm_axes(fig, 136, 12, 30, 48)
style_axes(ax)
levels = [("ge", "Gene"), ("exon", "Exon"), ("tx", "Transcript")]
for i, (lv, _) in enumerate(levels):
    b = ex[ex.level == lv].beta_rs1063412_A
    ax.scatter(swarm_x(b, i, width=0.36, bin_w=0.04, step=0.09), b, s=5, color=PAL["blue"], lw=0, alpha=0.9, zorder=3)
ax.axhline(0, color=PAL["mid2"], lw=0.6, zorder=1)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(-1.0, 0.25)
ax.set_xticks(range(len(levels)))
ax.set_xticklabels([f"{lab}\n({int((ex.level == lv).sum())})" for lv, lab in levels], fontsize=5.5)
ax.set_xlabel(f"{gene('PIGC')} expression sets", fontsize=6)
ax.set_ylabel("Beta, rs1063412-A")
panel_letter(fig, ax, "C", dx_mm=-14)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
