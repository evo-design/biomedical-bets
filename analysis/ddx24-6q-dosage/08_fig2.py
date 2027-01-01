"""Step 8: Figure 2, cell lines, copy number, DDX24 specificity, and protein coupling (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

from common import A, ARM, CANDIDATES, FIG, SITE, read_tsv

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((A / "numbers.json").read_text())
L = N["lines"]
fig = new_figure(112)
TOP, BOT, H = 64.0, 10.0, 40.0
rng = np.random.default_rng(0)

# ------------------------------------------------------------------ A: arm scores in cell lines, RNA and copy number
ax = mm_axes(fig, 14, TOP, 70, H)
style_axes(ax)
la = read_tsv("arm_scores_lines.tsv")
sets = [("CCLE", "rna", "CCLE\nRNA"), ("ProCan", "rna", "ProCan\nRNA"),
        ("CCLE", "cn_mean", "CCLE\ncopy number"), ("ProCan", "cn_mean", "ProCan\ncopy number")]
for i, (panel, score, _) in enumerate(sets):
    q = la[(la.panel == panel) & (la.score == score)]
    o = q[q.arm != ARM]
    ax.scatter(i + rng.uniform(-0.22, 0.22, len(o)), o.rho, s=4, color=PAL["mid"], lw=0)
    ax.scatter([i], q[q.arm == ARM].rho, s=14, color=PAL["magenta"], lw=0, zorder=3)
    ax.text(i + 0.12, float(q[q.arm == ARM].rho.iloc[0]), "6q", fontsize=5.5, va="center")
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s[2] for s in sets], fontsize=5.5)
ax.set_xlim(-0.5, len(sets) - 0.5)
ax.set_ylim(-0.42, 0.25)
ax.set_ylabel("Partial correlation of arm\ndosage with DDX24 protein")
panel_letter(fig, ax, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: 6q copy number before and after TSPYL1 and HDAC2 RNA
ax = mm_axes(fig, 104, TOP, 34, H)
style_axes(ax)
xs = np.arange(2)
w = 0.36
b1 = [L[p]["cn_mean"]["rho_6q"] for p in ["CCLE", "ProCan"]]
b2 = [L[p]["cn_mean_adj_candidates"] for p in ["CCLE", "ProCan"]]
ax.bar(xs - w / 2, b1, w, color=PAL["dusty"], lw=0, label="Without " + gene("TSPYL1") + " and " + gene("HDAC2") + " RNA")
ax.bar(xs + w / 2, b2, w, color=PAL["blue_light"], lw=0,
       label="Given " + gene("TSPYL1") + " and " + gene("HDAC2") + " RNA")
ax.axhline(0, color=PAL["ink"], lw=0.5)
ax.set_xticks(xs)
ax.set_xticklabels(["CCLE", "ProCan"])
ax.set_ylim(-0.32, 0.08)
ax.set_ylabel("Partial correlation of 6q\ncopy number with DDX24 protein")
ax.legend(loc="lower right", bbox_to_anchor=(1.25, 0.0), fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-13)

# ------------------------------------------------------------------ C: DDX24's rank among proteins for the 6q score
ax = mm_axes(fig, 14, BOT, 84, H)
style_axes(ax)
st = N["specificity_tumors"]
rows = sorted(st.items(), key=lambda kv: kv[1]["rank"] / kv[1]["proteins"])
rows += [(p, L[p]["specificity"]) for p in ["CCLE", "ProCan"]]
pct = [100 * max(v["rank"], 1) / v["proteins"] for _, v in rows]
cols = [PAL["magenta"] if k in st else PAL["violet_mid"] for k, _ in rows]
for i, (v, c) in enumerate(zip(pct, cols)):
    ax.plot([i, i], [100, v], color=PAL["light"], lw=1.2, zorder=1)
ax.scatter(range(len(rows)), pct, s=16, color=cols, lw=0, zorder=3)
ax.set_yscale("log")
ax.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.text(8.5, 0.85, "Top 1%", ha="center", va="bottom", fontsize=5.5)
ax.set_xticks(range(len(rows)))
ax.set_xticklabels([k for k, _ in rows], rotation=90, fontsize=5.5)
ax.set_xlim(-0.6, len(rows) - 0.4)
ax.set_ylim(100, 0.005)
ax.set_yticks([0.01, 0.1, 1, 10, 100])
ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
ax.set_ylabel("DDX24 rank among\nproteins (percentile)")
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: protein coupling with TSPYL1 and HDAC2
ax = mm_axes(fig, 118, BOT, 50, H)
style_axes(ax)
tp = read_tsv("tumor_pair_models.tsv").dropna(subset=["rho"])
for j, cand in enumerate(CANDIDATES):
    v = tp[tp.model == f"PP_{cand}_both_RNAs"].rho.values
    ax.scatter(j + rng.uniform(-0.15, 0.15, len(v)), v, s=8, color=PAL["magenta"], lw=0, label="Tumor types" if j == 0 else None)
    lv = [L[p][f"pp_{cand}"] for p in ["CCLE", "ProCan"]]
    ax.scatter([j + 0.32, j + 0.32], lv, s=10, marker="D", color=PAL["violet_mid"], lw=0,
               label="Cell-line panels" if j == 0 else None)
    ax.plot([j - 0.22, j + 0.22], [np.median(v)] * 2, color=PAL["ink"], lw=0.8)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xticks(range(len(CANDIDATES)))
ax.set_xticklabels([c + " protein" for c in CANDIDATES])
ax.set_xlim(-0.5, len(CANDIDATES) - 0.3)
ax.set_ylim(-0.3, 0.5)
ax.set_ylabel("Partial correlation with\nDDX24 protein, given both RNAs")
ax.legend(loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-13)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
