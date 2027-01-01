"""Figure 2: which alignment rows produce the negative 2023 scores. Reads results/ only; writes figures/fig2 and the site copy."""
import shutil, sys
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle, FancyArrowPatch
from common import HERE, RES, REPO, SLUG
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

ac = pd.read_csv(RES / "alignment_classes.tsv", sep="\t")
st = pd.read_csv(RES / "alignment_sites.tsv.gz", sep="\t")
cp = pd.read_csv(RES / "alignment_copies.tsv", sep="\t")
rg = pd.read_csv(RES / "regime_exons.tsv", sep="\t")
CC = {"A2": PAL["magenta"], "A1": PAL["violet_mid"], "D": PAL["sage"], "N": PAL["light"], "E": PAL["peach"]}
fig = new_figure(height_mm=100)

# A: schematic of the two exports at one primate genome with a second copy of the exon
ax = mm_axes(fig, 4, 56, 74, 38); ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")
def gene_row(y, lab, col, x0=30, x1=92, ex=(52, 64)):
    ax.plot([x0, x1], [y, y], color=PAL["ink"], lw=0.6)
    ax.add_patch(Rectangle((ex[0], y - 2.2), ex[1] - ex[0], 4.4, color=col, lw=0))
    ax.text(x0 - 2, y, lab, ha="right", va="center", fontsize=6)
gene_row(52, "Human exon", PAL["ink2"])
gene_row(38, "Primate ortholog", PAL["blue"])
gene_row(24, "Primate second copy", PAL["magenta"])
ax.text(30, 13.5, "Single-copy export picks one row per genome:", fontsize=6, va="center")
ax.add_patch(Rectangle((30, 3), 3.2, 3.2, color=PAL["magenta"], lw=0)); ax.text(34.5, 4.6, "2023: second copy (differs from human)", fontsize=6, va="center")
ax.add_patch(Rectangle((30, -4), 3.2, 3.2, color=PAL["blue"], lw=0, clip_on=False)); ax.text(34.5, -2.4, "2025: ortholog", fontsize=6, va="center")
panel_letter(fig, ax, "A", dx_mm=4, dy_mm=-1)

# B: classes of the sampled exons
ax = mm_axes(fig, 104, 56, 62, 28); style_axes(ax)
groups = [("regime_dup", "Regime, duplicated"), ("regime_single", "Regime, single-copy"), ("matched", "Matched"), ("fast_controls", "Fast exons")]
order = ["A2", "A1", "D", "E", "N"]
lab = {"A2": "copy replaced in 2025", "A1": "non-syntenic in both", "D": "divergence at ortholog", "E": "unexplained", "N": "no negative site"}
for i, (g, gl) in enumerate(groups):
    x = ac[ac.group == g]; left = 0
    for c in order:
        n = int((x.cls == c).sum())
        if n:
            ax.barh(i, n, left=left, color=CC[c], height=0.62, lw=0)
            left += n
ax.set_yticks(range(len(groups))); ax.set_yticklabels([l for _, l in groups]); ax.invert_yaxis()
ax.set_xlabel("Sampled exons"); ax.set_xlim(0, 30)
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=CC[c], lw=0, label=lab[c]) for c in ["A2", "A1", "D", "N"]], loc="lower left",
          bbox_to_anchor=(-0.02, 1.0), ncol=2, fontsize=5.5, columnspacing=1.0, handlelength=0.8, handletextpad=0.4)
panel_letter(fig, ax, "B", dx_mm=-27, dy_mm=9)

# C: primate rows differing from human at strongly negative sites, 2023 vs 2025 export (per exon medians)
ax = mm_axes(fig, 12, 10, 44, 34); style_axes(ax)
neg = st[(st.prim2023 <= -1) & st.group.str.startswith("regime")]
pe = neg.groupby("exon_id")[["mismatch23", "mismatch25"]].median().join(ac.set_index("exon_id").cls)
for c in ["D", "A1", "A2"]:
    s = pe[pe.cls == c]
    for _, r in s.iterrows():
        ax.plot([0, 1], [r.mismatch23, r.mismatch25], color=CC[c], lw=0.5, alpha=0.8)
ax.set_xticks([0, 1]); ax.set_xticklabels(["2023 export", "2025 export"]); ax.set_xlim(-0.25, 1.25)
ax.set_ylabel("Primate rows differing from human"); ax.set_ylim(0, None)
panel_letter(fig, ax, "C", dx_mm=-11)

# D: identity to human of replaced 2023 rows vs the 2025 rows of the same genomes (A2 exons)
ax = mm_axes(fig, 70, 10, 38, 34); style_axes(ax)
for _, r in cp.iterrows():
    ax.plot([0, 1], [100 * r.identity23, 100 * r.identity25], color=PAL["magenta"], lw=0.5, alpha=0.8)
ax.set_xticks([0, 1]); ax.set_xticklabels(["2023 rows", "2025 rows"]); ax.set_xlim(-0.25, 1.25)
ax.set_ylabel("Identity to human (%)")
panel_letter(fig, ax, "D", dx_mm=-11)

# E: corrected 2026 primate score of the sampled regime exons by class
ax = mm_axes(fig, 124, 10, 42, 34); style_axes(ax)
m = ac[ac.group.str.startswith("regime")].merge(rg[["exon_id", "prim2026_p12"]], on="exon_id")
rng = np.random.default_rng(0)
for i, c in enumerate(["A2", "A1", "D"]):
    v = m[m.cls == c].prim2026_p12.values
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), np.clip(v, -4, None), s=5, color=CC[c], lw=0)
ax.axhline(0.15, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xticks(range(3)); ax.set_xticklabels(["Copy\nreplaced", "Non-\nsyntenic", "Ortholog\ndivergence"])
ax.set_ylabel("Corrected primate phyloP, 2026"); ax.set_xlim(-0.6, 2.6)
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig2.png", site / "fig2.png")
print("11_fig2: written")
