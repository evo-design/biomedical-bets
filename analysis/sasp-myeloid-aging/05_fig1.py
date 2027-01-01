"""Figure 1: age rises of the SenMayo senescence score in GTEx organs shrink after adjusting for myeloid content;
CDKN2A rises do not. Reads results/ only."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from common import PSEUDO, RESULTS, SENESCENCE, SLUG, T_RISE, TS_GENE_SHARE  # noqa: E402

res = pd.read_csv(RESULTS / "gtex_attenuation_per_tissue.tsv", sep="\t")
res = res[np.isclose(res.pseudocount, PSEUDO)]
ts = pd.read_csv(RESULTS / "ts_shares_by_tissue.tsv", sep="\t")
ts = ts[ts.summarized]   # solid organs with resolved immune labels
n_nonmyeloid = int((~pd.read_csv(TS_GENE_SHARE, sep="\t").myeloid_expressed.astype(bool)).sum())

fig = new_figure(height_mm=100)
rng = np.random.default_rng(0)
LO, HI = -50, 150

# ---------------- A: per-tissue myeloid attenuation of the age effect ----------------
rows = [("SenMayo", f"SenMayo score ({len(SENESCENCE)} genes)", PAL["blue"]),
        ("SenMayo_nonmyeloid", f"SenMayo without myeloid-expressed genes ({n_nonmyeloid})", PAL["blue"]),
        ("SenMayo_low_myeloid_corr", "SenMayo half least tied to myeloid score", PAL["blue"]),
        ("SenMayo_high_myeloid_corr", "SenMayo half most tied to myeloid score", PAL["blue"]),
        ("GLB1", gene("GLB1"), PAL["violet"]),
        ("CDKN1A", gene("CDKN1A"), PAL["magenta"]),
        ("CDKN2A", gene("CDKN2A"), PAL["magenta"]),
        ("LYZ", gene("LYZ") + " (macrophage control)", PAL["sage"]),
        ("MRC1", gene("MRC1") + " (macrophage control)", PAL["sage"]),
        ("MS4A7", gene("MS4A7") + " (macrophage control)", PAL["sage"]),
        ("ALB", gene("ALB") + " (negative control)", PAL["mid"])]
ax = mm_axes(fig, 52, 12, 64, 82)
style_axes(ax)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
for i, (m, label, col) in enumerate(rows):
    y = len(rows) - 1 - i
    g = res[(res.metric == m) & (res.t_base > T_RISE)]
    a = g.att_myeloid.to_numpy()
    clipped = np.clip(a, LO, HI)
    jit = rng.uniform(-0.22, 0.22, len(a))
    ax.scatter(clipped, y + jit, s=5, color=col, alpha=0.75, lw=0, zorder=2)
    ax.plot([np.median(a)] * 2, [y - 0.38, y + 0.38], color="#231f20", lw=1.0, zorder=3)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([lab for _, lab, _ in rows][::-1])
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.set_xlim(LO - 5, HI + 5)
ax.set_xticks([-50, 0, 50, 100, 150])
ax.set_xlabel("Age effect removed by myeloid adjustment (%)")
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "A", dx_mm=-50)

# ---------------- B: age t before and after adjustment, every tissue ----------------
ax = mm_axes(fig, 129, 59, 36, 35)
style_axes(ax)
# limits cover every plotted point (CDKN2A in tibial nerve reaches t = 15.3)
bt = res[res.metric.isin(["SenMayo", "CDKN2A"])][["t_base", "t_myeloid"]].to_numpy()
lim = (min(-4, np.floor(bt.min()) - 1), max(13, np.ceil(bt.max()) + 1))
ax.plot(lim, lim, color=PAL["mid"], lw=0.5, zorder=0)
ax.axhline(T_RISE, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(T_RISE, color=PAL["light"], lw=0.5, zorder=0)
for m, col in [("CDKN2A", PAL["magenta"]), ("SenMayo", PAL["blue"])]:
    g = res[res.metric == m]
    ax.scatter(g.t_base, g.t_myeloid, s=6, color=col, alpha=0.8, lw=0, zorder=2)
ax.set_xlim(*lim)
ax.set_ylim(*lim)
ticks = [v for v in range(0, int(lim[1]) + 1, 5)]
ax.set_xticks(ticks)
ax.set_yticks(ticks)
ax.set_xlabel("Age t, base model")
ax.set_ylabel("Age t, myeloid-adjusted")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=2.5, color=PAL["blue"], label="SenMayo score"),
                   Line2D([], [], marker="o", ls="", ms=2.5, color=PAL["magenta"], label=gene("CDKN2A"))],
          loc="upper left", frameon=False, handletextpad=0.1, borderaxespad=0.1, fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------- C: Tabula Sapiens, myeloid share of transcripts versus of cells ----------------
ax = mm_axes(fig, 129, 12, 36, 35)
style_axes(ax)
ax.plot([0, 80], [0, 80], color=PAL["mid"], lw=0.5, zorder=0)
for m, col in [("CDKN2A", PAL["magenta"]), ("SenMayo", PAL["blue"])]:
    g = ts[ts.metric == m]
    ax.scatter(100 * g.cellfrac_myeloid, 100 * g.share_Myeloid, s=6, color=col, alpha=0.85, lw=0, zorder=2)
ax.set_xlim(-2, 50)
ax.set_ylim(-3, 80)
ax.set_xticks([0, 20, 40])
ax.set_yticks([0, 25, 50, 75])
ax.set_xlabel("Myeloid share of cells (%)")
ax.set_ylabel("Myeloid share of transcripts (%)")
panel_letter(fig, ax, "C", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
