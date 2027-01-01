#!/usr/bin/env python3
"""Figure 2: the lung-liver contrast holds in held-out public studies and in TCGA, and lung skipping does not change with
age, while tibial artery skipping falls."""
import shutil
from common import *

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
sra = pd.read_csv(RES / "sra_samples.tsv", sep="\t")
sst = pd.read_csv(RES / "sra_studies.tsv", sep="\t")
tc = pd.read_csv(RES / "tcga_samples.tsv", sep="\t")
ab = pd.read_csv(RES / "gtex_age_bins.tsv", sep="\t")
C_LUNG, C_LIVER = PAL["magenta"], PAL["blue"]
rng = np.random.default_rng(1)

fig = new_figure(height_mm=55)


def strip(ax, x, v, col, s=2.0, w=0.28):
    ax.scatter(x + rng.uniform(-w, w, len(v)), 100 * np.asarray(v), s=s, color=col, lw=0, alpha=0.7, zorder=2)
    ax.plot([x - 0.36, x + 0.36], [100 * np.median(v)] * 2, color=INK, lw=0.9, zorder=3)


# ------------------------------------------------------------------ A: held-out SRA studies
ax = mm_axes(fig, 12, 10, 38, 40)
style_axes(ax)
for x, org, col in [(0, "lung", C_LUNG), (1.6, "liver", C_LIVER)]:
    strip(ax, x, sra[sra.organ == org].frac, col)
    st = sst[(sst.organ == org) & (sst.n >= 3)]
    ax.scatter(x + 0.62 + rng.uniform(-0.1, 0.1, len(st)), 100 * st["median"], s=4 + 0.25 * st.n, facecolor="white",
               edgecolor=col, lw=0.6, zorder=3)
ax.set_xticks([0, 0.62, 1.6, 2.22], ["Lung\nsamples", "Lung\nstudies", "Liver\nsamples", "Liver\nstudies"], fontsize=5.5)
ax.set_xlim(-0.5, 2.6)
ax.set_ylim(-2, 100)
ax.set_ylabel("Exon 6 skip fraction (%)")
panel_letter(fig, ax, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: TCGA normal and tumor
ax = mm_axes(fig, 64, 10, 40, 40)
style_axes(ax)
grp = [("normal", "lung", C_LUNG), ("normal", "liver", C_LIVER), ("tumor", "lung", PAL["magenta_light"]),
       ("tumor", "liver", PAL["blue_light"])]
for i, (k, o, col) in enumerate(grp):
    v = tc[(tc.kind == k) & (tc.organ == o) & (tc.local >= MIN_LOCAL)].frac
    strip(ax, i, v, col, s=1.6)
ax.set_xticks(range(4), ["Normal\nlung", "Normal\nliver", "Lung\ntumors", "Liver\ntumors"], fontsize=5.5)
ax.set_xlim(-0.6, 3.6)
ax.set_ylim(-2, 100)
panel_letter(fig, ax, "B", dx_mm=-6)

# ------------------------------------------------------------------ C: age
ax = mm_axes(fig, 120, 10, 48, 40)
style_axes(ax)
ages = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]
for t, col, dx in [("Lung", C_LUNG, -0.15), ("Artery - Tibial", PAL["violet"], 0.0), ("Liver", C_LIVER, 0.15)]:
    g = ab[ab.tissue == t].set_index("age").reindex(ages)
    x = np.arange(len(ages)) + dx
    ax.vlines(x, 100 * g.q25, 100 * g.q75, color=col, lw=0.6, alpha=0.6)
    ax.plot(x, 100 * g["median"], "-o", color=col, ms=2.4, lw=0.8,
            label={"Artery - Tibial": "Tibial artery"}.get(t, t))
ax.set_xticks(range(len(ages)), [a.replace("-", "–") for a in ages])
ax.set_xlabel("Age (years)")
ax.set_ylabel("Exon 6 skip fraction (%)")
ax.set_ylim(-2, 65)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.06), ncol=3, columnspacing=0.8)
panel_letter(fig, ax, "C", dx_mm=-10)

audit_text(fig)
save(fig, str(FIG / "fig2"))
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
