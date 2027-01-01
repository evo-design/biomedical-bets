#!/usr/bin/env python3
"""Figure 1: FMO3 exon 6 skipping is common in lung and many other tissues but rare in liver (GTEx v8)."""
import shutil
import matplotlib.patches as mpatches
from matplotlib.path import Path as MPath
from common import *

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
gs = pd.read_csv(RES / "gtex_samples.tsv.gz", sep="\t")
tis = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t")
ll = pd.read_csv(RES / "gtex_lung_liver_pairs.tsv", sep="\t")

SHORT = {"Adipose - Subcutaneous": "Subcutaneous fat", "Adipose - Visceral (Omentum)": "Visceral fat",
         "Adrenal Gland": "Adrenal gland", "Artery - Aorta": "Aorta", "Artery - Coronary": "Coronary artery",
         "Artery - Tibial": "Tibial artery", "Brain - Caudate (basal ganglia)": "Brain, caudate",
         "Brain - Putamen (basal ganglia)": "Brain, putamen", "Brain - Hypothalamus": "Brain, hypothalamus",
         "Breast - Mammary Tissue": "Breast", "Colon - Sigmoid": "Sigmoid colon", "Colon - Transverse": "Transverse colon",
         "Esophagus - Gastroesophageal Junction": "Gastroesophageal junction", "Esophagus - Mucosa": "Esophagus mucosa",
         "Esophagus - Muscularis": "Esophagus muscularis", "Heart - Atrial Appendage": "Heart, atrium",
         "Heart - Left Ventricle": "Heart, left ventricle", "Kidney - Cortex": "Kidney cortex",
         "Minor Salivary Gland": "Minor salivary gland", "Muscle - Skeletal": "Skeletal muscle", "Nerve - Tibial": "Tibial nerve",
         "Skin - Not Sun Exposed (Suprapubic)": "Skin, not sun-exposed", "Skin - Sun Exposed (Lower leg)": "Skin, sun-exposed",
         "Small Intestine - Terminal Ileum": "Small intestine"}
short = lambda t: SHORT.get(t, t)
C_LUNG, C_LIVER, C_OTHER = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(height_mm=92)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 6, 52, 92, 34)
ax.set_xlim(0, 100)
ax.set_ylim(0, 40)
ax.axis("off")
exons = [(6, 20, "5"), (40, 58, "6"), (78, 94, "7")]
for x0, x1, lab in exons:
    col = PAL["violet_light"] if lab != "6" else PAL["magenta_light"]
    ax.add_patch(mpatches.Rectangle((x0, 18), x1 - x0, 7, fc=col, ec=INK, lw=0.5))
    ax.text((x0 + x1) / 2, 21.5, f"Exon {lab}", ha="center", va="center", fontsize=6)
ax.plot([0, 6], [21.5, 21.5], color=INK, lw=0.5)
ax.plot([94, 100], [21.5, 21.5], color=INK, lw=0.5)
for a, b in [(20, 40), (58, 78)]:
    ax.plot([a, b], [21.5, 21.5], color=INK, lw=0.5)


def arc(x0, x1, y, h, col, lw=1.0, ls="-"):
    verts = [(x0, y), ((x0 + x1) / 2, y + h * 1.33), (x1, y)]
    p = MPath([verts[0], verts[1], verts[2]], [MPath.MOVETO, MPath.CURVE3, MPath.CURVE3])
    ax.add_patch(mpatches.PathPatch(p, fc="none", ec=col, lw=lw, ls=ls))


arc(20, 40, 25, 4, PAL["ink2"])
arc(58, 78, 25, 4, PAL["ink2"])
arc(20, 78, 18, -10, C_LUNG, lw=1.2)
ax.text(30, 31.5, "5–6", ha="center", va="bottom", fontsize=6)
ax.text(68, 31.5, "6–7", ha="center", va="bottom", fontsize=6)
ax.text(49, 6.5, "5–7 (exon 6 skipped)", ha="center", va="top", fontsize=6)
ax.text(49, 14.6, f"{N['frame']['exon6_len']} nt", ha="center", va="center", fontsize=6)
ax.text(0, 39, "Skip fraction = 5–7 / (5–7 + 5–6) junction reads", ha="left", va="top", fontsize=6)
ax.text(0, 0.5, f"Exon 6 included: {N['frame']['wt_aa']} amino acids.  Skipped: frameshift, stop after "
        f"{N['frame']['skip_aa']}", ha="left", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=-1)

# ------------------------------------------------------------------ B: lung vs liver within donors
ax = mm_axes(fig, 12, 9, 26, 34)
style_axes(ax)
rng = np.random.default_rng(0)
for _, r in ll.iterrows():
    ax.plot([0, 1], [100 * r.lung, 100 * r.liver], color=PAL["mid2"], lw=0.3, zorder=1)
jit = rng.uniform(-0.08, 0.08, size=(len(ll), 2))
ax.scatter(0 + jit[:, 0], 100 * ll.lung, s=2.5, color=C_LUNG, lw=0, zorder=2)
ax.scatter(1 + jit[:, 1], 100 * ll.liver, s=2.5, color=C_LIVER, lw=0, zorder=2)
for x, v in [(0, N["lung_liver_min5"]["med_first_pct"]), (1, N["lung_liver_min5"]["med_second_pct"])]:
    ax.plot([x - 0.25, x + 0.25], [v, v], color=INK, lw=0.9, zorder=3)
ax.set_xticks([0, 1], ["Lung", "Liver"])
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(-2, 100)
ax.set_ylabel("Exon 6 skip fraction (%)")
panel_letter(fig, ax, "B", dx_mm=-10)

# ------------------------------------------------------------------ C: two more paired organ contrasts
ax = mm_axes(fig, 46, 9, 56, 34)
style_axes(ax)
pos = 0
ticks, labs = [], []
for a, b, ca, cb in [("Artery - Tibial", "Artery - Aorta", PAL["violet"], PAL["violet_mid"]),
                     ("Adipose - Visceral (Omentum)", "Adipose - Subcutaneous", PAL["sage"], PAL["sage_light"])]:
    x = gs[(gs.SMTSD == a) & (gs.local >= MIN_LOCAL)].set_index("SUBJID").frac
    y = gs[(gs.SMTSD == b) & (gs.local >= MIN_LOCAL)].set_index("SUBJID").frac
    com = sorted(set(x.index) & set(y.index))
    for d in com:
        ax.plot([pos, pos + 1], [100 * x[d], 100 * y[d]], color=PAL["mid2"], lw=0.2, alpha=0.6, zorder=1)
    j = rng.uniform(-0.08, 0.08, size=(len(com), 2))
    ax.scatter(pos + j[:, 0], 100 * x[com], s=2, color=ca, lw=0, zorder=2)
    ax.scatter(pos + 1 + j[:, 1], 100 * y[com], s=2, color=cb, lw=0, zorder=2)
    for xx, v in [(pos, x[com].median()), (pos + 1, y[com].median())]:
        ax.plot([xx - 0.25, xx + 0.25], [100 * v, 100 * v], color=INK, lw=0.9, zorder=3)
    ticks += [pos, pos + 1]
    labs += [short(a).replace(" ", "\n", 1), short(b).replace(" ", "\n", 1)]
    pos += 2.6
ax.set_xticks(ticks, labs, fontsize=5.5)
ax.set_xlim(-0.5, pos - 1.1)
ax.set_ylim(-2, 100)
panel_letter(fig, ax, "C", dx_mm=-6)

# ------------------------------------------------------------------ D: tissue map
t30 = tis[tis.n_inf >= 30].sort_values("median").reset_index(drop=True)
ax = mm_axes(fig, 139, 9, 31, 76)
style_axes(ax)
for i, r in t30.iterrows():
    col = C_LUNG if r.tissue == "Lung" else C_LIVER if r.tissue == "Liver" else PAL["ink2"]
    ax.plot([100 * r.q25, 100 * r.q75], [i, i], color=col if col != PAL["ink2"] else PAL["mid"], lw=0.8, zorder=1)
    ax.scatter([100 * r["median"]], [i], s=7, color=col, lw=0, zorder=2)
ax.set_yticks(range(len(t30)), [f"{short(t)} ({n})" for t, n in zip(t30.tissue, t30.n_inf)], fontsize=5.5)
ax.set_ylim(-0.7, len(t30) - 0.3)
ax.set_xlim(-2, 70)
ax.set_xticks([0, 20, 40, 60])
ax.set_xlabel("Exon 6 skip fraction (%)")
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "D", dx_mm=-34)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
