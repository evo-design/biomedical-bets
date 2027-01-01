#!/usr/bin/env python3
"""Figure 1: what the records say and who the samples are. Reads results/ only; writes figures/fig1.{pdf,png} and
the site copy. Only aggregate values are drawn (labels, scores, pairwise fractions, counts)."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "lupus-neutrophil-series" / "fig1.png"
C_SLE, C_HC, C_MIS = PAL["magenta"], PAL["blue"], PAL["violet"]
C_UK, C_TH = PAL["wheat"], PAL["sage_light"]

sm = pd.read_csv(RES / "gse293224_samples.tsv", sep="\t")
pairs = pd.read_csv(RES / "concordance_pairs.tsv.gz", sep="\t")
xr = pd.read_csv(RES / "reads_261866_vs_326777.tsv", sep="\t")
wr = pd.read_csv(RES / "reads_within.tsv", sep="\t")
pc = pd.read_csv(RES / "people_counts.tsv", sep="\t")

fig = new_figure(height_mm=107)

# ------------------------------------------------------------------ A: GSE293224 adult labels, one column per sample
ad = sm[sm.age == "adult"].copy()
ad["ord"] = np.select([(ad.char_group == "SLE"), (ad.title_group != ad.char_group)], [0, 1], 2)
ad = ad.sort_values(["ord", "library"]).reset_index(drop=True)
ax = mm_axes(fig, 26, 72, 80, 26)
ax.set_xlim(-0.6, len(ad) - 0.4)
ax.set_ylim(-0.6, 2.6)
ax.axis("off")
rows = [("Title", ad.title_group.map({"SLE": C_SLE, "HC": C_HC})),
        ("Characteristics", ad.char_group.map({"SLE": C_SLE, "HC": C_HC})),
        ("Country", ad.batch.map({"UK": C_UK, "Thailand": C_TH}))]
for j, (name, cols) in enumerate(rows):
    y = 2 - j
    for i, c in enumerate(cols):
        ax.add_patch(Rectangle((i - 0.42, y - 0.38), 0.84, 0.76, facecolor=c, edgecolor="none"))
    ax.text(-0.9, y, name, ha="right", va="center")
mis = ad.index[ad.ord == 1]
ax.add_patch(Rectangle((mis.min() - 0.5, -0.5), len(mis), 3.0, facecolor="none", edgecolor=INK, lw=0.6))
# key
kx = len(ad) + 0.6
for k, (lab, c) in enumerate((("SLE", C_SLE), ("Control", C_HC), ("UK", C_UK), ("Thailand", C_TH))):
    yy = 2.3 - k * 0.72
    ax.add_patch(Rectangle((kx, yy - 0.25), 0.6, 0.5, facecolor=c, edgecolor="none", clip_on=False))
    ax.text(kx + 0.9, yy, lab, ha="left", va="center")
ax.text((len(ad) - 1) / 2, -0.95, "Adult samples of GSE293224", ha="center", va="top")
panel_letter(fig, ax, "A", dx_mm=-24, dy_mm=1)

# ------------------------------------------------------------------ B: interferon score
ax = mm_axes(fig, 138, 70, 32, 32)
style_axes(ax)
grp = np.select([(sm.title_group == "SLE") & (sm.char_group == "SLE"), (sm.title_group == "HC") & (sm.char_group == "HC")],
                [0, 1], 2)
rng = np.random.default_rng(1)
for g, c in ((0, C_SLE), (1, C_HC), (2, C_MIS)):
    v = sm.ifn_score.to_numpy()[grp == g]
    ax.scatter(g + rng.uniform(-0.18, 0.18, len(v)), v, s=7, color=c, lw=0, zorder=3)
    if g < 2:
        ax.plot([g - 0.3, g + 0.3], [np.median(v)] * 2, color=INK, lw=0.9, zorder=4)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["SLE", "Control", "Titled SLE,\ncontrol by\nfields"])
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Interferon score")
panel_letter(fig, ax, "B", dx_mm=-10)

# ------------------------------------------------------------------ C: genotype concordance by pair class
ax = mm_axes(fig, 14, 18, 64, 36)
style_axes(ax)
lab = lambda s: s.split("|")[1]  # noqa: E731
same_reads = {("GSE261866|1235188", "GSE261866|1235189"), ("GSE261866|1235188", "GSE326777|NEU_SLE_SLE1301N"),
              ("GSE261866|1235189", "GSE326777|NEU_SLE_SLE1301N"), ("GSE261866|1164719", "GSE326777|NEU_HC_HC41"),
              ("GSE261866|1139557", "GSE326777|NEU_SLE_SLE1324"), ("GSE261866|1235190", "GSE326777|NEU_SLE_SLE1237N")}
key = pairs.apply(lambda r: tuple(sorted((r.a, r.b))), axis=1)
is_sr = key.isin({tuple(sorted(p)) for p in same_reads})
is_new = (pairs.conc >= 0.90) & ~is_sr
mis_lab = ["GSE293224|UHC-09", "GSE293224|UHC-16", "GSE293224|UHC-20"]
best = []
for u in mis_lab:
    sub = pairs[((pairs.a == u) & pairs.b.str.startswith("GSE293224")) | ((pairs.b == u) & pairs.a.str.startswith("GSE293224"))]
    best.append(sub.conc.max())
cats = [("Same reads", pairs[is_sr].conc, PAL["blue_dark"]),
        ("Same person", pairs[is_new].conc, C_SLE),
        ("Conflicting, best", pd.Series(best), C_MIS),
        ("Other, GSE293224", pairs[(pairs.type == "within_GSE293224") & (pairs.conc < 0.90)].conc, PAL["mid"]),
        ("Other, US series", pairs[(pairs.type == "within_GSE261866_GSE326777") & (pairs.conc < 0.90)].conc, PAL["mid"]),
        ("Across cohorts", pairs[pairs.type == "cross_cohort"].conc, PAL["mid"])]
for i, (name, v, c) in enumerate(cats):
    v = v.to_numpy()
    w = 0.32 if len(v) > 20 else 0.12
    ax.scatter(i + rng.uniform(-w, w, len(v)), v, s=2.5 if len(v) > 20 else 8, color=c, lw=0,
               alpha=0.35 if len(v) > 20 else 1.0, zorder=3, rasterized=len(v) > 20)
for yv in (0.90, 0.75):
    ax.axhline(yv, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xticks(range(len(cats)))
ax.set_xticklabels([c[0] for c in cats], rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(cats) - 0.4)
ax.set_ylim(0.5, 1.02)
ax.set_ylabel("Genotype concordance")
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: read sharing
ax = mm_axes(fig, 94, 18, 32, 36)
style_axes(ax)
cats = [("GSE261866 vs 326777", 100 * xr.best_shared_names, PAL["blue_dark"]),
        ("Within GSE261866", 100 * wr[wr.series == "GSE261866"].shared_names, PAL["mid"]),
        ("Within GSE326777", 100 * wr[wr.series == "GSE326777"].shared_names, PAL["mid"]),
        ("Within GSE293224", 100 * wr[wr.series == "GSE293224"].shared_names, PAL["mid"])]
for i, (name, v, c) in enumerate(cats):
    v = v.to_numpy()
    ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), v, s=4, color=c, lw=0, alpha=0.6 if len(v) > 50 else 1.0, zorder=3,
               rasterized=len(v) > 50)
ax.set_xticks(range(len(cats)))
ax.set_xticklabels([c[0] for c in cats], rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(cats) - 0.4)
ax.set_ylim(-5, 105)
ax.set_ylabel("Read names shared (%)")
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ E: libraries and people
ax = mm_axes(fig, 140, 18, 30, 36)
style_axes(ax)
get = lambda s, l, g: pc[(pc.scope == s) & (pc.labels == l) & (pc.group == g)].iloc[0]  # noqa: E731
bars = [("Adult SLE, titles", get("GSE293224", "as_titled", "SLE_adult")),
        ("Adult SLE, corrected", get("GSE293224", "corrected", "SLE_adult")),
        ("SLE, US series", get("GSE261866+GSE326777", "corrected", "SLE")),
        ("Control, US series", get("GSE261866+GSE326777", "corrected", "HC"))]
for i, (name, r) in enumerate(bars):
    ax.bar(i, r.libraries, width=0.8, color=PAL["light"], lw=0)
    ax.bar(i, r.people, width=0.4, color=PAL["dusty"], lw=0)
ax.set_xticks(range(len(bars)))
ax.set_xticklabels([b[0] for b in bars], rotation=35, ha="right", rotation_mode="anchor")
ax.set_ylabel("Samples (wide) and people")
panel_letter(fig, ax, "E", dx_mm=-10)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
