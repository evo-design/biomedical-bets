"""Step 5: Figure 1 (reads results/ and numbers.json only)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, FIG, RES, SITE  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((A / "numbers.json").read_text())


def t(name):
    return pd.read_csv(RES / name, sep="\t", keep_default_na=False, na_values=[""])


fig = new_figure(104)
TOP, BOT = 60.0, 9.0

# ------------------------------------------------------------------ A: GDAP2 in each paired comparison
ax = mm_axes(fig, 14, TOP, 76, 38)
style_axes(ax)
pairs = t("daly_pairs.tsv")
g = pairs[pairs.gene == "GDAP2"]
order = [("lyso_wt", "Lysosome\nvs wild type"), ("lyso_rescue", "Lysosome\nvs rescue"),
         ("whole_wt", "Whole cell\nvs wild type"), ("whole_rescue", "Whole cell\nvs rescue")]
rng = np.random.default_rng(3)
for i, (k, _) in enumerate(order):
    s = g[g.contrast == k]
    for _, x in s.iterrows():
        col = PAL["blue"]
        if k == "lyso_wt":
            col = PAL["blue_dark"] if int(x.clone) == 16 else PAL["blue_light"]
        ax.scatter(i + rng.uniform(-0.12, 0.12), x.log2fc, s=14, color=col, lw=0.4, edgecolor=PAL["blue_dark"], zorder=3)
    m = N["daly_normalised"]["GDAP2"][k]["mean"]
    ax.plot([i - 0.25, i + 0.25], [m, m], color=PAL["ink"], lw=0.9, zorder=4)
rna = N["daly_normalised"]["GDAP2"]
for j, k in enumerate(["rna_ko_wt", "rna_ko_rescue"]):
    ax.scatter(4 + j, rna[k]["log2fc"], marker="D", s=14, facecolor="white", edgecolor=PAL["ink2"], lw=0.7, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(range(6))
ax.set_xticklabels([o[1] for o in order] + ["RNA\nvs wild type", "RNA\nvs rescue"], fontsize=5.5)
ax.set_xlim(-0.5, 5.5)
# y-limits from the data so that every plotted value lies inside the axes
shown = list(g.log2fc.dropna()) + [rna[k]["log2fc"] for k in ("rna_ko_wt", "rna_ko_rescue")]
ylo, yhi = min(-2.75, min(shown) - 0.2), max(0.7, max(shown) + 0.2)
assert ylo < min(shown) and max(shown) < yhi
ax.set_ylim(ylo, yhi)
ax.set_ylabel(f"GDAP2 change in {gene('VPS35')} KO (log2)")
panel_letter(fig, ax, "A", dx_mm=-11)

# ------------------------------------------------------------------ B: combined score across proteins
ax = mm_axes(fig, 112, TOP + 4, 54, 34)
style_axes(ax)
P = t("daly_proteins.tsv")
cb = P[P.in_combined == True]  # noqa: E712
assert cb.score_combined.between(-1.8, 3.2).all()
ax.hist(cb.score_combined, bins=np.arange(-1.8, 3.2001, 0.05), color=PAL["mid2"], lw=0)
ax.set_yscale("log")
for gname, dy in [("VPS35", 0.42), ("GDAP2", 0.42), ("FUCA1", 0.28)]:
    v = float(cb.loc[cb.gene == gname, "score_combined"].iloc[0])
    ax.axvline(v, color=PAL["magenta"] if gname == "GDAP2" else PAL["ink2"], lw=0.8, ymax=dy)
    ax.text(v, dy + 0.03, gname, rotation=90, ha="center", va="bottom", fontsize=5.5, transform=ax.get_xaxis_transform())
ax.set_xlim(-1.85, 3.25)
ax.set_ylim(0.7, 800)
ax.set_xlabel("Weakest of the four mean changes (log2)")
ax.set_ylabel("Proteins")
panel_letter(fig, ax, "B", dx_mm=-10)

# ------------------------------------------------------------------ C: lysosome against whole cell
ax = mm_axes(fig, 14, BOT, 42, 40)
style_axes(ax)
sc = P[(P.uniq_lyso >= 2) & (P.uniq_whole >= 2) & (P.lyso_wt_n >= N["scatter"]["min_lyso_pairs"]) & (P.whole_wt_n == 3)]
assert len(sc) == N["scatter"]["n"]
ax.scatter(sc.lyso_wt_mean, sc.whole_wt_mean, s=2, lw=0, color=PAL["mid"], alpha=0.6, rasterized=True)
hi = max(sc.lyso_wt_mean.max(), sc.whole_wt_mean.max())
lo = min(sc.lyso_wt_mean.min(), sc.whole_wt_mean.min())
lim = (min(-3.5, np.floor(2 * (lo - 0.2)) / 2), max(2.5, np.ceil(2 * (hi + 0.2)) / 2))   # every protein drawn
ax.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
groups = [(["VPS35", "VPS26A", "VPS26B"], PAL["blue"], "Retromer"),
          (["LAMTOR1", "LAMTOR2", "LAMTOR3", "LAMTOR5", "MTOR"], PAL["sage"], "Ragulator, mTOR"),
          (["SPG21"], PAL["violet"], "SPG21"), (["GDAP2"], PAL["magenta"], "GDAP2")]
lab_off = {"VPS35": (0.12, 0.0, "left"), "VPS26A": (0.12, 0.0, "left"), "VPS26B": (0.12, -0.05, "left"),
           "GDAP2": (-0.12, 0.0, "right"), "SPG21": (0.12, 0.0, "left"), "LAMTOR3": (0.12, -0.18, "left")}
for genes, col, lab in groups:
    s = sc[sc.gene.isin(genes)]
    assert len(s) == len(genes), (genes, list(s.gene))
    ax.scatter(s.lyso_wt_mean, s.whole_wt_mean, s=14, color=col, lw=0.4, edgecolor=PAL["ink2"], zorder=3, label=lab)
    for _, x in s.iterrows():
        if x.gene in lab_off:
            dx, dy, ha = lab_off[x.gene]
            ax.text(x.lyso_wt_mean + dx, x.whole_wt_mean + dy, x.gene, fontsize=5.5, ha=ha, va="center")
ax.set_xlim(*lim)
ax.set_ylim(*lim)
ax.set_xlabel("Lysosome, KO vs wild type (log2)")
ax.set_ylabel("Whole cell, KO vs wild type (log2)")
ax.legend(loc="lower right", bbox_to_anchor=(1.04, -0.02), fontsize=5.5, handletextpad=0.1, borderpad=0.2)
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: mouse lysosome IPs, wild type and D620N
ax = mm_axes(fig, 74, BOT, 40, 40)
style_axes(ax)
pl = t("pal_lysoip_all.tsv")
pl = pl[pl.complete_24 == True]  # noqa: E712
assert len(pl) == N["pal_summary"]["complete_24"]
x_, y_ = np.log2(pl.enrich_wt_geo), np.log2(pl.enrich_d620n_geo)
ax.scatter(x_, y_, s=2, lw=0, color=PAL["mid"], alpha=0.6, rasterized=True)
lim = (-4, 7)
ax.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
for gname, col, (dx, dy, ha) in [("Lamp1", PAL["sage"], (-0.3, 0.35, "right")), ("Vps35", PAL["blue"], (0.3, -0.3, "left")),
                                 ("Spg21", PAL["violet"], (0.3, -0.3, "left")),
                                 ("Gdap2", PAL["magenta"], (0.3, -0.35, "left"))]:
    s = pl[pl.gene == gname]
    assert len(s) == 1, gname
    xv, yv = float(np.log2(s.enrich_wt_geo.iloc[0])), float(np.log2(s.enrich_d620n_geo.iloc[0]))
    ax.scatter(xv, yv, s=14, color=col, lw=0.4, edgecolor=PAL["ink2"], zorder=3)
    ax.text(xv + dx, yv + dy, gname.upper(), fontsize=5.5, ha=ha, va="center")
ax.set_xlim(*lim)
ax.set_ylim(*lim)
ax.set_xlabel("Lysosome IP over mock, wild type (log2)")
ax.set_ylabel("Lysosome IP over mock, D620N (log2)")
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ E: D620N against wild type, mouse fibroblasts
ax = mm_axes(fig, 138, BOT, 30, 40)
style_axes(ax)
show = [("Gdap2", PAL["magenta"]), ("Lamp1", PAL["sage"]), ("Spg21", PAL["violet"]), ("Vps35", PAL["blue"])]
for j, (k, lab) in enumerate([("wcl_d620n_vs_wt", "Whole cell"), ("ip_d620n_vs_wt", "Lysosome IP")]):
    for i, (gname, col) in enumerate(show):
        v = float(pl.loc[pl.gene == gname, k].iloc[0])
        ax.scatter(np.log2(v), len(show) - 1 - i + (0.17 if j == 0 else -0.17), s=14, marker="o" if j == 0 else "s",
                   color=col if j == 0 else "white", edgecolor=col if j == 1 else PAL["ink2"], lw=0.7 if j else 0.4,
                   zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(range(len(show)))
ax.set_yticklabels([g.upper() for g, _ in show][::-1])
ax.set_ylim(-0.5, len(show) - 0.1)
ax.set_xlim(-1.0, 1.0)
ax.set_xlabel("D620N vs wild type (log2)")
hand = [Line2D([], [], ls="", marker="o", ms=3.6, mfc=PAL["mid"], mec=PAL["ink2"], mew=0.4, label="Whole cell"),
        Line2D([], [], ls="", marker="s", ms=3.4, mfc="white", mec=PAL["ink2"], mew=0.7, label="Lysosome IP")]
ax.legend(handles=hand, loc="upper left", bbox_to_anchor=(-0.02, 1.1), fontsize=5.5, handletextpad=0.1)
panel_letter(fig, ax, "E", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
