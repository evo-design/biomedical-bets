"""Figure 1: the regime, its duplicated genes, the example exon, how the regime exons score in other primate tracks,
and ClinVar pathogenic variants scored negative. Reads results/ only; writes figures/fig1 and the site copy."""
import shutil, sys
import numpy as np, pandas as pd
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
from common import HERE, RES, REPO, SLUG
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

COL = {"dup": PAL["magenta"], "inter": PAL["lavender"], "single": PAL["blue"]}
sh = pd.read_csv(RES / "scatter_hist.tsv", sep="\t")
rg = pd.read_csv(RES / "regime_exons.tsv", sep="\t")
ct = pd.read_csv(RES / "copies_table.tsv", sep="\t").set_index("set")
vt = pd.read_csv(RES / "versions_table.tsv", sep="\t")
ex = pd.read_csv(RES / "example_bases.tsv", sep="\t")
cv = pd.read_csv(RES / "clinvar_table.tsv", sep="\t").set_index(["grp", "cls"])

fig = new_figure(height_mm=112)

# A: all scored exons, mammal-wide vs primate 2023 phyloP; regime exons by copy status
ax = mm_axes(fig, 12, 66, 44, 40); style_axes(ax)
xe = np.arange(-6, 12.01, 0.25); ye = np.arange(-6, 3.01, 0.25)
H = np.zeros((len(xe) - 1, len(ye) - 1))
ix = np.round((sh.mam_lo - xe[0]) / 0.25).astype(int); iy = np.round((sh.prim_lo - ye[0]) / 0.25).astype(int)
H[ix, iy] = sh.n
Hm = np.ma.masked_where(H.T == 0, H.T)
from matplotlib.colors import LinearSegmentedColormap
cmap = LinearSegmentedColormap.from_list("g", [PAL["faint"], PAL["mid"], PAL["ink2"]])
ax.pcolormesh(xe, ye, Hm, cmap=cmap, norm=LogNorm(1, H.max()), rasterized=True, zorder=1)
for k in ["single", "inter", "dup"]:
    s = rg[rg[k] == True]
    ax.scatter(s.mam2023_p12.clip(-6, 12), s.prim2023_p12.clip(-6, 3), s=2.2, color=COL[k], lw=0, zorder=3)
ax.add_patch(Rectangle((4, -6), 8, 6.15, fill=False, ls=(0, (3, 2)), lw=0.6, ec=PAL["ink"], zorder=4))
ax.set_xlim(-4, 12); ax.set_ylim(-6, 2.5)
ax.set_xlabel("Mammal-wide phyloP, 2023"); ax.set_ylabel("Primate phyloP, UCSC 2023")
ax.text(11.8, -5.7, "regime", ha="right", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-11)

# B: copy status of regime, matched, and control exons
ax = mm_axes(fig, 78, 66, 32, 36); style_axes(ax)
sets = [("regime", "Regime"), ("matched", "Matched"), ("fast_controls", "Fast exons"), ("named_controls", "Fast genes")]
for i, (k, lab) in enumerate(sets):
    left = 0
    for c in ["dup", "inter", "single"]:
        w = 100 * ct.loc[k, c]
        ax.barh(i, w, left=left, color=COL[c], height=0.62, lw=0)
        left += w
ax.set_yticks(range(len(sets))); ax.set_yticklabels([l for _, l in sets]); ax.invert_yaxis()
ax.set_xlim(0, 100); ax.set_xlabel("Exons (%)")
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=COL[c], lw=0, label=l) for c, l in [("dup", "duplicated"), ("inter", "intermediate"), ("single", "single-copy")]],
          loc="lower left", bbox_to_anchor=(-0.05, 1.0), ncol=3, fontsize=5.5, columnspacing=0.6, handlelength=0.8, handletextpad=0.3)
panel_letter(fig, ax, "B", dx_mm=-20, dy_mm=5.5)

# C: the example exon, per-base scores at codon positions 1 and 2
ax = mm_axes(fig, 124, 66, 44, 40); style_axes(ax)
e = ex[ex.pos12].reset_index(drop=True)
x = np.arange(len(e))
lines = [("prim2023", "UCSC 2023", PAL["magenta"]), ("primLRT2023", "UCSC LRT 2023", PAL["sage"]),
         ("prim2026", "Corrected 2026", PAL["blue"]), ("p30", "Multiz 30-way", PAL["peach"])]
for k, lab, c in lines:
    v = e[k].clip(lower=-8)
    ax.plot(x, v, color=c, lw=0.7, label=lab, zorder=3 if k == "prim2023" else 2)
ax.axhline(0, color=PAL["mid"], lw=0.4, zorder=1)
ax.set_ylim(-8.5, 6.5); ax.set_xlim(-1, len(e))
ax.set_xlabel(f"Base in {gene('FBXO38')} exon 7"); ax.set_ylabel("phyloP")
ax.legend(loc="upper left", fontsize=5.5, ncol=2, columnspacing=0.8, handlelength=1.2)
panel_letter(fig, ax, "C", dx_mm=-10)

# D: share of exons scored as relaxed in each primate track
ax = mm_axes(fig, 12, 12, 92, 40); style_axes(ax, grid=True)
tracks = [("prim2023", "UCSC primate\n2023 (served)", "frac_le015"), ("primLRT2023", "UCSC primate\nLRT 2023", "frac_le015"),
          ("prim2026", "Authors' corrected\nprimate 2026", "frac_le015"), ("p30", "Multiz 30-way\n(quantile cut-off)", "frac_relaxed_q")]
grp = [("regime", "Regime exons", PAL["magenta"]), ("matched", "Matched exons", PAL["mid"]),
       ("fast_controls", "Fast-exon controls", PAL["blue_light"])]
w = 0.26
for j, (g, lab, c) in enumerate(grp):
    vals = [100 * vt[(vt.set == g) & (vt.track == t)][col].iloc[0] for t, _, col in tracks]
    ax.bar(np.arange(len(tracks)) + (j - 1) * w, vals, width=w, color=c, lw=0, label=lab, zorder=2)
ax.set_xticks(range(len(tracks))); ax.set_xticklabels([l for _, l, _ in tracks])
ax.set_ylim(0, 100); ax.set_ylabel("Scored as relaxed (%)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=6, frameon=False)
ax.tick_params(axis="x", length=0)
panel_letter(fig, ax, "D", dx_mm=-11)

# E: ClinVar pathogenic or likely pathogenic SNVs at bases scored negative
ax = mm_axes(fig, 124, 12, 44, 40); style_axes(ax, grid=True)
for j, (g, lab, c) in enumerate([("regime", "Regime exons", PAL["magenta"]), ("matched", "Matched exons", PAL["mid"])]):
    vals = [100 * cv.loc[(g, "P/LP"), "frac_neg23"], 100 * cv.loc[(g, "P/LP"), "frac_neg26"]]
    ax.bar(np.arange(2) + (j - 0.5) * 0.36, vals, width=0.36, color=c, lw=0, label=lab, zorder=2)
ax.set_xticks([0, 1]); ax.set_xticklabels(["UCSC primate\n2023 (served)", "Authors' corrected\nprimate 2026"])
ax.set_ylabel("Pathogenic SNVs scored negative (%)"); ax.set_ylim(0, 45)
ax.legend(loc="upper right", fontsize=6, frameon=False); ax.tick_params(axis="x", length=0)
panel_letter(fig, ax, "E", dx_mm=-10)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
print("10_fig1: written")
