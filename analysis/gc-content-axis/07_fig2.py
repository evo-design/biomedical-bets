"""Figure 2: what the GC axis and the shared libraries do to meta-analysis hit lists, and what the axis follows.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import A, REPO, RES, SLUG  # noqa: E402

N = json.load(open(A / "numbers.json"))
smp = pd.read_csv(RES / "samples.tsv", sep="\t", dtype={"sample_id": str})
rng = np.random.default_rng(2)
fig = new_figure(height_mm=100)

# ---------------------------------------------------------------- A, B: meta-analyses
rows = [("lupus3_asdeposited_base", "Lupus, 3 series as deposited", "n_fdr05", PAL["magenta_light"]),
        ("lupus3_base", "Lupus, 3 series", "n_fdr05", PAL["magenta"]),
        ("lupus3_base_gc", "  + GC score", "n_fdr05", PAL["magenta"]),
        ("lupus3_full", "  full adjustment", "n_fdr05", PAL["magenta"]),
        ("lupus_once_base", "Lupus, each library once", "n_fdr05", PAL["violet"]),
        ("ssc_base", "SSc, 2 series", "n_replicated", PAL["blue"]),
        ("ssc_base_gc", "  + GC score", "n_replicated", PAL["blue"]),
        ("ssc_full", "  full adjustment", "n_replicated", PAL["blue"])]
y = np.arange(len(rows))[::-1].astype(float)
y[5:] -= 0.5
axa = mm_axes(fig, 42, 56, 30, 38)
style_axes(axa)
for yy, (k, lab, col, c) in zip(y, rows):
    v = N[k][col]
    axa.barh(yy, v, height=0.62, color=c, lw=0)
    axa.text(v + 4, yy, f"{v}", va="center", ha="left", fontsize=5.5)
axa.set_yticks(y)
axa.set_yticklabels([r[1] for r in rows], fontsize=5.5)
axa.set_ylim(-1.0, len(rows) - 0.5)
axa.set_xlim(0, 240)
axa.set_xlabel("Hits")
panel_letter(fig, axa, "A", dx_mm=-33)

axb = mm_axes(fig, 77, 56, 26, 38)
style_axes(axb)
for yy, (k, lab, col, c) in zip(y, rows):
    axb.barh(yy, N[k]["top100down_gc_rich_chr_pct"], height=0.62, color=c, lw=0)
    axb.plot([N[k]["bg_gc_rich_chr_pct"]] * 2, [yy - 0.42, yy + 0.42], color=INK, lw=0.7, ls=(0, (2, 1)))
axb.set_yticks(y)
axb.set_yticklabels([])
axb.set_ylim(-1.0, len(rows) - 0.5)
axb.set_xlim(0, 60)
axb.set_xlabel("Top 100 lower on GC-rich\nchromosomes (%)")
panel_letter(fig, axb, "B", dx_mm=-4)

# ---------------------------------------------------------------- C, D: agreement of unadjusted gene effects between series
G = RES / "genes"
e326 = pd.read_csv(G / "GSE326777_none.tsv", sep="\t", index_col=0)["beta"]
for letter, other, x0, rho_key in (("C", "GSE261866", 115, "effect_rho_none_261866_326777"),
                                   ("D", "GSE293224", 146, "effect_rho_none_293224_326777")):
    ax = mm_axes(fig, x0, 56, 22, 38)
    style_axes(ax)
    eo = pd.read_csv(G / f"{other}_none.tsv", sep="\t", index_col=0)["beta"]
    j = pd.concat([e326, eo], axis=1, join="inner").dropna()
    ax.scatter(j.iloc[:, 0], j.iloc[:, 1], s=0.6, lw=0, alpha=0.35,
               color=PAL["mid"] if other == "GSE261866" else PAL["violet"], rasterized=True)
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.set_xlim(-1.7, 1.7)
    ax.set_ylim(-1.7, 1.7)
    ax.set_xticks([-1, 0, 1])
    ax.set_yticks([-1, 0, 1])
    ax.set_xlabel("GSE326777 effect (SD)")
    ax.set_ylabel(f"{other} effect (SD)")
    ax.text(-1.57, 1.55, f"ρ = {N['shared'][rho_key]:.2f}", fontsize=5.5, va="top")
    panel_letter(fig, ax, letter, dx_mm=-9)

# ---------------------------------------------------------------- E: GC score against interferon score
def z_ctrl(d, col):
    c = d[d["group"] == "ctrl"][col]
    return (d[col] - c.mean()) / c.std(ddof=1)


ax = mm_axes(fig, 12, 10, 40, 30)
style_axes(ax)
for gse, col in (("GSE326777", PAL["magenta"]), ("GSE149050", PAL["violet"])):
    d = smp[smp["series"] == gse]
    z = z_ctrl(d, "chr_gc_score")
    zi = z_ctrl(d, "ifn")  # the module score is a mean of gene z scores; rescale it to control SD units
    for grp, c, mk in (("ctrl", PAL["mid"], "o"), ("case", col, "o")):
        m = d["group"] == grp
        ax.scatter(zi[m], z[m], s=5, lw=0, color=c, marker=mk if gse == "GSE326777" else "s", zorder=2)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlabel("Interferon score (control SD)")
ax.set_ylabel("GC score (control SD)")
ax.scatter([], [], s=5, color=PAL["magenta"], label="GSE326777 SLE")
ax.scatter([], [], s=5, color=PAL["violet"], marker="s", label="GSE149050 SLE")
ax.scatter([], [], s=5, color=PAL["mid"], label="Controls")
ax.legend(loc="upper right", fontsize=5.5, handletextpad=0.1)
panel_letter(fig, ax, "E", dx_mm=-9)

# ---------------------------------------------------------------- F: GC score by sequencing block in GSE326777
ax = mm_axes(fig, 70, 10, 42, 30)
style_axes(ax)
d = smp[smp["series"] == "GSE326777"].copy()
d["z"] = z_ctrl(d, "chr_gc_score")
d["block"] = d["sample_id"].astype(str).str[:4]
blocks = sorted(d["block"].unique())
for i, b in enumerate(blocks):
    for grp, off, c in (("ctrl", -0.17, PAL["mid"]), ("case", 0.17, PAL["magenta"])):
        zz = d[(d["block"] == b) & (d["group"] == grp)]["z"].values
        ax.scatter(i + off + rng.uniform(-0.08, 0.08, len(zz)), zz, s=5, lw=0, color=c, zorder=2)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks(range(len(blocks)))
ax.set_xticklabels([f"{b}…" for b in blocks], fontsize=5.5)
ax.set_xlabel("Sample ID block, GSE326777")
ax.set_ylabel("GC score (control SD)")
panel_letter(fig, ax, "F", dx_mm=-9)

# ---------------------------------------------------------------- G: GC score against library size in GSE196070
ax = mm_axes(fig, 128, 10, 40, 30)
style_axes(ax)
d = smp[smp["series"] == "GSE196070"].copy()
d["z"] = z_ctrl(d, "chr_gc_score")
for grp, c in (("ctrl", PAL["mid"]), ("case", PAL["blue"])):
    m = d["group"] == grp
    ax.scatter(10 ** d.loc[m, "log10_lib"] / 1e6, d.loc[m, "z"], s=5, lw=0, color=c, zorder=2)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlabel("Library size, GSE196070 (million reads)")
ax.set_ylabel("GC score (control SD)")
ax.scatter([], [], s=5, color=PAL["blue"], label="SSc")
ax.scatter([], [], s=5, color=PAL["mid"], label="Controls")
ax.legend(loc="upper right", fontsize=5.5, handletextpad=0.1)
panel_letter(fig, ax, "G", dx_mm=-9)

audit_text(fig)
out = A / "figures" / "fig2"
save(fig, str(out))
dest = REPO / "site" / "assets" / "figures" / SLUG
dest.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", dest / "fig2.png")
print("fig2 written")
