"""Figure 1 for toga-fragmented-losses: same-species discordance of TOGA loss calls by assembly contiguity.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and site/assets/figures/toga-fragmented-losses/fig1.png."""
import json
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
SITE = REPO / "site" / "assets" / "figures" / "toga-fragmented-losses" / "fig1.png"
num = json.load(open(HERE / "numbers.json"))
A = pd.read_csv(RES / "assemblies.tsv", sep="\t")
P = pd.read_csv(RES / "pairs.tsv", sep="\t")
S = pd.read_csv(RES / "L_share_by_bin.tsv", sep="\t", index_col=0)
C_FRAG, C_GOOD, C_OTH = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 62, 52, 44)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
exons = [(0.9, 1.5), (2.6, 3.1), (4.2, 4.9), (6.1, 6.6), (7.6, 8.4)]
# fragmented assembly: short contigs with gaps; one exon falls into a gap and another carries a false frameshift
axA.text(0.2, 9.95, "Fragmented assembly (contig N50 < 50 kb)", ha="left", va="top")
contigs = [(0.2, 2.0), (2.3, 3.6), (3.75, 5.7), (6.9, 9.8)]
for x0, x1 in contigs:
    axA.add_patch(Rectangle((x0, 7.55), x1 - x0, 0.32, facecolor=PAL["magenta_light"], edgecolor="none"))
for k, (x0, x1) in enumerate(exons):
    if k == 3:
        axA.add_patch(Rectangle((x0, 7.25), x1 - x0, 0.92, facecolor="white", edgecolor=C_FRAG, lw=0.6, ls=(0, (2, 1))))
    else:
        axA.add_patch(Rectangle((x0, 7.25), x1 - x0, 0.92, facecolor=C_FRAG, edgecolor="none"))
axA.plot([2.85], [8.5], marker="v", ms=3.2, color=INK)
axA.text(3.15, 8.5, "false frameshift", ha="left", va="center", fontsize=6)
axA.text(6.35, 6.95, "exon in a gap", ha="center", va="top", fontsize=6)
axA.text(9.8, 6.3, "called lost", ha="right", va="top")
# contiguous assembly of the same species: one contig, gene intact
axA.text(0.2, 5.0, "Contiguous assembly, same species (≥10× N50)", ha="left", va="top")
axA.add_patch(Rectangle((0.2, 3.0), 9.6, 0.32, facecolor=PAL["blue_light"], edgecolor="none"))
for x0, x1 in exons:
    axA.add_patch(Rectangle((x0, 2.7), x1 - x0, 0.92, facecolor=C_GOOD, edgecolor="none"))
axA.text(9.8, 2.35, "called intact", ha="right", va="top")
axA.text(0.2, 1.1, "Excess = share of losses intact in the other assembly,\nforward minus reverse", ha="left", va="top", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=0)

# ------------------------------------------------------------------ B: share of all loss calls by contig N50 bin
axB = mm_axes(fig, 72, 66, 30, 38)
style_axes(axB)
order = ["<50kb", "50-500kb", "0.5-5Mb", ">=5Mb", "no N50"]
lab = {"<50kb": "< 50 kb", "50-500kb": "50–500 kb", "0.5-5Mb": "0.5–5 Mb", ">=5Mb": "≥ 5 Mb", "no N50": "No N50"}
y = np.arange(len(order))[::-1]
sh = [100 * S.at[b, "share"] for b in order]
axB.barh(y, sh, height=0.62, color=[C_FRAG] + [C_OTH] * 4, edgecolor="none")
for yy, b, v in zip(y, order, sh):
    axB.text(v + 1.0, yy, f"{v:.1f}% ({int(S.at[b, 'n_assemblies'])})", va="center", ha="left", fontsize=6)
axB.set_yticks(y)
axB.set_yticklabels([lab[b] for b in order])
axB.set_xlim(0, 62)
axB.set_xticks([0, 20, 40])
axB.set_xlabel("Share of all loss calls (%)")
axB.set_ylabel("Contig N50 of assembly")
panel_letter(fig, axB, "B", dx_mm=-17)

# ------------------------------------------------------------------ C: excess for every same-species pair
axC = mm_axes(fig, 124, 66, 45, 38)
style_axes(axC)
p = P.dropna(subset=["excess", "test_n50"])
r10 = p.ratio >= 10
axC.axvline(5e4, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axC.axhline(0, color=INK, lw=0.4, zorder=0)
axC.scatter(p[~r10].test_n50, p[~r10].excess, s=7, facecolor="white", edgecolor=PAL["ink2"], lw=0.5, zorder=2)
frag = r10 & (p.test_n50 < 5e4)
axC.scatter(p[r10 & ~frag].test_n50, p[r10 & ~frag].excess, s=7, color=C_OTH, lw=0, zorder=3)
axC.scatter(p[frag].test_n50, p[frag].excess, s=7, color=C_FRAG, lw=0, zorder=3)
axC.set_xscale("log")
axC.set_xlim(2e3, 3e8)
axC.set_ylim(-0.3, 0.8)
axC.set_xticks([1e4, 1e5, 1e6, 1e7, 1e8])
axC.set_xticklabels(["10 kb", "100 kb", "1 Mb", "10 Mb", "100 Mb"])
axC.set_xlabel("Contig N50 of test assembly")
axC.set_ylabel("Excess (forward − reverse)")
panel_letter(fig, axC, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: species-median excess by group
axD = mm_axes(fig, 32, 10, 38, 44)
style_axes(axD)
groups = [("headline", "< 50 kb, ≥ 10×", C_FRAG), ("bin_50_500kb", "50–500 kb, ≥ 10×", C_OTH),
          ("bin_ge_5Mb", "≥ 5 Mb, ≥ 10× (T2T)", C_OTH), ("floor_nonhap", "Near-equal N50 (< 2×)", PAL["ink2"])]
for k, (key, label, col) in enumerate(groups):
    g = num[key]
    yy = len(groups) - 1 - k
    axD.plot([g["ci_lo"], g["ci_hi"]], [yy, yy], color=col, lw=1.2, solid_capstyle="butt")
    hollow = key == "floor_nonhap"  # open marker, as for the pairs of similar contiguity in panel C
    axD.plot(g["median_excess"], yy, marker="o", ms=3.5, color=col, mfc="white" if hollow else col, mew=0.6, zorder=3)
axD.axvline(0, color=INK, lw=0.4)
axD.set_yticks(range(len(groups))[::-1])
axD.set_yticklabels([g[1] for g in groups])
axD.set_xlim(-0.1, 0.5)
axD.set_ylim(-0.6, len(groups) - 0.4)
axD.set_xticks([0, 0.2, 0.4])
axD.set_xlabel("Species-median excess")
panel_letter(fig, axD, "D", dx_mm=-29)

# ------------------------------------------------------------------ E: forward and reverse per species, headline bin
axE = mm_axes(fig, 99, 10, 30, 46)
style_axes(axE)
F = p[r10 & (p.test_n50 < 5e4)].copy()
names = A.groupby("species_dir").dir.first().str.split("/").str[1].str.split("__").str[1].str.replace("_", " ")
sp = F.groupby("species")[["f", "r", "excess"]].mean().sort_values("excess")
yy = np.arange(len(sp))
for k, (s_, row) in enumerate(sp.iterrows()):
    axE.plot([row.r, row.f], [k, k], color=PAL["light"], lw=1.4, zorder=1, solid_capstyle="butt")
axE.scatter(sp.r, yy, s=8, color=C_GOOD, lw=0, zorder=2, label="Reverse")
axE.scatter(sp.f, yy, s=8, color=C_FRAG, lw=0, zorder=3, label="Forward")
lbl = [names[s_][0].upper() + names[s_][1:] for s_ in sp.index]
axE.set_yticks(yy)
axE.set_yticklabels(lbl, fontsize=5)
axE.set_ylim(-0.7, len(sp) - 0.3)
axE.set_xlim(0, 0.8)
axE.set_xticks([0, 0.4, 0.8])
axE.set_xlabel("Losses intact in the other assembly")
axE.legend(loc="lower right", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, axE, "E", dx_mm=-31)

# ------------------------------------------------------------------ F: loss-call inflation by bin
axF = mm_axes(fig, 145, 10, 24, 40)
style_axes(axF)
rng = np.random.default_rng(1)
binsF = ["<50kb", "50-500kb", "0.5-5Mb", ">=5Mb"]
for k, b in enumerate(binsF):
    v = A.loc[A.bin == b, "L_inflation"].dropna().values
    x = k + rng.uniform(-0.28, 0.28, len(v))
    axF.scatter(x, v, s=2, color=C_FRAG if b == "<50kb" else C_OTH, lw=0, alpha=0.8, zorder=2)
    axF.plot([k - 0.32, k + 0.32], [np.median(v)] * 2, color=INK, lw=0.9, zorder=3)
axF.set_yscale("log")
axF.set_ylim(0.3, 8)
axF.set_yticks([0.5, 1, 2, 4])
axF.set_yticklabels(["0.5", "1", "2", "4"])
axF.set_xticks(range(4))
axF.set_xticklabels(["< 50 kb", "50–500 kb", "0.5–5 Mb", "≥ 5 Mb"], rotation=40, ha="right", rotation_mode="anchor")
axF.set_ylabel("Loss calls / family median")
panel_letter(fig, axF, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
