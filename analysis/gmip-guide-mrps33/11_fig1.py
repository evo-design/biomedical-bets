"""Figure 1: GMIP guide A seeds the MRPS33 promoter, and the GMIP 'knockdown' behaves as an MRPS33 knockdown."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

R = A / "results"
N = json.loads((A / "numbers.json").read_text())
K = json.loads((R / "k562_summary.json").read_text())
O = json.loads((R / "orion_summary.json").read_text())
X = json.loads((R / "xaira_summary.json").read_text())
SEED, FREE, SELF, SSU = PAL["magenta"], PAL["blue"], PAL["ink2"], PAL["blue_light"]
rng = np.random.default_rng(7)
fig = new_figure(height_mm=116)

# ---------------------------------------------------------------- A: the site
ax = mm_axes(fig, 6, 66, 104, 44)
ax.set_xlim(-8, 31)
ax.set_ylim(-0.7, 5.7)
ax.axis("off")
seed = pd.read_csv(R / "seed_sites.tsv", sep="\t")
gA = seed[(seed.gene == "GMIP") & (seed.guide == "A") & (seed.locus == "MRPS33")].iloc[0]
p2A = seed[seed.pair.str.contains("PDLIM2_P2") & (seed.guide == "A") & (seed.locus == "MRPS33")].iloc[0]
mB = seed[(seed.gene == "MRPS33") & (seed.guide == "B") & (seed.locus == "MRPS33")].iloc[0]
# genomic strand of the site: GMIP site (20 nt) + PAM, then the base after, so the PDLIM2 site (shifted by 1) fits too
genomic = gA.site + gA.pam + p2A.pam[-1]
assert genomic[1:21] == p2A.site and genomic[21:24] == p2A.pam, (genomic, p2A.site, p2A.pam)
rows = [("promoter", "MRPS33 promoter", genomic, 0, None),
        ("MRPS33 guide", "MRPS33 guide B", mB.spacer, 0, None),
        ("GMIP guide A", "GMIP guide A", gA.spacer, 0, int(gA.seed_len)),
        ("PDLIM2 P2 guide A", "PDLIM2 P2 guide A", p2A.spacer, 1, int(p2A.seed_len))]
x0, dx = 6.0, 0.98
ys = [4.15, 3.1, 2.15, 1.2]
# promoter line to scale (-60 to +60 bp), start site arrow, site box, zoom lines
bp0, bp1, X0, X1 = -60, 60, -7.0, 30.5


def bx(bp):
    return X0 + (bp - bp0) / (bp1 - bp0) * (X1 - X0)


rel = int(gA.rel_tss)
ax.plot([X0, X1], [5.25, 5.25], color=INK, lw=0.8)
ax.add_patch(FancyArrowPatch((bx(0), 5.25), (bx(0) + 2.2, 5.62), arrowstyle="-|>", mutation_scale=5, color=INK, lw=0.6,
                             connectionstyle="angle,angleA=0,angleB=90,rad=0"))
ax.text(bx(0) + 2.5, 5.62, "TSS", ha="left", va="center", fontsize=6)
# drawn in transcript orientation: the protospacer runs rel-19 .. rel and the PAM rel+1 .. rel+3
s_lo, s_hi = bx(rel - 19.5), bx(rel + 3.5)
ax.add_patch(Rectangle((s_lo, 5.12), s_hi - s_lo, 0.26, color=PAL["mid"], lw=0))
ax.text((s_lo + s_hi) / 2, 5.45, f"−{abs(rel - 19)} to −{abs(rel + 3)} bp", ha="center", va="bottom", fontsize=6)
ax.text(X0, 5.45, gene("MRPS33"), ha="left", va="bottom", fontsize=6)
for xs, xe in [(s_lo, x0 - 0.5 * dx), (s_hi, x0 + 23.5 * dx)]:
    ax.plot([xs, xe], [5.1, 4.55], color=PAL["mid"], lw=0.5)
for (key, lab, sq, off, k), y in zip(rows, ys):
    parts = lab.split(" ", 1)
    ax.text(x0 - 1.0, y, gene(parts[0]) + " " + parts[1], ha="right", va="center", fontsize=6.5)
    for i, ch in enumerate(sq):
        x = x0 + (i + off) * dx
        if key != "promoter" and genomic[i + off] != ch:
            ax.add_patch(Rectangle((x - 0.5 * dx, y - 0.32), dx, 0.64, color=PAL["light"], lw=0))
        ax.text(x, y, ch, ha="center", va="center", fontsize=6.5)
    if k:
        ax.add_patch(Rectangle((x0 + (off + 20 - k - 0.5) * dx, y - 0.36), k * dx, 0.72, fill=False, ec=SEED, lw=0.9))
ax.add_patch(Rectangle((x0 + 19.5 * dx, ys[0] - 0.36), 3 * dx, 0.72, fill=False, ec=INK, lw=0.6, ls=(0, (2, 1.5))))
ax.text(x0 + 24.3 * dx, ys[0], "PAM", ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((x0 + 0.5 * dx, -0.2), 1.6 * dx, 0.36, fill=False, ec=SEED, lw=0.9))
ax.text(x0 + 2.6 * dx, -0.02, "seed (PAM-proximal exact match)", ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((x0 + 16.5 * dx, -0.2), 1.6 * dx, 0.36, color=PAL["light"], lw=0))
ax.text(x0 + 18.6 * dx, -0.02, "mismatch", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=-2)

# ---------------------------------------------------------------- B: resemblance to small-subunit knockdowns
ax = mm_axes(fig, 126, 70, 42, 38)
style_axes(ax)
mr = pd.read_csv(R / "k562_mean_r_to_mrps.tsv", sep="\t")
bins = np.linspace(-0.4, 0.8, 49)
ax.hist(mr[~mr.is_mrps].mean_r_mrps, bins=bins, color=PAL["mid"], lw=0, label="other knockdowns")
ax.hist(mr[mr.is_mrps].mean_r_mrps, bins=bins, color=FREE, lw=0, label="MRPS knockdowns")
ax.set_yscale("log")
ax.set_ylim(0.7, 3000)
g = N["k562"]["meanr_gmip"]
ax.annotate(gene("GMIP"), xy=(K["meanr_GMIP"], 1.2), xytext=(K["meanr_GMIP"] - 0.02, 60), ha="center", fontsize=6,
            arrowprops=dict(arrowstyle="-|>", color=SEED, lw=0.7, mutation_scale=5))
ax.set_xlabel("Mean r with MRPS knockdowns")
ax.set_ylabel("Knockdowns")
ax.set_xlim(-0.4, 0.8)
ax.legend(loc="upper left", fontsize=6, handlelength=0.8, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-10, dy_mm=2)

# ---------------------------------------------------------------- C: MRPS33 mRNA across all K562 knockdowns
ax = mm_axes(fig, 14, 12, 32, 40)
style_axes(ax)
z = pd.read_csv(R / "k562_mrps33_by_perturbation.tsv", sep="\t").sort_values(["mrps33_z", "gene"]).reset_index(drop=True)
z["rank"] = np.arange(1, len(z) + 1)
ax.plot(z["rank"], z.mrps33_z, color=PAL["mid"], lw=1.0, zorder=1)
s = z[z.ssu & (z.gene != "MRPS33")]
ax.scatter(s["rank"], s.mrps33_z, s=7, color=FREE, lw=0, zorder=2, label="other 28S subunits")
for gname, c, mk in [("MRPS33", SELF, "D"), ("GMIP", SEED, "o")]:
    r = z[z.gene == gname].iloc[0]
    ax.scatter([r["rank"]], [r.mrps33_z], s=14, color=c, marker=mk, lw=0, zorder=3)
r = z[z.gene == "GMIP"].iloc[0]
ax.text(r["rank"] * 1.9, r.mrps33_z - 0.06, gene("GMIP"), ha="left", va="center", fontsize=6)
r = z[z.gene == "MRPS33"].iloc[0]
ax.text(r["rank"] * 0.9, r.mrps33_z + 0.13, gene("MRPS33"), ha="left", va="center", fontsize=6)
ax.set_xscale("log")
ax.set_xlim(0.7, 2.2e4)
ylo = min(-1.0, np.floor((z.mrps33_z.min() - 0.05) * 20) / 20)  # y limits from the data, so no knockdown is cut off
yhi = max(0.9, np.ceil((z.mrps33_z.max() + 0.02) * 20) / 20)
assert z.mrps33_z.between(ylo, yhi).all(), "a knockdown falls outside the y limits"
ax.set_ylim(ylo, yhi)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlabel("Rank of knockdown (K562)")
ax.set_ylabel(f"{gene('MRPS33')} mRNA (z)")
ax.legend(loc="upper left", fontsize=6, handlelength=0.8, borderaxespad=0.1)
panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=2)

# ---------------------------------------------------------------- D: four cell lines
ax = mm_axes(fig, 56, 12, 32, 40)
style_axes(ax)
R1 = pd.read_csv(R / "rpe1_mrps33_by_perturbation.tsv", sep="\t")
cols = []
k_ssu = z[z.ssu & (z.gene != "MRPS33")].mrps33_z.values
r_ssu = R1[R1.ssu & (R1.gene != "MRPS33")].mrps33_z.values
cols.append(("K562", k_ssu, N["k562"]["z_mrps33_self"], K["z_GMIP_MRPS33"]))
cols.append(("RPE1", r_ssu, json.loads((R / "rpe1_summary.json").read_text())["MRPS33_z_self"],
             json.loads((R / "rpe1_summary.json").read_text())["MRPS33_z_GMIP"]))
for cell, lab in [("hek293t", "HEK293T"), ("hct116", "HCT116")]:
    d = O[cell]
    v = np.array([x[1] for x in d["mrps33_under_ssu"] if x[0] != "MRPS33"])
    cols.append((lab, v, d["MRPS33"]["self_log2fc"], d["MRPS33"]["gmip_log2fc"]))
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(1.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
for i, (lab, v, selfv, gv) in enumerate(cols):
    ax.scatter(i + rng.uniform(-0.22, 0.22, len(v)), v, s=5, color=SSU, lw=0, zorder=2)
    if selfv is not None:
        ax.scatter([i], [selfv], s=13, marker="D", color=SELF, lw=0, zorder=3)
    ax.scatter([i], [gv], s=16, color=SEED, lw=0, zorder=4)
ax.set_xticks(range(len(cols)))
ax.set_xticklabels([c[0] for c in cols], rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(cols) - 0.4)
ax.set_ylim(-1.45, 0.6)
ax.text(0.5, 0.57, "z", ha="center", va="top", fontsize=6)
ax.text(2.5, 0.57, "log2 FC", ha="center", va="top", fontsize=6)
ax.set_ylabel(f"{gene('MRPS33')} change")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SEED, ms=3.5, label=gene("GMIP")),
                   Line2D([], [], marker="D", ls="", color=SELF, ms=3, label=gene("MRPS33")),
                   Line2D([], [], marker="o", ls="", color=SSU, ms=2.5, label="other 28S")],
          loc="lower left", fontsize=6, handletextpad=0.1, borderaxespad=0.1, ncol=1)
panel_letter(fig, ax, "D", dx_mm=-12, dy_mm=2)

# ---------------------------------------------------------------- E, F: same-site guide pairs and growth
labs = [("MRPS33 pair", SELF), ("GMIP pair", SEED), ("PDLIM2 P2", SEED), ("PDLIM2 P1", FREE)]
kp = K["pairs"]
k_vals = [kp["5262_MRPS33_P1P2_ENSG00000090263"]["mrps33_z"], kp["3421_GMIP_P1P2_ENSG00000089639"]["mrps33_z"],
          kp["6187_PDLIM2_P2_ENSG00000120913"]["mrps33_z"], kp["6186_PDLIM2_P1_ENSG00000120913"]["mrps33_z"]]
h_vals = [X["MRPS33"]["MRPS33"], X["GMIP"]["MRPS33"], X["PDLIM2_P2"]["MRPS33"], X["PDLIM2_P1"]["MRPS33"]]
gro = json.loads((R / "tables_summary.json").read_text())["growth"]
g_vals = [gro["MRPS33_+_140714704.23-P1P2|MRPS33_-_140714768.23-P1P2"]["dual_mean"],
          gro["GMIP_+_19754312.23-P1P2|GMIP_+_19754405.23-P1P2"]["dual_mean"],
          gro["PDLIM2_-_22436657.23-P2|PDLIM2_-_22436722.23-P2"]["dual_mean"],
          gro["PDLIM2_+_22446866.23-P1|PDLIM2_-_22446840.23-P1"]["dual_mean"]]
yy = np.arange(len(labs))[::-1]
specs = [(114, k_vals, f"{gene('MRPS33')}\nK562 (z)", (-1.0, 0.2), "E"),
         (132, h_vals, f"{gene('MRPS33')}\nHCT116 (log2)", (-1.8, 0.2), None),
         (154, g_vals, "Growth\nK562 (γ)", (-0.7, 0.1), "F")]
for x_mm, vals, xl, xlim, letter in specs:
    ax = mm_axes(fig, x_mm, 14, 13, 38)
    style_axes(ax)
    ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
    for y, v, (lab, c) in zip(yy, vals, labs):
        ax.barh(y, v, height=0.62, color=c, lw=0)
    ax.set_yticks(yy)
    if x_mm == 114:
        ax.set_yticklabels([gene(l.split()[0]) + " " + l.split()[1] for l, _ in labs])
    else:
        ax.set_yticklabels([])
    ax.set_xlim(*xlim)
    ax.set_ylim(-0.6, len(labs) - 0.4)
    ax.set_xlabel(xl, fontsize=6)
    ax.tick_params(axis="x", labelsize=5.5)
    if letter:
        panel_letter(fig, ax, letter, dx_mm=-19 if letter == "E" else -5, dy_mm=2)

audit_text(fig)
save(fig, str(A / "figures" / "fig1"))
site_dir = A.parents[1] / "site" / "assets" / "figures" / "gmip-guide-mrps33"
site_dir.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig1.png", site_dir / "fig1.png")
print("fig1 written")
