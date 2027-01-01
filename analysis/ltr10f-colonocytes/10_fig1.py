"""Figure 1: LTR10F is more accessible in normal colonocytes than in colorectal tumor cells within one study, and no
less accessible across laboratories (step 10).

Reads results/ tables and numbers.json; writes figures/fig1.{pdf,png} and site/assets/figures/ltr10f-colonocytes/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
NUM = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "ltr10f-colonocytes" / "fig1.png"
C_N, C_P, C_T = PAL["blue"], PAL["violet"], PAL["magenta"]

dv = pd.read_csv(RES / "donor_values.tsv", sep="\t")
dv["y"] = np.log2(dv.N_LTR10F)
ct = pd.read_csv(RES / "contrasts.tsv", sep="\t").set_index("name")
qm = pd.read_csv(RES / "quality_matched.tsv", sep="\t").set_index("name")
mp = pd.read_csv(RES / "mappable.tsv", sep="\t")
loo = pd.read_csv(RES / "leave_one_out.tsv", sep="\t")
sf = pd.read_csv(RES / "subfamilies.tsv", sep="\t")
cp = pd.read_csv(RES / "copy_table.tsv", sep="\t")

fig = new_figure(height_mm=134)


def strip(ax, pops, labels, colors, gap_after=()):
    """Donor dots and the donor mean for each population; returns x positions."""
    xs, x = [], 0.0
    for i, p in enumerate(pops):
        v = dv[dv["pop"] == p].sort_values("donor").y.to_numpy()
        n = len(v)
        off = (np.arange(n) - (n - 1) / 2) * min(0.12, 0.5 / max(n, 1))
        ax.scatter(x + off, v, s=7, color=colors[i], edgecolor="none", zorder=3, clip_on=False)
        ax.plot([x - 0.28, x + 0.28], [v.mean()] * 2, color=INK, lw=0.8, zorder=4)
        xs.append(x)
        x += 1.0 + (0.6 if p in gap_after else 0.0)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlim(xs[0] - 0.6, xs[-1] + 0.6)
    return xs


# ------------------------------------------------------------------ A: one study, along the crypt axis and into tumors
axA = mm_axes(fig, 16, 84, 84, 40)
style_axes(axA, grid=True)
popsA = ["N_stem", "N_TA", "N_prog", "N_immcol", "N_col", "NFAP_col", "P_epi", "T_stem", "T_TA", "T"]
labA = ["Stem", "TA", "Progenitor", "Immature col.", "Colonocyte", "Colonocyte", "Epithelium", "Stem-like",
        "TA-like", "Epithelium"]
colA = [C_N] * 6 + [C_P] + [C_T] * 3
xs = strip(axA, popsA, labA, colA, gap_after=("N_col", "NFAP_col", "P_epi"))
axA.set_ylabel("LTR10F accessibility\n(log2, relative to promoters)")
ylo, yhi = axA.get_ylim()
for x0, x1, t in ((xs[0], xs[4], "Normal donors"), (xs[5], xs[5], "FAP\nunaffected"), (xs[6], xs[6], "Polyps"),
                  (xs[7], xs[9], "Carcinomas")):
    axA.text((x0 + x1) / 2, yhi + (yhi - ylo) * 0.04, t, ha="center", va="bottom", fontsize=6)
axA.set_ylim(ylo, yhi)
panel_letter(fig, axA, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: other laboratories
axB = mm_axes(fig, 117, 84, 52, 40)
style_axes(axB, grid=True)
popsB = ["G273_stem", "G273_early", "G273_col", "G184_col", "TCGA_mal"]
dv.loc[dv["pop"] == "G184_col", "pop"] = "G184_col"
labB = ["Stem", "Early col.", "Colonocyte", "Colonocyte", "Malignant"]
xsB = strip(axB, popsB, labB, [C_N] * 4 + [C_T], gap_after=("G273_col", "G184_col"))
ylo, yhi = axB.get_ylim()
for x0, x1, t in ((xsB[0], xsB[2], "Ascending colon,\n15 donors"), (xsB[3], xsB[3], "Transverse\ncolon"),
                  (xsB[4], xsB[4], "TCGA colon\ncancers")):
    axB.text((x0 + x1) / 2, yhi + (yhi - ylo) * 0.04, t, ha="center", va="bottom", fontsize=6)
axB.set_ylim(ylo, yhi)
axB.set_ylabel("LTR10F accessibility\n(log2, relative to promoters)")
panel_letter(fig, axB, "B", dx_mm=-12)

# ------------------------------------------------------------------ C: robustness of tumor minus colonocyte
axC = mm_axes(fig, 46, 10, 38, 48)
style_axes(axC)
rows = [("Primary (promoter-normalized)", ct.loc["T_vs_Ncol_norm_F", ["est", "lo", "hi"]]),
        ("Genome background", ct.loc["T_vs_Ncol_raw_F", ["est", "lo", "hi"]]),
        ("Local flanks, 5-25 kb", ct.loc["T_vs_Ncol_local_F", ["est", "lo", "hi"]]),
        ("Cells matched on quality", qm.loc["T_vs_Ncol_norm_F_quality_matched", ["est", "lo", "hi"]]),
        ("Uniquely mappable copies", mp[(mp.copies == "umap_ge_0.9") & (mp.pop_a == "T")].iloc[0][["est", "lo", "hi"]]),
        ("Tumor stem and TA cells", ct.loc["Tstrict_vs_Ncol_norm_F", ["est", "lo", "hi"]]),
        ("FAP colonocytes as normal", ct.loc["T_vs_NFAPcol_norm_F", ["est", "lo", "hi"]]),
        ("Leave one donor out (range)", pd.Series({"est": np.nan, "lo": loo.est.min(), "hi": loo.est.max()})),
        ("TCGA vs ascending colon", ct.loc["TCGA_vs_G273col_norm_F", ["est", "lo", "hi"]]),
        ("TCGA vs ascending, local flanks", ct.loc["TCGA_vs_G273col_local_F", ["est", "lo", "hi"]]),
        ("TCGA vs transverse colon", ct.loc["TCGA_vs_G184col_norm_F", ["est", "lo", "hi"]]),
        ("TCGA vs transverse, local flanks", ct.loc["TCGA_vs_G184col_local_F", ["est", "lo", "hi"]]),
        ("LTR10A, primary", ct.loc["T_vs_Ncol_norm_A", ["est", "lo", "hi"]])]
for i, (lab, r) in enumerate(rows):
    y = len(rows) - 1 - i
    col = PAL["ink2"] if lab.startswith("LTR10A") else (C_T if lab.startswith("TCGA") else INK)
    axC.plot([r["lo"], r["hi"]], [y, y], color=col, lw=0.8, solid_capstyle="butt")
    if np.isfinite(r["est"]):
        axC.scatter([r["est"]], [y], s=9, color=col, zorder=3, edgecolor="none")
axC.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
axC.axvline(-0.32, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axC.set_yticks(range(len(rows)))
axC.set_yticklabels([r[0] for r in rows][::-1])
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_ylim(-0.7, len(rows) - 0.3)
axC.set_xlabel("Tumor minus colonocyte (log2)")
panel_letter(fig, axC, "C", dx_mm=-42, dy_mm=10)

# ------------------------------------------------------------------ D: all LTR subfamilies
axD = mm_axes(fig, 98, 10, 32, 48)
style_axes(axD)
v = sf["T_vs_N_col"].to_numpy()
bins = np.linspace(np.floor(v.min() * 4) / 4, np.ceil(v.max() * 4) / 4, 36)
axD.hist(v, bins=bins, color=PAL["mid2"], edgecolor="none", label=f"All LTR subfamilies ({len(sf)})")
erv1 = sf[(sf.family == "ERV1") & sf.n_copies.between(192, 768)]["T_vs_N_col"]
axD.hist(erv1, bins=bins, color=PAL["blue_light"], edgecolor="none", label=f"Size-matched ERV1 ({len(erv1)})")
top = axD.get_ylim()[1]
for s, col, dy in (("LTR10F", C_T, 0.92), ("LTR10A", PAL["violet"], 0.72)):
    x = float(sf.loc[sf.subfamily == s, "T_vs_N_col"].iloc[0])
    axD.plot([x, x], [0, top * dy], color=col, lw=0.9)
    axD.text(x + 0.06, top * dy, s, ha="left", va="top", fontsize=6)
axD.set_ylim(0, top * 1.12)
axD.set_xlabel("Tumor minus colonocyte (log2)")
axD.set_ylabel("Subfamilies")
axD.legend(loc="lower left", bbox_to_anchor=(-0.05, 1.0), fontsize=5.5, handlelength=1.0)
panel_letter(fig, axD, "D", dx_mm=-9, dy_mm=10)

# ------------------------------------------------------------------ E: copies
axE = mm_axes(fig, 142, 10, 27, 48)
style_axes(axE)
f = cp[cp.subfamily == "LTR10F"].copy()
pc = 0.01
x, y = np.log10(f.norm_N_col + pc), np.log10(f.norm_T + pc)
cls = np.select([f.open_N_col & ~f.open_T, f.open_T & ~f.open_N_col, f.open_N_col & f.open_T],
                ["n", "t", "b"], "x")
for k, col, lab in (("x", PAL["light"], "Closed in both"), ("b", PAL["violet_mid"], "Open in both"),
                    ("n", C_N, "Open in colonocytes only"), ("t", C_T, "Open in tumor only")):
    m = cls == k
    axE.scatter(x[m], y[m], s=4, color=col, edgecolor="none", label=f"{lab} ({int(m.sum())})", zorder=3)
lim = [min(x.min(), y.min()) - 0.1, max(x.max(), y.max()) + 0.1]
axE.plot(lim, lim, color=PAL["mid"], lw=0.5, zorder=1)
nm = pd.read_csv(RES / "named_copies.tsv", sep="\t")
for gname, d in nm.groupby("gene"):  # copies nearest ATG12 and XRCC4, CRISPRi-validated targets in Ivancevic et al.
    g = f.set_index("copy_id").loc[d.copy_id]
    gx, gy = np.log10(g.norm_N_col + pc), np.log10(g.norm_T + pc)
    axE.scatter(gx, gy, s=14, facecolor="none", edgecolor=INK, lw=0.5, zorder=4)
    axE.text(gx.max() + 0.12, gy.max(), gname, fontsize=5.5, style="italic", va="center", ha="left", zorder=5)
axE.set_xlim(lim)
axE.set_ylim(lim)
axE.set_xlabel("Colonocytes (log10)")
axE.set_ylabel("Tumor epithelium (log10)")
axE.legend(loc="lower left", bbox_to_anchor=(-0.08, 1.0), fontsize=5.5, handletextpad=0.1, borderaxespad=0.2)
panel_letter(fig, axE, "E", dx_mm=-9, dy_mm=10)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("fig1 written")
