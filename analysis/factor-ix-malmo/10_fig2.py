"""Figure 2: in the F9 region the Olink and thrombosis signals peak at rs6048 while SomaScan does not; the G allele lowers
venous thromboembolism in every large study; conditioned on each other, rs6048 carries the Olink signal and the second
signal carries SomaScan; and a published Olink table lists betas for the reference allele. Reads results/ and
numbers.json only; writes figures/fig2.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, RES, RS2, RS6048, SITE  # noqa: E402
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.transforms import blended_transform_factory as blend  # noqa: E402

num = json.load(open(HERE / "numbers.json"))
reg = pd.read_csv(RES / "region.tsv", sep="\t")
vf = pd.read_csv(RES / "vte_finngen.tsv", sep="\t")
pub = pd.read_csv(RES / "vte_published.tsv", sep="\t")
jz = pd.read_csv(RES / "joint_pqtl.tsv", sep="\t").set_index("assay")
cc = pd.read_csv(RES / "cai_coding.tsv", sep="\t")
C_OL, C_SO, C_HI, C_2 = PAL["sage"], PAL["dusty"], PAL["magenta"], PAL["blue"]
fig = new_figure(height_mm=62)


def ylab(ax, y, s):
    ax.text(-0.04, y, s, ha="right", va="center", fontsize=6, transform=blend(ax.transAxes, ax.transData))


# ------------------------------------------------------------------ A: regional association, FinnGen
tracks = [("Olink", "Olink factor IX", C_OL), ("SomaScan 5307-12", "SomaScan 5307-12", C_SO),
          ("VTE (FinnGen R12)", "VTE", PAL["ink2"])]
axs = []
for i, (t, lab, c) in enumerate(tracks):
    ax = mm_axes(fig, 12, 41 - i * 15.5, 46, 12)
    style_axes(ax)
    d = reg[reg["track"] == t]
    ax.scatter(d["pos"] / 1e6, d["mlog10p"], s=1.2, color=c, lw=0, rasterized=False)
    for v, col in [(RS6048, C_HI), (RS2, C_2)]:
        ax.axvline(v["pos"] / 1e6, color=col, lw=0.6, ls=(0, (2, 1.5)), zorder=0)
    top = d["mlog10p"].max()
    ax.set_ylim(0, {"Olink": 9, "SomaScan 5307-12": 9, "VTE (FinnGen R12)": 16}[t])
    ax.set_yticks({"Olink": [0, 4, 8], "SomaScan 5307-12": [0, 4, 8], "VTE (FinnGen R12)": [0, 8, 16]}[t])
    ax.set_xlim(139.35, 139.75)
    ax.text(0.02, 0.98, lab, transform=ax.transAxes, ha="left", va="top", fontsize=6)
    if i < len(tracks) - 1:
        ax.set_xticklabels([])
    axs.append(ax)
axs[1].set_ylabel("−log10 P")
axs[-1].set_xlabel("Chromosome X position (Mb)")
axs[0].text(RS6048["pos"] / 1e6 - 0.004, 9.3, "rs6048", ha="right", va="bottom", fontsize=6)
axs[0].text(RS2["pos"] / 1e6 + 0.004, 9.3, "rs12008759", ha="left", va="bottom", fontsize=6)
panel_letter(fig, axs[0], "A", dx_mm=-11, dy_mm=2.5)

# ------------------------------------------------------------------ B: rs6048-G and venous thromboembolism
axB = mm_axes(fig, 83, 9, 21, 44)
style_axes(axB)
rowsB = [(r["beta"], r["se"], lab) for lab, r in
         [("FinnGen, VTE", vf[(vf["endpoint"] == "I9_VTE") & (vf["rsid"] == "rs6048")].iloc[0]),
          ("FinnGen, PE", vf[(vf["endpoint"] == "I9_PULMEMB") & (vf["rsid"] == "rs6048")].iloc[0])]]
lab_pub = {"GCST009097": "Klarin 2019", "GCST90244158": "Thibord 2022, a", "GCST90797304": "Thibord 2022, b",
           "GCST90797305": "Thibord 2022, c"}
for _, p in pub.iterrows():
    rowsB.append((p["reportedBeta"], p["reportedStandardError"], lab_pub[p["studyId"]]))
for i, (b, s, lab) in enumerate(rowsB):
    yy = len(rowsB) - i
    axB.errorbar([np.exp(b)], [yy], xerr=[[np.exp(b) - np.exp(b - 1.96 * s)], [np.exp(b + 1.96 * s) - np.exp(b)]],
                 fmt="o", ms=3.0, color=PAL["ink2"], elinewidth=0.7, capsize=0)
    ylab(axB, yy, lab)
axB.axvline(1, color=PAL["mid"], lw=0.5, zorder=0)
axB.set_xlim(0.88, 1.01)
axB.set_xticks([0.9, 0.95, 1.0])
axB.set_xticklabels(["0.90", "0.95", "1"])
axB.set_ylim(0.4, len(rowsB) + 0.6)
axB.set_yticks([])
axB.spines["left"].set_visible(False)
axB.set_xlabel("Odds ratio per G allele")
panel_letter(fig, axB, "B", dx_mm=-22, dy_mm=2.5)

# ------------------------------------------------------------------ C: conditional z, FinnGen
axC = mm_axes(fig, 117, 13, 20, 40)
style_axes(axC)
assays = [("Olink", "Olink"), ("SomaScan 4876-32", "4876-32"), ("SomaScan 5307-12", "5307-12"),
          ("VTE (FinnGen R12)", "VTE")]
for i, (a, lab) in enumerate(assays):
    axC.bar([i - 0.19], [jz.loc[a, "z_joint_rs6048"]], width=0.36, color=C_HI, lw=0)
    axC.bar([i + 0.19], [jz.loc[a, "z_joint_rs12008759"]], width=0.36, color=C_2, lw=0)
axC.axhline(0, color=PAL["ink2"], lw=0.5)
for yy in (-1.96, 1.96):
    axC.axhline(yy, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axC.set_xticks(range(len(assays)))
axC.set_xticklabels([x[1] for x in assays], rotation=35, ha="right", rotation_mode="anchor")
axC.set_xlim(-0.6, len(assays) - 0.4)
axC.set_ylim(-8, 8)
axC.set_yticks([-8, -4, 0, 4])
axC.set_ylabel("Conditional z")
axC.legend(handles=[Patch(fc=C_HI, label="rs6048 G"), Patch(fc=C_2, label="rs12008759 A")], loc="upper left",
           bbox_to_anchor=(0.0, 1.04), fontsize=6, handlelength=0.8)
panel_letter(fig, axC, "C", dx_mm=-10, dy_mm=2.5)

# ------------------------------------------------------------------ D: Cai et al. Table S2 allele coding
axD = mm_axes(fig, 150, 13, 20, 40)
style_axes(axD)
c = cc[cc["status"] == "compared"]
lim = 1.7
axD.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
axD.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
axD.plot([-lim, lim], [-lim, lim], color=PAL["mid"], lw=0.6, ls=(0, (2, 2)), zorder=0)
axD.scatter(c["ukbppp_beta_alt"], c["cai_nhw_beta"], s=7, color=PAL["ink2"], lw=0, zorder=3)
r6 = num["cai_rs6048"]
axD.scatter([num["olink"]["ukbppp"]["beta"]], [r6["table_nhw"]], s=14, color=C_HI, lw=0, zorder=4)
axD.text(num["olink"]["ukbppp"]["beta"] + 0.1, r6["table_nhw"] - 0.05, "rs6048", ha="left", va="top", fontsize=6)
axD.set_xlim(-lim, lim)
axD.set_ylim(-lim, lim)
axD.set_xticks([-1, 0, 1])
axD.set_yticks([-1, 0, 1])
axD.set_xlabel("UK Biobank beta")
axD.set_ylabel("Published table beta")
panel_letter(fig, axD, "D", dx_mm=-10, dy_mm=2.5)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote figures/fig2.pdf, figures/fig2.png and the site copy")
