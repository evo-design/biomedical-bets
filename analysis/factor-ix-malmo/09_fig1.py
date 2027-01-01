"""Figure 1: the Malmo G allele raises factor IX only as read by Olink antibodies, the Olink signal (not the SomaScan one)
shares its variant with venous thromboembolism, and drug-target Mendelian randomization built on Olink depends wholly on
rs6048 for its protective sign. Reads results/ and numbers.json
only; writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, RES, SITE  # noqa: E402
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402
from matplotlib.patches import FancyArrow, FancyBboxPatch, Patch, Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory as blend  # noqa: E402

num = json.load(open(HERE / "numbers.json"))
ae = pd.read_csv(RES / "assay_effects.tsv", sep="\t")
cp = pd.read_csv(RES / "cross_platform.tsv", sep="\t")
mr = pd.read_csv(RES / "mr.tsv", sep="\t").set_index("key")
C_OL, C_SO, C_ACT, C_HI = PAL["sage"], PAL["dusty"], PAL["violet"], PAL["magenta"]
fig = new_figure(height_mm=79)


def ylab(ax, y, s):
    ax.text(-0.04, y, s, ha="right", va="center", fontsize=6, transform=blend(ax.transAxes, ax.transData))


# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 1, 4, 40, 72)
axA.set_xlim(0, 40)
axA.set_ylim(0, 72)
axA.axis("off")
doms = [("Gla", 2, 5.5, PAL["light"]), ("EGF1", 7.5, 5.5, PAL["light"]), ("EGF2", 13, 5.5, PAL["light"]),
        ("AP", 18.5, 5, PAL["magenta_light"]), ("Protease", 23.5, 14, PAL["light"])]
for lab, x0, w, col in doms:
    axA.add_patch(FancyBboxPatch((x0, 62), w, 4.5, boxstyle="round,pad=0,rounding_size=0.8", fc=col, ec=PAL["ink2"],
                                 lw=0.5))
    axA.text(x0 + w / 2, 64.25, lab, ha="center", va="center", fontsize=5.5)
axA.text(19.75, 68.5, "Factor IX", ha="center", va="bottom", fontsize=6.5)
axA.plot([21, 21], [60.5, 62], color=C_HI, lw=1.2)
axA.text(21, 59.5, "Thr148Ala (rs6048)", ha="center", va="top", fontsize=6)
axA.text(36.5, 51.5, "G allele", ha="center", va="bottom", fontsize=6)
rows = [(43, "Olink antibody pair", C_OL, 1), (32, "SomaScan aptamer", C_SO, 0), (21, "Clotting activity", C_ACT, -1),
        (10, "Venous thromboembolism", PAL["ink2"], -1)]
for y, lab, col, d in rows:
    axA.text(2, y + 4.2, lab, ha="left", va="bottom", fontsize=6.5)
    if lab.startswith("Olink"):
        for x0 in (6, 12):
            axA.plot([x0, x0], [y - 2, y + 1], color=col, lw=1.2)
            axA.plot([x0, x0 - 2], [y + 1, y + 3], color=col, lw=1.2)
            axA.plot([x0, x0 + 2], [y + 1, y + 3], color=col, lw=1.2)
    elif lab.startswith("SomaScan"):
        t = np.linspace(0, 1, 60)
        axA.plot(4 + 12 * t, y + 1.2 * np.sin(2 * np.pi * 3 * t), color=col, lw=1.2)
    elif lab.startswith("Clotting"):
        for i, x0 in enumerate((4, 8.5, 13)):
            axA.add_patch(Rectangle((x0, y - 1), 3.2, 2, fc=col, ec="none"))
    else:
        axA.plot([4, 16], [y, y], color=col, lw=1.0)
        axA.add_patch(FancyBboxPatch((8.5, y - 1.2), 3, 2.4, boxstyle="round,pad=0,rounding_size=1.1", fc=PAL["red"],
                                     ec="none"))
    if d == 0:
        axA.plot([33.5, 39.5], [y, y], color=col, lw=1.6, solid_capstyle="butt")
    else:
        axA.add_patch(FancyArrow(36.5, y - 3.5 * d, 0, 7 * d, width=1.4, head_width=3.6, head_length=2.6,
                                 length_includes_head=True, color=col, lw=0))
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=-3)

# ------------------------------------------------------------------ B: rs6048-G effect on factor IX by assay
axB = mm_axes(fig, 70, 9, 30, 66)
style_axes(axB)
order = [("Olink", "UK Biobank (UKB-PPP)", "UK Biobank"), ("Olink", "FinnGen", "FinnGen"), ("Olink", "Iceland", "Iceland"),
         ("Olink", "Framingham, non-Hispanic White", "Framingham, White"),
         ("Olink", "WHI, African American", "WHI, African American"),
         ("SomaScan", "Iceland (aptamer 5307-12)", "Iceland, 5307-12"),
         ("SomaScan", "FinnGen (aptamer 5307-12)", "FinnGen, 5307-12"),
         ("SomaScan", "FinnGen (aptamer 4876-32)", "FinnGen, 4876-32"),
         ("Clotting activity", "NEO (Netherlands)", "NEO, Netherlands")]
col = {"Olink": C_OL, "SomaScan": C_SO, "Clotting activity": C_ACT}
y = len(order) + 3.2
ypos, heads = [], []
for i, (plat, coh, lab) in enumerate(order):
    if i == 0 or order[i - 1][0] != plat:
        y -= 1.3
        heads.append((y + 0.05, plat))
    y -= 1
    ypos.append(y)
    a = ae[(ae["platform"] == plat) & (ae["cohort"] == coh)].iloc[0]
    axB.errorbar([a["beta"]], [y], xerr=[[a["beta"] - a["lo"]], [a["hi"] - a["beta"]]], fmt="o", ms=3.0,
                 color=col[plat], mfc=col[plat], mec=col[plat], elinewidth=0.7, capsize=0, zorder=3)
    ylab(axB, y, lab)
for yy, plat in heads:
    ylab(axB, yy, {"Olink": "Olink", "SomaScan": "SomaScan", "Clotting activity": "Clotting activity"}[plat] + ":")
axB.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
axB.set_xlim(-0.15, 0.6)
axB.set_xticks([0, 0.2, 0.4, 0.6])
axB.set_xticklabels(["0", "0.2", "0.4", "0.6"])
axB.set_ylim(min(ypos) - 0.8, max(ypos) + 1.7)
axB.set_yticks([])
axB.spines["left"].set_visible(False)
axB.set_xlabel("Factor IX per G allele (SD)")
panel_letter(fig, axB, "B", dx_mm=-30, dy_mm=0.5)

# ------------------------------------------------------------------ C: Olink against SomaScan for every factor IX pQTL
axC = mm_axes(fig, 113, 47, 25, 26)
style_axes(axC)
lim = (-0.15, 0.4)
axC.plot(lim, lim, color=PAL["mid"], lw=0.6, ls=(0, (2, 2)), zorder=0)
axC.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
axC.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
oth = cp[cp["rsid"] != "rs6048"]
axC.scatter(oth["olink"], oth["somascan"], s=9, color=PAL["ink2"], lw=0, zorder=3, label="Other factor IX pQTLs")
m = cp[cp["rsid"] == "rs6048"].iloc[0]
axC.scatter([m["olink"]], [m["somascan"]], s=14, color=C_HI, lw=0, zorder=4, label="rs6048")
axC.set_xlim(lim)
axC.set_ylim(lim)
axC.set_xticks([0, 0.2, 0.4])
axC.set_yticks([0, 0.2, 0.4])
axC.set_xticklabels(["0", "0.2", "0.4"])
axC.set_yticklabels(["0", "0.2", "0.4"])
axC.set_xlabel("Olink, UK (SD)")
axC.set_ylabel("SomaScan, Iceland (SD)")
axC.text(m["olink"], m["somascan"] + 0.04, "rs6048", ha="center", va="bottom", fontsize=6)
panel_letter(fig, axC, "C", dx_mm=-10, dy_mm=0.5)

# ------------------------------------------------------------------ D: colocalization with venous thromboembolism
co = pd.read_csv(RES / "coloc.tsv", sep="\t")
axD = mm_axes(fig, 150, 47, 21, 26)
style_axes(axD)
assays = [("Olink", "Olink", C_OL), ("SomaScan 5307-12", "5307-12", C_SO), ("SomaScan 4876-32", "4876-32", C_SO)]
for i, (a, lab, c) in enumerate(assays):
    for dx, ep, filled in [(-0.19, "I9_VTE", True), (0.19, "I9_PULMEMB", False)]:
        h4 = co[(co["pqtl"] == a) & (co["outcome"] == ep)]["H4"].iloc[0]
        axD.bar([i + dx], [h4], width=0.36, color=c if filled else "white", edgecolor=c, lw=0.7)
axD.set_xticks(range(len(assays)))
axD.set_xticklabels([x[1] for x in assays], rotation=35, ha="right", rotation_mode="anchor")
axD.set_xlim(-0.6, len(assays) - 0.4)
axD.set_ylim(0, 1.0)
axD.set_yticks([0, 0.5, 1])
axD.set_yticklabels(["0", "0.5", "1"])
axD.set_ylabel("Shared-signal probability")
axD.legend(handles=[Patch(fc=PAL["ink2"], ec=PAL["ink2"], lw=0.7, label="VTE"),
                    Patch(fc="white", ec=PAL["ink2"], lw=0.7, label="PE")],
           loc="upper right", bbox_to_anchor=(1.08, 1.06), fontsize=6, handlelength=0.8)
panel_letter(fig, axD, "D", dx_mm=-9, dy_mm=0.5)

# ------------------------------------------------------------------ E: Mendelian randomization
axE = mm_axes(fig, 143, 9, 28, 27)
style_axes(axE)
rowsE = [("wald_rs6048", "rs6048 only", C_OL), ("ivw_GBR_FIN", "Both signals", C_OL),
         ("cond_rs12008759_GBR_FIN", "Second signal, LD GBR/FIN", C_OL),
         ("cond_rs12008759_EUR_EUR", "Second signal, LD EUR", C_OL),
         ("cond_rs12008759_CEU_FIN", "Second signal, LD CEU/FIN", C_OL),
         ("wald_rs6048_activity", "rs6048, clotting activity", C_ACT)]
yE = [6.8, 5.8, 4.4, 3.4, 2.4, 1.0]
for (k, lab, c), yy in zip(rowsE, yE):
    o = mr.loc[k]
    axE.errorbar([o["OR"]], [yy], xerr=[[o["OR"] - o["OR_lo"]], [o["OR_hi"] - o["OR"]]], fmt="o", ms=3.0, color=c,
                 mfc=c, mec=c, elinewidth=0.7, capsize=0, zorder=3)
    ylab(axE, yy, lab)
axE.axvline(1, color=PAL["mid"], lw=0.5, zorder=0)
axE.set_xscale("log")
axE.set_xlim(0.6, 12)
axE.set_xticks([1, 3, 10])
axE.set_xticklabels(["1", "3", "10"])
axE.minorticks_off()
axE.set_ylim(0.4, 7.4)
axE.set_yticks([])
axE.spines["left"].set_visible(False)
axE.set_xlabel("VTE odds ratio per SD")
panel_letter(fig, axE, "E", dx_mm=-33, dy_mm=0.5)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1.pdf, figures/fig1.png and the site copy")
