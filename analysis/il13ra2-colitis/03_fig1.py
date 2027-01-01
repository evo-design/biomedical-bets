"""Figure 1 for il13ra2-colitis: IL13RA2 RNA in healthy tissues and in ulcerative colitis colon.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and site/assets/figures/il13ra2-colitis/fig1.png.

    python3 -I analysis/il13ra2-colitis/03_fig1.py
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = REPO / "analysis" / "il13ra2-colitis"
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "il13ra2-colitis" / "fig1.png"
C_UC, C_HC, C_FLAT = PAL["magenta"], PAL["mid"], PAL["mid"]

N = json.load(open(HERE / "numbers.json"))
S = pd.read_csv(RES / "samples.tsv", sep="\t")
G = pd.read_csv(RES / "gtex_il13ra2.tsv", sep="\t")
PS = pd.read_csv(RES / "paired_sites.tsv", sep="\t")
rng = np.random.default_rng(7)

fig = new_figure(height_mm=66)
Y0, H = 11, 46

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 6, 40, 55)
axA.set_xlim(0, 10)
axA.set_ylim(0, 11)
axA.axis("off")
# tumor cell with surface IL-13Ra2 and a CAR T cell
axA.add_patch(Circle((2.2, 8.4), 1.3, facecolor=PAL["blue_light"], edgecolor="none"))
for ang in np.deg2rad([-40, 0, 40]):
    x0, y0 = 2.2 + 1.3 * np.cos(ang), 8.4 + 1.3 * np.sin(ang)
    axA.plot([x0, x0 + 0.45 * np.cos(ang)], [y0, y0 + 0.45 * np.sin(ang)], color=C_UC, lw=1.4, solid_capstyle="round")
axA.add_patch(Circle((7.9, 8.4), 1.0, facecolor=PAL["sage_light"], edgecolor="none"))
for dy in (-0.35, 0, 0.35):
    axA.plot([4.0, 6.9], [8.4 + dy, 8.4 + dy], color=INK, lw=0.5, alpha=0 if dy else 1)
axA.annotate("", xy=(4.05, 8.4), xytext=(6.85, 8.4), arrowprops=dict(arrowstyle="->", color=INK, lw=0.7))
axA.text(2.2, 6.8, "tumor cell", ha="center", va="top")
axA.text(7.9, 7.1, "CAR T cell or\nantibody", ha="center", va="top", linespacing=1.1)
axA.text(3.1, 9.9, "IL-13Rα2", ha="left", va="bottom")
# two colon biopsies: healthy (few marks) and inflamed (many marks)
for x0, n, lab in [(0.4, 3, "healthy colon"), (5.4, 22, "inflamed colitis")]:
    axA.add_patch(FancyBboxPatch((x0, 1.7), 4.2, 2.4, boxstyle="round,pad=0,rounding_size=0.5",
                                 facecolor=PAL["faint"], edgecolor=PAL["mid"], lw=0.5))
    for k in range(4):   # crypts
        axA.add_patch(FancyBboxPatch((x0 + 0.45 + k * 0.95, 2.6), 0.45, 1.5, boxstyle="round,pad=0,rounding_size=0.2",
                                     facecolor="white", edgecolor=PAL["mid"], lw=0.4))
    pts = rng.uniform([x0 + 0.25, 1.9], [x0 + 3.95, 3.9], size=(n, 2))
    axA.plot(pts[:, 0], pts[:, 1], ls="none", marker="o", ms=1.5, color=C_UC)
    axA.text(x0 + 2.1, 1.35, lab, ha="center", va="top")
axA.text(5.0, 5.0, f"{gene('IL13RA2')} RNA rises; surface\nprotein in colon untested", ha="center", va="center", linespacing=1.1)
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=-1)

# ------------------------------------------------------------------ B: GTEx healthy tissues, ranked
axB = mm_axes(fig, 53, Y0, 34, H)
style_axes(axB)
floor = 0.01
y = np.maximum(G.median_tpm.values, floor)
colon = G.tissue.str.startswith("Colon").values
axB.scatter(G["rank"][~colon], y[~colon], s=5, color=PAL["mid"], lw=0, zorder=2)
axB.scatter(G["rank"][colon], y[colon], s=12, color=PAL["blue"], lw=0, zorder=3)
axB.set_yscale("log")
axB.set_ylim(0.006, 150)
axB.set_xlim(-2, 57)
axB.set_xticks([1, 20, 40, 54])
axB.set_xlabel("GTEx tissue rank")
axB.set_ylabel(f"{gene('IL13RA2')} median TPM")
lab = {"Testis": "testis", "Artery_Aorta": "aorta", "Pituitary": "pituitary"}
offs = {"Testis": (3, 0.0), "Artery_Aorta": (3, -0.18), "Pituitary": (3, -0.05)}
for t, txt in lab.items():
    r = G[G.tissue == t].iloc[0]
    dx, dlog = offs[t]
    axB.text(r["rank"] + dx, r.median_tpm * 10 ** dlog, txt, ha="left", va="center")
cx, cy = G["rank"][colon].mean(), np.exp(np.log(G.median_tpm[colon]).mean())
axB.annotate("colon", xy=(cx, cy * 0.75), xytext=(cx - 6, cy * 0.12), ha="center", va="top",
             arrowprops=dict(arrowstyle="-", color=INK, lw=0.5, shrinkA=1, shrinkB=1))
panel_letter(fig, axB, "B")

# ------------------------------------------------------------------ C: UNIFI, UC vs healthy controls
axC = mm_axes(fig, 100, Y0, 25, H)
style_axes(axC)
u = S[(S.cohort == "GSE206285")]
hc, uc = u[u.group == "healthy"].IL13RA2.values, u[u.group == "UC"].IL13RA2.values
for x, v, c, ms in [(0, hc, C_HC, 6), (1, uc, C_UC, 2.5)]:
    axC.scatter(x + rng.uniform(-0.28, 0.28, len(v)), v, s=ms, color=c, lw=0, alpha=0.8 if x else 1, zorder=2)
    axC.plot([x - 0.34, x + 0.34], [np.median(v)] * 2, color=INK, lw=0.8, zorder=3)
axC.axhline(hc.max(), color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
axC.set_xticks([0, 1])
axC.set_xticklabels([f"healthy\n({N['unifi']['n_healthy']})", f"UC\n({N['unifi']['n_uc']})"])
axC.set_xlim(-0.6, 1.6)
axC.set_ylabel(f"{gene('IL13RA2')} RNA (log2, array)")
panel_letter(fig, axC, "C")

# ------------------------------------------------------------------ D: paired uninflamed vs inflamed sigmoid sites
axD = mm_axes(fig, 139, Y0, 22, H)
style_axes(axD)
h = np.log2(S[(S.cohort == "GSE179285") & (S.group == "healthy_sigmoid")].IL13RA2.values)
axD.axhspan(h.min(), h.max(), color=PAL["light"], lw=0, zorder=0)
for _, r in PS.iterrows():
    a, b = np.log2(r.IL13RA2_ratio_uninflamed), np.log2(r.IL13RA2_ratio_inflamed)
    c = C_UC if (b - a) > 0.1 else C_FLAT
    axD.plot([0, 1], [a, b], color=c, lw=0.8, marker="o", ms=2.2, zorder=2)
axD.set_xticks([0, 1])
axD.set_xticklabels(["uninflamed", "inflamed"])
axD.set_xlim(-0.35, 1.35)
axD.set_ylabel(f"{gene('IL13RA2')} log2 ratio to reference")
axD.text(1.42, (h.min() + h.max()) / 2, "healthy\nsigmoid", ha="left", va="center", linespacing=1.1)
panel_letter(fig, axD, "D")

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, SITE)
