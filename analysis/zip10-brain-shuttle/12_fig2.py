"""Figure 2 for zip10-brain-shuttle: ZIP10 protein next to TfR1 and the other shuttle receptors. Reads results/ only;
writes figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/zip10-brain-shuttle/fig2.png."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403

RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "zip10-brain-shuttle" / "fig2.png"
SHUTTLES = ["TFRC", "INSR", "IGF1R", "SLC3A2", "BSG", "SLC2A1", "ALPL", "LRP1"]
PROT = {"TFRC": "TfR1", "INSR": "INSR", "IGF1R": "IGF1R", "SLC3A2": "CD98hc", "BSG": "Basigin", "SLC2A1": "GLUT1",
        "ALPL": "ALPL", "LRP1": "LRP1", "SLC39A10": "ZIP10"}
C_Z, C_S = PAL["magenta"], PAL["blue"]
col = lambda g: C_Z if g == "SLC39A10" else C_S

fig = new_figure(height_mm=56)
Y0, H = 12, 38

# ------------------------------------------------------------------ A: Zhou 2025, per-sample abundance
z = pd.read_csv(RES / "zhou2025_per_sample.tsv", sep="\t")
axA = mm_axes(fig, 13, Y0, 31, H)
style_axes(axA)
rng = np.random.default_rng(0)
order = [("TfR1", "TFRC"), ("ZIP10", "SLC39A10"), ("INSR", "INSR"), ("IGF1R", "IGF1R")]
for i, (c, g) in enumerate(order):
    v = np.log10(z[c].to_numpy())
    axA.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=4, color=col(g), lw=0, alpha=0.7, zorder=2)
    axA.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=0.9, zorder=3)
axA.set_xticks(range(len(order)), [o[0] for o in order], rotation=40, ha="right", rotation_mode="anchor")
axA.set_yticks([-3, -2, -1, 0, 1], ["0.001", "0.01", "0.1", "1", "10"])
axA.set_ylim(-3.6, 1.8)
axA.set_xlim(-0.6, len(order) - 0.4)
axA.set_ylabel("Protein (fmol/µg)")
panel_letter(fig, axA, "A", dx_mm=-11)

# ------------------------------------------------------------------ B: Ogata 2024, mean relative to TfR1
o = pd.read_csv(RES / "ogata2024_selected.tsv", sep="\t").set_index("symbol")
bc = ["bcap_1", "bcap_2", "bcap_3", "bcap_4"]
rel = o[bc].div(o.loc["TFRC", bc])
o["lo"], o["hi"] = rel.min(axis=1), rel.max(axis=1)
ob = o.dropna(subset=["mean"]).sort_values("mean_over_tfr1")
axB = mm_axes(fig, 63, Y0, 30, H)
style_axes(axB)
for i, g in enumerate(ob.index):
    axB.plot(np.log10([ob.loc[g, "lo"], ob.loc[g, "hi"]]), [i, i], color=col(g), lw=0.8, zorder=2)
    axB.scatter(np.log10(ob.loc[g, "mean_over_tfr1"]), i, s=14, color=col(g), lw=0.4, edgecolor="white", zorder=3)
axB.axvline(0, color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
axB.set_yticks(range(len(ob)), [PROT[g] for g in ob.index])
axB.set_ylim(-0.6, len(ob) - 0.4)
axB.set_xticks([-2, -1, 0, 1], ["0.01", "0.1", "1", "10"])
axB.set_xlim(-2.1, 1.4)
axB.set_xlabel("Protein relative to TfR1")
panel_letter(fig, axB, "B", dx_mm=-14)

# ------------------------------------------------------------------ C: mRNA versus protein, relative to TfR1
h = pd.read_csv(RES / "hpa_genes.tsv", sep="\t").set_index("symbol")
zs = pd.read_csv(RES / "zhou2025_selected.tsv", sep="\t").set_index("symbol")
genes = ["SLC39A10"] + SHUTTLES
mr = np.log10(h.loc[genes, "brain_ec_mean"] / h.loc["TFRC", "brain_ec_mean"])
pr = np.log10(zs.loc[genes, "median_over_tfr1"])
axC = mm_axes(fig, 107, Y0, 30, H)
style_axes(axC)
axC.plot([-3, 2], [-3, 2], ls="--", color=PAL["ink2"], lw=0.5, zorder=0)
lab = {"SLC39A10": (0.55, -1.25), "INSR": (-1.2, -2.15), "IGF1R": (-0.6, -2.85), "LRP1": (-1.55, -0.6),
       "SLC2A1": (0.65, 0.35), "BSG": (-0.35, 1.0), "SLC3A2": (-1.55, 0.75), "ALPL": (-1.6, 0.05), "TFRC": (0.25, -0.5)}
for g in genes:
    axC.scatter(mr[g], pr[g], s=16 if g == "SLC39A10" else 12, color=col(g), lw=0.4, edgecolor="white", zorder=3)
    axC.annotate(PROT[g], (mr[g], pr[g]), lab[g], fontsize=6, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
axC.set_xticks([-2, -1, 0, 1], ["0.01", "0.1", "1", "10"])
axC.set_yticks([-3, -2, -1, 0, 1], ["0.001", "0.01", "0.1", "1", "10"])
axC.set_xlim(-2.2, 1.5)
axC.set_ylim(-3.1, 1.4)
axC.set_xlabel("mRNA relative to TfR1")
axC.set_ylabel("Protein relative to TfR1")
panel_letter(fig, axC, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: mouse luminal proteome rank
lum = pd.read_csv(RES / "luminal_proteome_selected.tsv", sep="\t").set_index("human")
order_d = lum.sort_values("rank_all").index.tolist()
axD = mm_axes(fig, 152, Y0, 18, H)
style_axes(axD)
for i, g in enumerate(order_d):
    axD.scatter(lum.loc[g, "rank_all"], i, s=14, color=col(g), lw=0.4, edgecolor="white", zorder=3)
axD.set_yticks(range(len(order_d)), [PROT[g] for g in order_d])
axD.set_ylim(len(order_d) - 0.4, -0.6)
axD.set_xlim(0, 560)
axD.set_xticks([1, 250, 500], ["1", "250", "500"])
axD.set_xlabel("Luminal rank")
panel_letter(fig, axD, "D", dx_mm=-14)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
