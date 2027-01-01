#!/usr/bin/env python3
"""Figure 2 for nqo2-pterins: RNA direction of the two alleles in GTEx, urine against spinal fluid, and published rows
from two other cohorts. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "nqo2-pterins" / "fig2.png"
NUM = json.load(open(HERE / "numbers.json"))
C_NC, C_MS, C_GRAY = PAL["magenta"], PAL["blue"], PAL["mid"]
nv = pd.read_csv(RES / "named_variants.tsv", sep="\t")
gt = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t")

fig = new_figure(height_mm=60)

# ---------------------------------------------------------------- A: NQO2 RNA in GTEx tissues
axA = mm_axes(fig, 24, 10, 34, 44)
style_axes(axA)
rng = np.random.default_rng(0)
for i, (var, col) in enumerate((("rs12200513", C_NC), ("rs1143684", C_MS))):
    nes = gt[gt.variant == var].nes_up.tolist()
    y = 1 - i + rng.uniform(-0.18, 0.18, len(nes))
    axA.scatter(nes, y, s=7, color=col, lw=0, zorder=3)
axA.axvline(0, color=INK, lw=0.5)
axA.set_yticks([1, 0])
axA.set_yticklabels(["rs12200513-A\n(noncoding)", "rs1143684-T\n(Leu47Phe)"], fontsize=5.5)
axA.tick_params(axis="y", length=0)
axA.set_ylim(-0.5, 1.5)
axA.set_xlim(-1.1, 1.1)
axA.set_xticks([-1, -0.5, 0, 0.5, 1])
axA.set_xticklabels(["−1", "−0.5", "0", "0.5", "1"])
axA.set_xlabel(f"Effect on {gene('NQO2')} RNA (NES)")
panel_letter(fig, axA, "A", dx_mm=-22)

# ---------------------------------------------------------------- B: urine against spinal fluid
axB = mm_axes(fig, 84, 10, 40, 44)
style_axes(axB)
meas = [("nqo2_protein", "NQO2 protein, CSF"), ("isoxanthopterin", "Isoxanthopterin, urine"),
        ("pterin", "Pterin, urine"), ("csf_isoxanthopterin", "Isoxanthopterin, CSF"),
        ("csf_dihydrobiopterin", "7,8-Dihydrobiopterin, CSF")]
for i, (m, lab) in enumerate(meas):
    y = len(meas) - 1 - i
    for var, col, dy in (("rs12200513", C_NC, 0.18), ("rs1143684", C_MS, -0.18)):
        z = nv[(nv.variant == var) & (nv.measure == m)].iloc[0].z
        axB.barh(y + dy, z, height=0.34, color=col, edgecolor="none")
axB.axvline(0, color=INK, lw=0.5)
for zz in (-1.96, 1.96):
    axB.axvline(zz, color=INK, lw=0.4, ls=(0, (2, 2)))
axB.set_yticks(range(len(meas)))
axB.set_yticklabels([m[1] for m in meas][::-1], fontsize=5.5)
axB.tick_params(axis="y", length=0)
axB.set_xlim(-5, 45)
axB.set_xticks([0, 10, 20, 30, 40])
axB.set_xlabel("z per protein-raising allele")
axB.legend(handles=[Patch(color=C_NC, label="rs12200513-A"), Patch(color=C_MS, label="rs1143684-T")],
           loc="lower right", fontsize=5.5, handlelength=0.8, handletextpad=0.3)
panel_letter(fig, axB, "B", dx_mm=-30)

# ---------------------------------------------------------------- C: published rows from other cohorts
axC = mm_axes(fig, 146, 10, 24, 44)
style_axes(axC)
cat = NUM["catalog"]
items = [("GCST90301166_rs12200513-A", "Plasma pterin\n(rs12200513-A)"),
         ("GCST90090801_rs6913474-C", "Serum NQO2\n(rs6913474-C)")]
for i, (k, lab) in enumerate(items):
    r = cat[k]
    lo, hi = [float(x) for x in r["ci"].split("]")[0].strip("[").split("-")]
    y = len(items) - 1 - i
    axC.plot([lo, hi], [y, y], color=C_NC, lw=0.8)
    axC.scatter(r["beta"], y, s=14, color=C_NC, lw=0, zorder=3)
axC.axvline(0, color=INK, lw=0.5)
axC.set_yticks(range(len(items)))
axC.set_yticklabels([l for _, l in items][::-1], fontsize=5.5)
axC.tick_params(axis="y", length=0)
axC.set_ylim(-0.6, len(items) - 0.4)
axC.set_xlim(0, 1)
axC.set_xticks([0, 0.5, 1])
axC.set_xticklabels(["0", "0.5", "1"])
axC.set_xlabel("Published effect")
panel_letter(fig, axC, "C", dx_mm=-22)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
