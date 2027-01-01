#!/usr/bin/env python3
"""Figure 1 for nqo2-pterins: the urinary pterin panel at two NQO2-protein-raising alleles, concordance across the
locus, and the conditional test. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "nqo2-pterins" / "fig1.png"
NUM = json.load(open(HERE / "numbers.json"))
C_NC, C_MS, C_GRAY = PAL["magenta"], PAL["blue"], PAL["mid"]

nv = pd.read_csv(RES / "named_variants.tsv", sep="\t")
wp = pd.read_csv(RES / "window_pairs.tsv", sep="\t")
cd = pd.read_csv(RES / "conditional.tsv", sep="\t")

fig = new_figure(height_mm=66)

# ---------------------------------------------------------------- A: effects on NQO2 protein and seven urinary pterins
axA = mm_axes(fig, 30, 9, 40, 47)
style_axes(axA)
rows = [("nqo2_protein", "NQO2 protein (CSF)"), None,
        ("isoxanthopterin", "Isoxanthopterin"), ("pterin", "Pterin"), ("xanthopterin", "Xanthopterin"), None,
        ("biopterin", "Biopterin"), ("dihydrobiopterin", "Dihydrobiopterin"), ("neopterin", "Neopterin"),
        ("dihydroneopterin", "7,8-Dihydroneopterin")]
ypos, labels = [], []
y = len(rows)
for r in rows:
    y -= 1
    if r is None:
        continue
    ypos.append(y)
    labels.append(r[1])
    for var, col, dy in (("rs12200513", C_NC, 0.17), ("rs1143684", C_MS, -0.17)):
        x = nv[(nv.variant == var) & (nv.measure == r[0])].iloc[0]
        axA.plot([x.beta - 1.96 * x.se, x.beta + 1.96 * x.se], [y + dy, y + dy], color=col, lw=0.8, zorder=2)
        axA.scatter(x.beta, y + dy, s=12, color=col, lw=0, zorder=3)
axA.axvline(0, color=INK, lw=0.5)
axA.set_yticks(ypos)
axA.set_yticklabels(labels, fontsize=5.5)
axA.tick_params(axis="y", length=0)
axA.set_ylim(-0.6, len(rows) - 0.4)
axA.set_xlim(-0.2, 1.1)
axA.set_xticks([0, 0.5, 1.0])
axA.set_xticklabels(["0", "0.5", "1.0"])
axA.set_xlabel("Effect per protein-raising allele")
axA.text(1.08, 6.45, "Urine, no side\nchain at C6", ha="right", va="center", fontsize=5, linespacing=1.05)
axA.text(1.08, 2.6, "Urine, side\nchain at C6", ha="right", va="center", fontsize=5, linespacing=1.05)
axA.axhline(4, color=PAL["light"], lw=0.5, zorder=0)
axA.axhline(8, color=PAL["light"], lw=0.5, zorder=0)
axA.scatter([], [], s=12, color=C_NC, lw=0, label="rs12200513-A (noncoding)")
axA.scatter([], [], s=12, color=C_MS, lw=0, label="rs1143684-T (Leu47Phe)")
axA.legend(loc="lower left", bbox_to_anchor=(-0.72, 1.0), ncol=2, fontsize=5.5, handletextpad=0.2, columnspacing=1.0)
panel_letter(fig, axA, "A", dx_mm=-28, dy_mm=4.0)

# ---------------------------------------------------------------- B: protein against urinary pterins across the locus
axB = mm_axes(fig, 87, 9, 38, 45)
style_axes(axB)
sel = wp[(wp.protein_p < 1e-50) & (wp.isoxanthopterin_p < 1e-8)]
axB.scatter(sel.protein_beta, sel.pterin_beta, s=5, color=PAL["sage"], lw=0, alpha=0.8, zorder=2, label="Pterin")
axB.scatter(sel.protein_beta, sel.isoxanthopterin_beta, s=5, color=PAL["violet"], lw=0, alpha=0.8, zorder=3,
            label="Isoxanthopterin")
axB.axhline(0, color=INK, lw=0.5)
axB.set_xlim(0, 1.1)
axB.set_ylim(-0.05, 0.65)
axB.set_xticks([0, 0.5, 1.0])
axB.set_xticklabels(["0", "0.5", "1.0"])
axB.set_yticks([0, 0.2, 0.4, 0.6])
axB.set_xlabel("NQO2 protein effect")
axB.set_ylabel("Urine pterin effect")
c = NUM["concordance"]["isoxanthopterin_1e-50"]
axB.text(0.03, 0.62, f"{int(c['n_same_direction'])} of {int(c['n'])} variants\nraise both", ha="left", va="top",
         fontsize=5.5, linespacing=1.1)
axB.legend(loc="lower right", fontsize=5.5, handletextpad=0.1, markerscale=1.5)
panel_letter(fig, axB, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: rs12200513-A before and after conditioning
axC = mm_axes(fig, 142, 9, 28, 45)
style_axes(axC)
meas = [("nqo2_protein", "NQO2\nprotein"), ("isoxanthopterin", "Isoxan-\nthopterin"), ("pterin", "Pterin")]
for i, (m, lab) in enumerate(meas):
    r = cd[(cd.measure == m) & (cd.sign_r == NUM["ld"]["phase_rs12200513_rs1143684"]["sign_r"])].iloc[0]
    axC.bar(i - 0.19, r.z_rs12200513_A, width=0.36, color=C_GRAY, edgecolor="none")
    axC.bar(i + 0.19, r.cond_z_rs12200513_given_rs1143684, width=0.36, color=C_NC, edgecolor="none")
axC.set_xticks(range(len(meas)))
axC.set_xticklabels([m[1] for m in meas], fontsize=5.5)
axC.tick_params(axis="x", length=0)
axC.set_ylim(0, 40)
axC.set_ylabel("z, rs12200513-A")
axC.legend(handles=[Patch(color=C_GRAY, label="Alone"), Patch(color=C_NC, label="Given rs1143684")],
           loc="upper right", fontsize=5.5, handletextpad=0.3, handlelength=0.8)
panel_letter(fig, axC, "C", dx_mm=-10)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
