#!/usr/bin/env python3
"""Figure 2 for safe-antigen-calibration: where the CTAG2 maximum comes from, and what alternative thresholds do.
Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and site/assets/figures/<slug>/fig2.png."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import POS, LABEL  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "safe-antigen-calibration" / "fig2.png"
C_MISS, C_HIT, C_DONOR, C_OTHER = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["ink2"]

num = json.load(open(HERE / "numbers.json"))
cxg = num["cellxgene"]
cs = pd.read_csv(RES / "cxg_sites.tsv", sep="\t").set_index("gene")
td = pd.read_csv(RES / "cxg_threshold_donors.tsv", sep="\t", dtype={"donor_id": str})
sd = pd.read_csv(RES / "cxg_threshold_study_donors.tsv", sep="\t", dtype={"donor_id": str})
top_donor = td.sort_values("nnz", ascending=False).iloc[0].donor_id

fig = new_figure(height_mm=66)

# ------------------------------------------------------------------ A: CTAG2 by donor
axA = mm_axes(fig, 14, 13, 62, 46)
style_axes(axA)
groups = [("Spleen\\ndendritic cells", td.assign(frac=td.nnz / td.n_cells))]
for tis, lab in [("spleen", "Spleen,\\nall cells"), ("lung parenchyma", "Lung,\\nall cells"),
                 ("epithelium of esophagus", "Esophagus,\\nall cells")]:
    groups.append((lab, sd[sd.tissue == tis]))
rng = np.random.default_rng(0)
for i, (lab, g) in enumerate(groups):
    g = g.sort_values("donor_id")
    offs = np.linspace(-0.22, 0.22, len(g)) if len(g) > 1 else np.zeros(1)
    for o, r in zip(offs, g.itertuples()):
        is_top = r.donor_id == top_donor
        axA.plot(i + o, 100 * r.frac, marker="o", ms=3.6 if is_top else 3.0, ls="none", zorder=3,
                 color=C_DONOR if is_top else C_OTHER, mfc=C_DONOR if is_top else "white", mew=0.6)
axA.set_xticks(range(len(groups)))
axA.set_xticklabels([g[0].replace("\\n", "\n") for g in groups])
axA.set_xlim(-0.6, len(groups) - 0.4)
axA.set_ylabel(f"Cells with {gene('CTAG2')} RNA (%)")
axA.set_ylim(-1, 25)
axA.plot([], [], marker="o", ms=3.6, ls="none", color=C_DONOR, label="donor setting the maximum")
axA.plot([], [], marker="o", ms=3.0, ls="none", color=C_OTHER, mfc="white", mew=0.6, label="other donors")
axA.legend(loc="upper right")
panel_letter(fig, axA, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: threshold ladder
rules = [("all donors", cxg["threshold_lb"]),
         ("without that donor", cxg["sensitivity"]["without_threshold_donor"]["threshold_lb"]),
         ("without that study", cxg["sensitivity"]["without_threshold_study"]["threshold_lb"]),
         ("second donor", cxg["sensitivity"]["two_donor_threshold"]["threshold_lb"]),
         ("outside blood cells", cxg["sensitivity"]["nonhematopoietic_threshold"]["threshold_lb"]),
         ("in two datasets", cxg["sensitivity"]["replicated_threshold"]["threshold_lb"])]
axB = mm_axes(fig, 112, 13, 56, 36)
style_axes(axB)
FLOOR = 1e-5
for g in POS:
    v = 100 * max(cs.loc[g].lb, FLOOR)
    col = C_MISS if g in cxg["misses"] else PAL["blue_light"]
    axB.axvline(v, color=col, lw=0.7, zorder=1)
ytop = len(rules) + 0.75
for g in cxg["misses"]:
    axB.text(100 * cs.loc[g].lb, ytop, LABEL[g], rotation=90, ha="center", va="bottom", fontsize=6, clip_on=False)
axB.text(100 * cs.loc[cxg["recovered_min_gene"]].lb, ytop, "recovered", rotation=90, ha="center", va="bottom",
         fontsize=6, clip_on=False)
for i, (lab, v) in enumerate(rules):
    y = len(rules) - i
    axB.plot(100 * v, y, marker="o", ms=3.6, color=INK, ls="none", zorder=3)
axB.set_yticks([len(rules) - i for i in range(len(rules))])
axB.set_yticklabels([r[0] for r in rules])
axB.set_ylim(0.4, len(rules) + 0.7)
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_xscale("log")
axB.set_xlim(100 * FLOOR * 0.6, 160)
axB.set_xticks([1e-3, 1e-1, 10])
axB.set_xticklabels(["0.001", "0.1", "10"])
axB.minorticks_off()
axB.set_xlabel("Cells with RNA, lower bound (%)")
panel_letter(fig, axB, "B", dx_mm=-30, dy_mm=11.5)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
