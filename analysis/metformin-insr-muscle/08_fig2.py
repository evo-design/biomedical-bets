"""Figure 2: subject-level INSR exon 11 data in the three muscle cohorts.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import shutil
import sys

import numpy as np
import pandas as pd

from common import AN, REPO, SLUG, TAB, paired_ci

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
HIT, REF = PAL["magenta"], PAL["blue"]
sp = pd.read_csv(TAB / "miles_subject_psi.tsv", sep="\t")
mu = sp[(sp.event == "INSR_ex11") & (sp.tissue == "Muscle") & sp.evaluable].copy()
mu["flagged"] = (mu.flag_pla.fillna("") != "") | (mu.flag_met.fillna("") != "")
ms = pd.read_csv(TAB / "masters_subjects_INSR_ex11_raw_den20.tsv", sep="\t")
gs = pd.read_csv(TAB / "gse224900_changes_den10.tsv", sep="\t")
rng = np.random.default_rng(1)

fig = new_figure(60)
# (A) MILES crossover: PSI on placebo and on metformin per subject
ax = mm_axes(fig, 12, 8, 40, 44)
style_axes(ax)
for _, r in mu.sort_values("flagged", ascending=False).iterrows():
    fl = r.flagged
    ax.plot([0, 1], [r.psi_pla, r.psi_met], color=PAL["mid"] if fl else HIT, lw=0.8, ls=(0, (3, 2)) if fl else "-",
            marker="o", ms=2.6, mfc="white" if fl else HIT, mec=PAL["mid"] if fl else HIT, zorder=2 if fl else 3)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Placebo", "Metformin"])
ax.set_xlim(-0.35, 1.35)
ax.set_ylim(-0.03, 1.03)
ax.set_ylabel(f"{gene('INSR')} exon 11 PSI")
ax.set_title("MILES, 6 weeks each period")
panel_letter(fig, ax, "A", dx_mm=-11)


def strip(ax, groups, labels, cols, title, ylab=None):
    style_axes(ax)
    for k, (vals, col) in enumerate(zip(groups, cols)):
        vals = np.asarray(vals, float)
        jit = rng.uniform(-0.13, 0.13, len(vals))
        ax.plot(k + jit, vals, "o", ms=2.6, mfc="white", mec=col, mew=0.8, zorder=2)
        r = paired_ci(vals)
        ax.plot([k + 0.28, k + 0.28], [r["lo"], r["hi"]], color=col, lw=1.2)
        ax.plot([k + 0.28], [r["est"]], "o", ms=4, color=col, zorder=3)
    ax.axhline(0, color=PAL["mid"], lw=0.7, zorder=0)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(labels)
    ax.set_xlim(-0.5, len(groups) - 0.3)
    ax.set_ylim(-0.45, 0.45)
    ax.set_yticks([-0.4, -0.2, 0, 0.2, 0.4])
    ax.set_yticklabels(["\u22120.4", "\u22120.2", "0", "+0.2", "+0.4"])
    ax.set_title(title)
    if ylab:
        ax.set_ylabel(ylab)


bx = mm_axes(fig, 72, 8, 40, 44)
pla, met = ms[ms.arm == "plaPRT"].d, ms[ms.arm == "metPRT"].d
strip(bx, [pla, met], ["Placebo", "Metformin"], [REF, HIT], "MASTERS, 14 weeks",
      "Change in PSI (after \u2212 before)")
panel_letter(fig, bx, "B", dx_mm=-12)

cx = mm_axes(fig, 128, 8, 40, 44)
pla, met = gs[gs.arm == "Placebo"].d_wk2, gs[gs.arm == "Metformin"].d_wk2
strip(cx, [pla, met], ["Placebo", "Metformin"], [REF, HIT], "GSE224900, 2 weeks")
panel_letter(fig, cx, "C", dx_mm=-12)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
