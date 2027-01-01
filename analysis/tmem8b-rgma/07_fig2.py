"""Figure 2: the plasma RGMA association at the TMEM8B locus in each cohort, and HJV and RGMA on each assay at three loci.
Reads results/ only; writes figures/fig2.{pdf,png} and the site copy."""
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site/assets/figures/tmem8b-rgma"

fig = new_figure(height_mm=58)

# ---- A: RGMA by cohort ----------------------------------------------------------------------------------------------
coh = pd.read_csv(RES / "cohorts.tsv", sep="\t")
coh = coh.iloc[::-1].reset_index(drop=True)
ax = mm_axes(fig, 40, 10, 46, 42)
style_axes(ax)
y = np.arange(len(coh))
cols = [PAL["violet_mid"] if f == "cerebrospinal fluid" else PAL["blue"] for f in coh.fluid]
ax.barh(y, coh.log10p, height=0.6, color=cols, lw=0, zorder=3)
ax.set_xscale("log")
ax.set_xlim(0.3, 1000)
ax.set_xticks([1, 10, 100, 1000])
ax.set_xticklabels(["1", "10", "100", "1,000"])
ax.axvline(-np.log10(5e-8), color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)), zorder=2)
ax.set_yticks(y)
ax.set_yticklabels([f"{c}, {p}\n{f}, n {n:,}" for c, p, f, n in zip(
    coh.cohort.str.replace("Knight ADRC and others", "Western et al."), coh.platform, coh.fluid, coh.n)],
    fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("$-$log$_{10}$ P, RGMA at the locus")
for yi, v in zip(y, coh.log10p):
    ax.text(v * 1.15, yi, f"{v:.0f}" if v >= 10 else f"{v:.1f}", va="center", ha="left", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-38)

# ---- B: assay check -------------------------------------------------------------------------------------------------
hj = pd.read_csv(RES / "assay_check.tsv", sep="\t")
rows = [("HJV", "Olink (UK Biobank)", "HJV, Olink plasma"), ("HJV", "SomaScan (Fenland)", "HJV, SomaScan plasma"),
        ("HJV", "SomaScan cerebrospinal fluid (Western)", "HJV, SomaScan CSF"),
        ("RGMA", "Olink (UK Biobank)", "RGMA, Olink plasma"), ("RGMA", "SomaScan (Fenland)", "RGMA, SomaScan plasma"),
        ("RGMA", "SomaScan cerebrospinal fluid (Western)", "RGMA, SomaScan CSF")]
loci = [("TMEM8B (rs1885372-G)", f"{gene('TMEM8B')}\nlocus"), ("RGMA (chr15:93,066,542-G)", f"{gene('RGMA')}\nlocus"),
        ("SORT1 (chr1:109,275,908-T)", f"{gene('SORT1')}\nlocus")]
ax = mm_axes(fig, 122, 10, 48, 42)
ax.set_xlim(0, len(loci))
ax.set_ylim(0, len(rows))
ax.invert_yaxis()
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(length=0)
for i, (prot, plat, lab) in enumerate(rows):
    for j, (locus, _) in enumerate(loci):
        r = hj[(hj.protein == prot) & (hj.platform == plat) & (hj.locus == locus)]
        if len(r) != 1:
            raise SystemExit(f"missing {prot} {plat} {locus}")
        v = r.signed_log10p.iloc[0]
        if np.isnan(v):
            fc, txt = PAL["faint"], "no set"
        elif abs(v) < -np.log10(5e-8):
            fc, txt = PAL["faint"], f"{v:+.1f}"
        else:
            fc = PAL["blue_light"] if v < 0 else PAL["magenta_light"]
            txt = f"{v:+.0f}"
        ax.add_patch(Rectangle((j + 0.04, i + 0.06), 0.92, 0.88, fc=fc, ec="none"))
        ax.text(j + 0.5, i + 0.5, txt.replace("-", "\u2212"), ha="center", va="center", fontsize=5.5)
ax.set_xticks(np.arange(len(loci)) + 0.5)
ax.set_xticklabels([l for _, l in loci], fontsize=5.5)
ax.xaxis.tick_top()
ax.set_yticks(np.arange(len(rows)) + 0.5)
ax.set_yticklabels([lab for _, _, lab in rows], fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-30, dy_mm=1.5)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
