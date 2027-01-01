"""Figure 2 for toga-fragmented-losses: robustness of the headline estimate and checks against newer assemblies.
Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and site/assets/figures/toga-fragmented-losses/fig2.png."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "toga-fragmented-losses" / "fig2.png"
num = json.load(open(HERE / "numbers.json"))
R = pd.read_csv(RES / "robustness.tsv", sep="\t").set_index("selection")
B = pd.read_csv(RES / "pair_bins.tsv", sep="\t").set_index("selection")
N = pd.read_csv(RES / "newer_summary.tsv", sep="\t")
F = pd.read_csv(RES / "refseq_check.tsv", sep="\t")
C_FRAG, C_GOOD, C_OTH = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(height_mm=66)

# ------------------------------------------------------------------ A: alternative definitions of the headline
axA = mm_axes(fig, 30, 12, 30, 48)
style_axes(axA)
rows = [("< 50 kb, ≥ 10×", B.loc["ratio>=10 & test <50kb"]), ("Partly intact = intact", R.loc["intact = I or PI"]),
        ("Genes called in both", R.loc["genes called I, PI, L, or UL in both"]),
        ("No T2T partner", R.loc["comparison assembly has an N50 (no T2T partner)"]),
        ("Partner 2–10×", B.loc["2<=ratio<10 & test <50kb"])]
for k, (lab, x) in enumerate(rows):
    yy = len(rows) - k
    col = C_FRAG if k == 0 else C_OTH
    axA.plot([x.ci_lo, x.ci_hi], [yy, yy], color=col, lw=1.2, solid_capstyle="butt")
    axA.plot(x.median_excess, yy, marker="o", ms=3.2, color=col)
lo, hi = num["robustness"]["loso_min"], num["robustness"]["loso_max"]
axA.plot([lo, hi], [0, 0], color=C_OTH, lw=2.4, solid_capstyle="butt")
axA.set_yticks(list(range(len(rows) + 1)))
axA.set_yticklabels(["Leave one species out"] + [r[0] for r in rows][::-1])
axA.axvline(0, color=INK, lw=0.4)
axA.set_xlim(-0.02, 0.35)
axA.set_xticks([0, 0.1, 0.2, 0.3])
axA.set_xticklabels(["0", "0.1", "0.2", "0.3"])
axA.set_ylim(-0.6, len(rows) + 0.6)
axA.set_xlabel("Species-median excess")
panel_letter(fig, axA, "A", dx_mm=-29)

# ------------------------------------------------------------------ B: newer assemblies, excess rescue
axB = mm_axes(fig, 100, 12, 30, 48)
style_axes(axB)
n = N.sort_values("excess_consistent").reset_index(drop=True)
lab = [f"{x.label} ({x.old_max_contig_n50 / 1e3:.0f} kb)" if x.old_max_contig_n50 == x.old_min_contig_n50 else
       f"{x.label} ({x.old_min_contig_n50 / 1e3:.0f}–{x.old_max_contig_n50 / 1e3:.0f} kb)" for x in n.itertuples()]
yy = np.arange(len(n))
cols = [C_FRAG if v < 5e4 else C_OTH for v in n.old_max_contig_n50]
axB.barh(yy, n.excess_consistent, height=0.6, color=cols, edgecolor="none")
axB.scatter(n.excess_first_rule, yy, s=6, marker="|", color=INK, lw=0.8, zorder=3)
axB.axvline(0, color=INK, lw=0.4)
axB.set_yticks(yy)
axB.set_yticklabels(lab, fontsize=5)
axB.set_ylim(-0.6, len(n) - 0.4)
axB.set_xlim(-0.1, 0.45)
axB.set_xticks([0, 0.2, 0.4])
axB.set_xlabel("Losses intact in newer\nassembly, beyond control misses")
panel_letter(fig, axB, "B", dx_mm=-36)

# ------------------------------------------------------------------ C: RefSeq gene models of three newer assemblies
axD = mm_axes(fig, 145, 12, 24, 48)
style_axes(axD)
order = [("HLcamBac1", "Bactrian camel"), ("HLcamFer3", "Wild camel"), ("HLcasCan3", "Beaver"),
         ("HLeleMax1", "Elephant")]
x = np.arange(len(order))
vL = [F[(F.old == o) & (F.toga_class == "L")].intact_frac_all.iloc[0] for o, _ in order]
vI = [F[(F.old == o) & (F.toga_class == "I")].intact_frac_all.iloc[0] for o, _ in order]
# the three older assemblies are 57-266 kb (gray, as in panel B); the wild-camel control is an open bar
ctrl = [o == "HLcamFer3" for o, _ in order]
axD.bar(x - 0.19, vL, width=0.36, color=["white" if c else C_OTH for c in ctrl],
        edgecolor=[PAL["ink2"] if c else C_OTH for c in ctrl], lw=0.6, label="Old loss calls")
axD.bar(x + 0.19, vI, width=0.36, color=PAL["blue_light"], edgecolor="none", label="Old intact calls")
axD.set_xticks(x)
axD.set_xticklabels([o[1] for o in order], rotation=40, ha="right", rotation_mode="anchor")
axD.set_ylim(0, 1.22)
axD.set_yticks([0, 0.5, 1])
axD.set_yticklabels(["0", "0.5", "1"])
axD.set_ylabel("Share with intact RefSeq gene model")
axD.legend(loc="upper left", ncol=1, fontsize=5, handlelength=0.8, borderaxespad=0.0)
panel_letter(fig, axD, "C", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
