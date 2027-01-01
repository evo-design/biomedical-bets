#!/usr/bin/env python3
"""Figure 1: the DLK1-raising allele reads older on proteomic clocks yet lowers osteoarthritis risk; the allelic series;
and the clock-wide comparison of weight sign with genetic direction.

Reads results/ and numbers.json. The ProtAgeGap value in panel A is a published value (Argentieri et al. 2025, Table 2:
beta 0.10, SE 0.02 per G allele of rs12882815), drawn as a constant. Writes figures/fig1.{pdf,png} and copies the PNG to
the site.
"""
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
D = json.load(open(RES / "dlk1.json"))
L = pd.read_csv(RES / "dlk1_lookups.tsv", sep="\t")
T = pd.read_csv(RES / "clock_tally.tsv", sep="\t")
Z = 1.959964
PROTAGE_BETA, PROTAGE_SE = 0.10, 0.02  # Argentieri et al. 2025 medRxiv, Table 2 (rs12882815 G)
PBO, CONC, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A1: clock years per DLK1-raising allele
ax = mm_axes(fig, 44, 74, 36, 30)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-40, dy_mm=3)
shift = D["clock"]["shift"]
ax.barh([1], [shift], height=0.55, color=PAL["violet"], zorder=2)
ax.barh([0], [PROTAGE_BETA], height=0.55, color=PAL["violet_light"], edgecolor=PAL["violet"], lw=0.6, zorder=2)
ax.errorbar([PROTAGE_BETA], [0], xerr=[[Z * PROTAGE_SE], [Z * PROTAGE_SE]], fmt="none", ecolor=INK, elinewidth=0.7,
            capsize=1.5, zorder=3)
ax.text(shift + 0.012, 1, f"+{shift:.2f}", va="center", fontsize=6)
ax.text(PROTAGE_BETA + Z * PROTAGE_SE + 0.012, 0, f"+{PROTAGE_BETA:.2f}", va="center", fontsize=6)
ax.set_yticks([1, 0])
ax.set_yticklabels(["Lehallier clock\n(weight \u00d7 allele effect)", "ProtAgeGap, measured\n(published value)"], fontsize=6)
ax.set_ylim(-0.6, 1.6)
ax.set_xlim(0, 0.36)
ax.axvline(0, color=INK, lw=0.6)
ax.set_xlabel("Clock age per DLK1-raising\nallele (years)")

# ---------------------------------------------------------------- A2: osteoarthritis per DLK1-raising allele
ax = mm_axes(fig, 126, 74, 40, 30)
style_axes(ax)
rows = [("SomaScan lead", "M13_ARTHROSIS_INCLAVO", "FinnGen, any site", PAL["violet"]),
        ("SomaScan lead", "M13_ARTHROSIS_KNEE", "FinnGen, knee", PAL["violet"]),
        ("SomaScan lead", "M13_ARTHTROSIS_COX", "FinnGen, hip", PAL["violet"]),
        ("SomaScan lead", "phecode-740-both_sexes", "UK Biobank, any site", PAL["violet_mid"]),
        ("SomaScan lead", "icd10-M17-both_sexes", "UK Biobank, knee", PAL["violet_mid"])]
for i, (probe, outc, lab, col) in enumerate(rows):
    r = L[(L.probe == probe) & (L.outcome == outc)].iloc[0]
    y = len(rows) - 1 - i
    lo, hi = math.exp(r.beta - Z * r.se), math.exp(r.beta + Z * r.se)
    ax.plot([lo, hi], [y, y], color=col, lw=0.9)
    ax.scatter([math.exp(r.beta)], [y], s=14, color=col, zorder=3)
ax.axvline(1, color=INK, lw=0.6, ls=(0, (2, 2)))
ax.set_yticks(range(len(rows))[::-1])
ax.set_yticklabels([r[2] for r in rows], fontsize=6)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(0.94, 1.02)
ax.set_xticks([0.95, 0.97, 0.99, 1.01])
ax.set_xlabel("Osteoarthritis odds ratio per\nDLK1-raising allele (95% CI)")

# ---------------------------------------------------------------- B: allelic series, nine UKB-PPP DLK1 signals
ax = mm_axes(fig, 16, 13, 58, 40)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-12, dy_mm=3)
W = L[L.probe.str.startswith("Olink") & (L.outcome == "M13_ARTHROSIS_INCLAVO")].copy()
W["signal"] = W.probe.str.split().str[-1].astype(int)
s = np.sign(W.beta_exp)
W["x"], W["y"] = W.beta_exp * s, W.beta * s
for r in W.itertuples():
    col = PAL["violet"] if r.signal in (1, 4) else PAL["ink2"]
    ax.plot([r.x, r.x], [r.y - Z * r.se, r.y + Z * r.se], color=col, lw=0.7, zorder=2)
    ax.scatter([r.x], [r.y], s=14, color=col, zorder=3)
    dx = {1: 0.012, 2: -0.026, 3: 0.012, 4: -0.026, 5: 0.012, 6: 0.010, 7: 0.012, 8: -0.026, 9: 0.010}[r.signal]
    ax.text(r.x + dx, r.y, str(r.signal), fontsize=6, va="center")
slope = D["ivw"]["M13_ARTHROSIS_INCLAVO"]["ivw"]
xs = np.array([0, 0.55])
ax.plot(xs, slope * xs, color=PAL["violet_mid"], lw=0.8, ls=(0, (3, 2)), zorder=1)
ax.axhline(0, color=INK, lw=0.6)
ax.set_xlim(0, 0.55)
ax.set_ylim(-0.08, 0.065)
ax.set_xlabel("Effect on plasma DLK1 (SD per DLK1-raising allele)")
ax.set_ylabel("Osteoarthritis log odds ratio\nper DLK1-raising allele (FinnGen)")

# ---------------------------------------------------------------- C: clock weight against parental-lifespan effect
ax = mm_axes(fig, 104, 13, 62, 40)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-14, dy_mm=3)
t = T[T.b_mr.notna()].copy()
t["z"] = t.b_mr / t.se_mr
ax.axhspan(-Z, Z, color=PAL["faint"], zorder=0, lw=0)
ax.axvline(0, color=INK, lw=0.6)
ax.axhline(0, color=PAL["mid2"], lw=0.5)
none = t[t.call.isna()]
ax.scatter(none.clock_coef, none.z, s=6, color=GREY, lw=0, zorder=2)
for call, col in (("pbo", PBO), ("conc", CONC)):
    d = t[(t.call == call) & t.source.str.contains("lifespan", na=False)]
    ax.scatter(d.clock_coef, d.z, s=10, color=col, lw=0, zorder=3)
    d = t[(t.call == call) & ~t.source.str.contains("lifespan", na=False)]
    ax.scatter(d.clock_coef, d.z, s=16, marker="D", facecolor="white", edgecolor=col, lw=0.8, zorder=4)
dl = t[t.ID == D["clock"]["aptamer"]].iloc[0]
ax.annotate("DLK1", (dl.clock_coef, dl.z), xytext=(0.9, 2.6), fontsize=6, style="italic", ha="center",
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK, shrinkA=1, shrinkB=3))
C = N["clock tally (03_clock_tally.py)"]
ax.scatter([], [], s=10, color=PBO, lw=0, label=f"protective but older ({C['pbo']})")
ax.scatter([], [], s=10, color=CONC, lw=0, label=f"concordant ({C['conc']})")
ax.scatter([], [], s=16, marker="D", facecolor="white", edgecolor=INK, lw=0.8, label="call from disease colocalization only")
ax.legend(loc="upper left", frameon=False, fontsize=6, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)
ax.set_xscale("symlog", linthresh=0.1, linscale=0.6)
ax.set_xlim(-1.6, 2.6)
ax.set_xticks([-1, -0.1, 0, 0.1, 1])
ax.set_xticklabels(["\u22121", "\u22120.1", "0", "0.1", "1"])
ax.set_ylim(-9.5, 9.5)
ax.set_yticks([-8, -4, 0, 4, 8])
ax.set_xlabel("Clock weight (years per SD of protein)")
ax.set_ylabel("Parental lifespan per SD of\nprotein (z, + = longer life)")

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "dlk1-clock-age"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", str(out) + ".png")
