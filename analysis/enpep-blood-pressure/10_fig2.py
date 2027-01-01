#!/usr/bin/env python3
"""Figure 2 for enpep-blood-pressure: the CSF signal belongs to the stop-gain, blood metabolites shift as expected for
lost APA activity, and a common allele with the opposite effect on CSF ENPEP lowers hypertension.
Reads results/ and numbers.json; writes figures/fig2.{pdf,png} and copies the PNG to the site."""
import json
import re
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
S = N["sumstats (01_sumstats.py)"]
P = N["public_rows (02_public_rows.py)"]
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "enpep-blood-pressure" / "fig2.png"
C_STOP, C_HAP, C_COMMON = PAL["magenta"], PAL["violet"], PAL["blue"]

fig = new_figure(height_mm=52)

# ------------------------------------------------------------------ A: CSF pQTL window
w = pd.read_csv(RES / "csf_enpep_window.tsv", sep="\t")
axA = mm_axes(fig, 14, 13, 45, 33)
x = w.base_pair_location / 1e6
axA.scatter(x, w.mlog10p, s=3, color=PAL["mid"], linewidth=0, zorder=2)
stop = S["csf_stop"]
hap = S["csf_next_best"]
com = S["csf_common_lead"]
axA.scatter([110510288 / 1e6], [S["csf_stop_mlog10p"]], s=18, color=C_STOP, zorder=4)
axA.scatter([hap["pos"] / 1e6], [hap["mlog10p"]], s=14, color=C_HAP, zorder=4)
axA.scatter([com["pos"] / 1e6], [-__import__("math").log10(com["p"])], s=14, color=C_COMMON, zorder=4)
axA.text(110510288 / 1e6 + 0.008, S["csf_stop_mlog10p"], "rs33966350\n(stop-gain)", ha="left", va="center", fontsize=6,
         linespacing=1.0)
axA.text(hap["pos"] / 1e6 - 0.008, hap["mlog10p"], "rs139051778", ha="right", va="center", fontsize=6)
axA.text(com["pos"] / 1e6 - 0.008, -__import__("math").log10(com["p"]) + 1.6, "rs2087160", ha="right", va="center",
         fontsize=6)
# ENPEP gene span under the points
g = P["enpep_gene"]
axA.plot([g["start"] / 1e6, g["end"] / 1e6], [-2.2, -2.2], color=INK, lw=1.6, solid_capstyle="butt", zorder=3)
axA.text((g["start"] + g["end"]) / 2e6, -3.6, "$\\mathcal{ENPEP}$", ha="center", va="top", fontsize=6)
axA.set_xlim(110.29, 110.61)
axA.set_ylim(-6.5, 26)
axA.set_yticks([0, 5, 10, 15, 20, 25])
axA.spines["left"].set_bounds(0, 25)
axA.set_xticks([110.3, 110.4, 110.5, 110.6])
axA.set_xticklabels(["110.3", "110.4", "110.5", "110.6"])
axA.set_xlabel("Chromosome 4 position (Mb)")
axA.set_ylabel("CSF ENPEP association\n(−log10 P)")
style_axes(axA)
panel_letter(fig, axA, "A", dx_mm=-13, dy_mm=1)

# ------------------------------------------------------------------ B: blood metabolites per A allele
gc = pd.read_csv(RES / "gwascat_rows.tsv", sep="\t")
m = gc[(gc.rsid == "rs33966350") & gc.accession.isin(
    ["GCST90300623", "GCST90300624", "GCST90300625", "GCST90300626", "GCST90300627", "GCST90300628",
     "GCST90299593", "GCST90299546"])].copy()


def short(t):
    t = t.replace("Metabolite levels (", "")[:-1]
    if "des-ala" in t:
        return "FpA, des-Ala"
    mm = re.match(r"Fibrinopeptide A \((\d+)-(\d+)\)", t)
    if mm:
        return f"FpA ({mm.group(1)}–{mm.group(2)})"
    return t.capitalize()


m["label"] = m.trait.map(short)
order = [f"FpA ({a}–{b})" for a, b in ((3, 15), (3, 16), (4, 15), (5, 16), (7, 16), (8, 16))] + \
        ["FpA, des-Ala", "Aspartate"]
m = m.set_index("label").loc[order].reset_index()
axB = mm_axes(fig, 88, 13, 24, 33)
for i, r in enumerate(m.itertuples()):
    col = PAL["blue"] if r.beta < 0 else PAL["magenta"]
    axB.plot([r.ci_lo, r.ci_hi], [i, i], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
    axB.scatter([r.beta], [i], s=14, color=col, zorder=3)
axB.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
axB.set_yticks(range(len(m)))
axB.set_yticklabels(m.label)
axB.set_ylim(len(m) - 0.5, -0.6)
axB.set_xlim(-2.4, 1.2)
axB.set_xticks([-2, -1, 0, 1])
axB.set_xticklabels(["−2", "−1", "0", "1"])
axB.set_xlabel("Blood level per A allele\n(study units)")
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-11, dy_mm=1)

# ------------------------------------------------------------------ C: CSF ENPEP versus hypertension, two alleles
axC = mm_axes(fig, 137, 13, 32, 33)
fs = P["finngen_htn_stop"]
fc = P["finngen_htn_rs6818198"]
pts = [("rs33966350-A", stop["beta"], stop["se"], fs["beta"], fs["se"], C_STOP),
       ("rs6818198-A", com["beta"], com["se"], fc["beta"], fc["se"], C_COMMON)]
for lab, bx, sx, by, sy, col in pts:
    axC.plot([bx - 1.96 * sx, bx + 1.96 * sx], [by, by], color=col, lw=0.9, zorder=2)
    axC.plot([bx, bx], [by - 1.96 * sy, by + 1.96 * sy], color=col, lw=0.9, zorder=2)
    axC.scatter([bx], [by], s=18, color=col, zorder=3)
axC.axhline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
axC.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
axC.text(stop["beta"] + 0.12, fs["beta"] + 0.035, "rs33966350-A\n(stop-gain)", ha="left", va="bottom",
         fontsize=6, linespacing=1.0)
axC.text(com["beta"] - 0.14, fc["beta"], "rs6818198-A", ha="right", va="center", fontsize=6)
axC.set_xlim(-1.7, 0.7)
axC.set_ylim(-0.09, 0.25)
axC.set_xticks([-1.5, -1.0, -0.5, 0, 0.5])
axC.set_xticklabels(["−1.5", "−1.0", "−0.5", "0", "0.5"])
axC.set_yticks([-0.05, 0, 0.05, 0.1, 0.15, 0.2])
axC.set_yticklabels(["−0.05", "0", "0.05", "0.10", "0.15", "0.20"])
axC.set_xlabel("CSF ENPEP per allele\n(study units)")
axC.set_ylabel("Hypertension per allele\n(log odds)")
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-14, dy_mm=1)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(f"{OUT}.png", SITE)
print("wrote", OUT, "and", SITE)
