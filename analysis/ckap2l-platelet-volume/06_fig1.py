#!/usr/bin/env python3
"""Figure 1: truncating CKAP2L variants lower mean platelet volume and raise platelet distribution width.

Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies the PNG to the site.
"""
import csv
import json
import shutil

import numpy as np

from gb_common import AN, RES, aid
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes

N = json.loads((AN / "numbers.json").read_text())
D = N["derived"]


def tsv(name):
    with open(RES / name) as f:
        return list(csv.DictReader(f, delimiter="\t"))


fig = new_figure(height_mm=112)

# A: per-variant MPV effects along the protein -------------------------------------------------------------------
ax = mm_axes(fig, 14, 66, 96, 40)
style_axes(ax)
plen = json.loads((RES / "numbers_01.json").read_text())["cds_length_nt"] // 3
var = [r for r in tsv("variants_30100.tsv") if float(r["ac"]) >= 3 and not r["merged_into"]]
mis = tsv("missense.tsv")
ax.axhline(0, color=PAL["mid"], lw=0.5)
ax.axhline(N["as_30100_all_beta"], color=PAL["blue"], lw=0.6, ls="--")
for r in var:
    x, y, ac = int(r["aa"]), float(r["beta"]), float(r["ac"])
    ax.plot([x, x], [0, y], color=PAL["mid"], lw=0.5, zorder=1)
    ax.scatter(x, y, s=4 + 1.6 * ac, color=PAL["blue"], edgecolor="white", lw=0.3, zorder=3)
for r in mis:
    x, y = int(r["aa"]), float(r["mpv_beta"])
    lead = r["variant_id"] == "2-112738876-G-A"
    ax.plot([x, x], [0, y], color=PAL["mid"], lw=0.5, zorder=1)
    ax.scatter(x, y, s=22 if lead else 14, marker="D", color=PAL["magenta"] if lead else PAL["magenta_light"],
               edgecolor=PAL["magenta"], lw=0.5, zorder=4)
pos = {r["hgvsp"].split("p.")[1]: (int(r["aa"]), float(r["mpv_beta"])) for r in mis}
ax.text(pos["Arg729Cys"][0] + 10, pos["Arg729Cys"][1], "p.Arg729Cys", fontsize=5.5, ha="left", va="center")
ax.text(pos["Ala585Thr"][0], pos["Ala585Thr"][1] - 0.09, "p.Ala585Thr", fontsize=5.5, ha="center", va="top")
ax.text(pos["Arg688Gln"][0] + 12, pos["Arg688Gln"][1] - 0.05, "p.Arg688Gln\np.Arg689His", fontsize=5.5, ha="left",
        va="top")
ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
    (1, 0.13), plen - 1, 0.07, facecolor=PAL["light"], edgecolor=PAL["ink2"], lw=0.4, clip_on=False))
ax.text(plen / 2, 0.165, "CKAP2L protein", fontsize=5.5, ha="center", va="center")
ax.set_xlim(-5, plen + 85)
ax.set_ylim(-1.55, 0.25)
ax.set_xlabel("Amino-acid position")
ax.set_ylabel("MPV effect per allele (SD)")
ax.scatter([], [], s=4 + 1.6 * 10, color=PAL["blue"], label="Truncating (allele count 3 or more)")
ax.scatter([], [], s=14, marker="D", color=PAL["magenta_light"], edgecolor=PAL["magenta"], lw=0.5,
           label="Missense lowering MPV")
ax.plot([], [], color=PAL["blue"], lw=0.6, ls="--", label="Pooled truncating effect")
ax.legend(loc="lower left", ncol=3, fontsize=5.5, columnspacing=1.0, bbox_to_anchor=(0.0, -0.02))
panel_letter(fig, ax, "A", dx_mm=-12)

# B: gene-burden z by mask --------------------------------------------------------------------------------------------
ax = mm_axes(fig, 124, 66, 45, 40)
style_axes(ax)
traits = [("30080", "Count"), ("30090", "PCT"), ("30100", "MPV"), ("30110", "PDW")]
masks = [("pLoF", "Truncating", PAL["blue"]), ("missenseLC", "Missense", PAL["magenta_light"]),
         ("synonymous", "Synonymous", PAL["mid"])]
w = 0.26
lim = -10
for i, (mk, ml, col) in enumerate(masks):
    zs = [N[f"burden_{mk}_{c}_z"] for c, _ in traits]
    xs = np.arange(len(traits)) + (i - 1) * w
    ax.bar(xs, [max(z, lim) for z in zs], width=w, color=col, edgecolor=PAL["ink2"] if mk == "missenseLC" else col,
           lw=0.3, label=ml)
    for x, z in zip(xs, zs):
        if z < lim:
            ax.plot([x - w / 2, x + w / 2], [lim + 0.6, lim + 0.9], color="white", lw=1.2)
ax.axhline(0, color=PAL["ink"], lw=0.5)
zt = float(__import__("scipy.stats", fromlist=["norm"]).norm.isf(6.7e-7 / 2))
for y in (-zt, zt):
    ax.axhline(y, color=PAL["mid"], lw=0.4, ls=":")
ax.set_xticks(range(len(traits)))
ax.set_xticklabels([t for _, t in traits])
ax.set_ylim(lim, 12)
ax.set_yticks([-10, -5, 0, 5, 10])
ax.set_ylabel("Gene-burden z")
ax.legend(loc="upper left", fontsize=5.5, ncol=1, bbox_to_anchor=(0.0, 1.04))
panel_letter(fig, ax, "B", dx_mm=-11)

# C: MPV against PDW per allele ---------------------------------------------------------------------------------------
ax = mm_axes(fig, 14, 12, 40, 38)
style_axes(ax)
ax.axhline(0, color=PAL["mid"], lw=0.5)
ax.axvline(0, color=PAL["mid"], lw=0.5)
b1, s1 = N["as_30100_all_beta"], N["as_30100_all_se"]
b2, s2 = N["as_30110_all_beta"], N["as_30110_all_se"]
ax.errorbar(b1, b2, xerr=1.96 * s1, yerr=1.96 * s2, fmt="o", ms=4.5, color=PAL["blue"], elinewidth=0.7, capsize=0,
            zorder=4)
ax.text(b1 + 0.03, b2 + 0.11, "Truncating,\npooled", fontsize=5.5, ha="left", va="bottom")
for r in mis:
    lead = r["variant_id"] == "2-112738876-G-A"
    x, y = float(r["mpv_beta"]), float(r["pdw_beta"])
    ax.errorbar(x, y, xerr=1.96 * float(r["mpv_se"]), yerr=1.96 * float(r["pdw_se"]), fmt="D", ms=4 if lead else 3.2,
                color=PAL["magenta"], mfc=PAL["magenta"] if lead else PAL["magenta_light"], elinewidth=0.6,
                capsize=0, zorder=3)
lead_x = next(float(r["mpv_beta"]) for r in mis if r["variant_id"] == "2-112738876-G-A")
ax.text(lead_x + 0.04, -0.06, "p.Arg729Cys", fontsize=5.5, ha="left", va="top")
ax.text(-0.965, -0.02, "Rare\nmissense", fontsize=5.5, ha="left", va="center")
ax.set_xlim(-1.0, 0.1)
ax.set_ylim(-0.25, 0.65)
ax.set_xlabel("MPV effect per allele (SD)")
ax.set_ylabel("PDW effect per allele (SD)")
panel_letter(fig, ax, "C", dx_mm=-12)

# D: leave-out checks -------------------------------------------------------------------------------------------------
ax = mm_axes(fig, 85, 12, 36, 38)
style_axes(ax)
fits = [("all", f"All {N['as_30100_n_variants']} variants"), ("drop_largest", "Without most carried"),
        ("drop_strongest", "Without strongest"), ("drop_two", "Without two strongest"),
        ("ac3", "Allele count 3 or more")]
for j, (c, col, off) in enumerate((("30100", PAL["blue"], 0.15), ("30110", PAL["blue"], -0.15))):
    for i, (f, _) in enumerate(fits):
        y = len(fits) - 1 - i + off
        b = N[f"as_{c}_{f}_beta"]
        ax.plot([D[f"as_{c}_{f}_lo"], D[f"as_{c}_{f}_hi"]], [y, y], color=col, lw=0.8)
        ax.plot(b, y, "o", ms=3.2, color=col)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_yticks(range(len(fits)))
ax.set_yticklabels([lab for _, lab in fits][::-1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.9, 0.6)
ax.set_ylim(-0.6, len(fits) - 0.1)
ax.set_xlabel("Pooled effect per allele (SD)")
ax.text(N["as_30100_all_beta"], len(fits) - 0.55, "MPV", fontsize=5.5, ha="center", va="bottom")
ax.text(N["as_30110_all_beta"], len(fits) - 0.55, "PDW", fontsize=5.5, ha="center", va="bottom")
panel_letter(fig, ax, "D", dx_mm=-34)

# E: phenome-wide burden P ----------------------------------------------------------------------------------------------
ax = mm_axes(fig, 135, 12, 34, 38)
style_axes(ax)
pw = sorted(({"aid": r["analysis_id"], "p": float(r["p_burden"])} for r in tsv("phewas_plof.tsv")),
            key=lambda r: (r["p"], r["aid"]))
lp = np.array([-np.log10(max(r["p"], 1e-300)) for r in pw])
rank = np.arange(1, len(pw) + 1)
ax.scatter(rank, lp, s=1.2, color=PAL["mid"], lw=0, rasterized=False)
for code, name, col in (("30100", "MPV", PAL["blue"]), ("30110", "PDW", PAL["blue"])):
    i = [r["aid"] for r in pw].index(aid(code))
    ax.scatter(rank[i], lp[i], s=14, color=col, zorder=3)
    ax.text(rank[i] * 1.9, lp[i], name, fontsize=5.5, va="center", ha="left")
ax.axhline(-np.log10(6.7e-7), color=PAL["ink2"], lw=0.5, ls="--")
ax.set_xscale("log")
ax.set_xticks([1, 10, 100, 1000])
ax.set_xticklabels(["1", "10", "100", "1,000"])
ax.set_xlim(0.7, len(pw) * 1.4)
ax.set_ylim(0, 16.5)
ax.set_xlabel("Phenotype rank")
ax.set_ylabel(r"Truncating burden $-$log$_{10}$ P")
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
out = AN / "figures" / "fig1"
save(fig, str(out))
site = AN.parents[1] / "site" / "assets" / "figures" / AN.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("fig1 written")
