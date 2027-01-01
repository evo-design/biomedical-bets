"""Figure 2: the VWA1 colocalization depends on the fine-mapped frame and the published value is a single-variant
posterior. (A, B) marginal pQTL z against FinnGen IBD z across chr1:1.0-1.8 Mb for VWA1 and MXRA8; (C) colocalization
PP4 in the credible-set and marginal frames; (D) Zhu et al. 2025 Supplementary Table 25: the reported single-variant
posterior for the nine named proteins against the bound it implies for the locus-level posterior.
Reads only results/ and numbers.json; writes figures/fig2.{pdf,png} and copies fig2.png to the site folder."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, save, audit_text, style_axes  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "vwa1-ibd"
N = json.loads((HERE / "numbers.json").read_text())
zw = pd.read_csv(R / "coloc_window_z.tsv", sep="\t")
t25 = pd.read_csv(R / "zhu2025_table25_bounds.tsv", sep="\t")
FS = 6
fig = new_figure(56)
H, Y0 = 40, 10

# ---------------------------------------------------------------- A, B: regional z-z
LEADS = {"rs115503338": PAL["blue"], "rs35564873": PAL["blue"], "rs3843248": PAL["violet_mid"],
         "rs112301494": PAL["magenta"]}
for k, (prot, x0, col, letter) in enumerate([("VWA1", 10, PAL["peach"], "A"), ("MXRA8", 50, PAL["sage"], "B")]):
    ax = mm_axes(fig, x0, Y0, 30, H)
    style_axes(ax)
    d = zw[zw.protein == prot]
    ax.axhline(0, color=PAL["mid"], lw=0.4, zorder=0)
    ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
    ax.scatter(d.z_pqtl, d.z_ibd, s=1.5, color=PAL["mid2"], lw=0, zorder=1)
    strong = d[d.z_pqtl.abs() > 5]
    ax.scatter(strong.z_pqtl, strong.z_ibd, s=2.5, color=col, lw=0, zorder=2, alpha=0.7)
    if prot == "VWA1":
        for rs, c in LEADS.items():
            r = d[d.rsids == rs]
            ax.scatter(r.z_pqtl, r.z_ibd, s=14, marker="D", color=c, edgecolor="white", lw=0.4, zorder=4)
        ax.set_xlim(-60, 45)
        ax.text(-57, 0.75, "rs115503338", fontsize=5.5, ha="left", va="top")
        ax.text(37, -0.6, "rs35564873", fontsize=5.5, ha="center", va="top")
        ax.text(-6, 7.0, "rs112301494", fontsize=5.5, ha="center", va="bottom")
    else:
        ax.set_xlim(-9, 9)
        ax.text(5.6, -6.6, "IBD lead", fontsize=5.5, ha="right", va="center")
    lead = N["finngen_lead"]
    r = d[d.rsids == lead["rsid"]]
    ax.scatter(r.z_pqtl, r.z_ibd, s=14, marker="o", facecolor="none", edgecolor=INK, lw=0.6, zorder=5)
    ax.set_ylim(-7.5, 8.5)
    ax.set_xlabel(f"{prot} pQTL z (marginal)")
    if k == 0:
        ax.set_ylabel("IBD z (FinnGen R12)")
    panel_letter(fig, ax, letter, dx_mm=-8 if k == 0 else -6)

# ---------------------------------------------------------------- C: PP4 by frame
ax = mm_axes(fig, 92, Y0, 24, H)
style_axes(ax)
vals = [("Credible\nsets", N["coloc_vwa1"]["PP4"], N["coloc_mxra8"]["PP4"]),
        ("Marginal", N["marginal"]["VWA1"]["PP4"], N["marginal"]["MXRA8"]["PP4"])]
w = 0.36
for i, (lab, v, m) in enumerate(vals):
    ax.bar(i - w / 2, v, width=w, color=PAL["magenta"], lw=0)
    ax.bar(i + w / 2, m, width=w, color=PAL["sage"], lw=0)
    if v < 0.01:   # a bar of height zero is invisible; mark its position
        ax.plot([i - w, i], [0.006, 0.006], color=PAL["magenta"], lw=1.2, solid_capstyle="butt")
ax.axhline(0.8, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([0, 1])
ax.set_xticklabels([v[0] for v in vals])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 1)
ax.set_ylabel("Colocalization with IBD (PP4)")
ax.legend(handles=[Line2D([], [], marker="s", ls="", ms=3.5, color=PAL["magenta"], label="VWA1"),
                   Line2D([], [], marker="s", ls="", ms=3.5, color=PAL["sage"], label="MXRA8")],
          loc="upper right", fontsize=5.5, bbox_to_anchor=(1.08, 1.02))
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: Zhu Table 25, nine named proteins
ax = mm_axes(fig, 136, Y0, 33, H)
style_axes(ax)
nine = t25[t25.named_in_text].sort_values("bound_pp4_p12_eq").reset_index(drop=True)
for i, r in nine.iterrows():
    c = PAL["magenta"] if r["Gene annotation"] == "VWA1" else PAL["ink2"]
    ax.plot([r.bound_pp4_p12_eq, r["SNP.PP.H4"]], [i, i], color=PAL["light"], lw=0.8, zorder=1)
    ax.scatter([r["SNP.PP.H4"]], [i], s=10, facecolor="white", edgecolor=c, lw=0.6, zorder=3)
    ax.scatter([r.bound_pp4_p12_eq], [i], s=10, color=c, lw=0, zorder=3)
ax.set_yticks(range(len(nine)))
ax.set_yticklabels(nine["Gene annotation"], fontsize=5.5)
ax.set_ylim(-0.7, len(nine) - 0.3)
ax.set_xlim(-0.02, 1.02)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("Posterior probability")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3, markerfacecolor="white", markeredgecolor=INK,
                          markeredgewidth=0.6, label="Reported, one variant"),
                   Line2D([], [], marker="o", ls="", ms=3, color=INK, label="Upper bound, locus")],
          loc="center", fontsize=5.5, bbox_to_anchor=(0.55, 0.36))
panel_letter(fig, ax, "D", dx_mm=-12)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", SITE / "fig2.png")
print("fig2 written")
