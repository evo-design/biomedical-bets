"""Figure 2: other chr19 CNDP1 signals, binding specificity across KZFPs, and where the trans effect is seen
(reads results/ only)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import json  # noqa: E402
import shutil  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import FIG, HERE, RES, SITE  # noqa: E402
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((HERE / "numbers.json").read_text())
C1, C2, GR = PAL["magenta"], PAL["blue"], PAL["mid"]
fig = new_figure(height_mm=54)

# ---------------------------------------------------------------- A: chr19 CNDP1 credible sets
ax = mm_axes(fig, 11, 10, 36, 38)
style_axes(ax)
cs = pd.read_csv(RES / "ot_cndp1_credsets.tsv", sep="\t", dtype={"chromosome": str})
c19 = cs[cs.chromosome == "19"].copy()
c19["mlp"] = -(np.log10(c19.lead_pValueMantissa) + c19.lead_pValueExponent)
c19["mb"] = c19.pos / 1e6
mk = {"UKB_PPP_EUR": "o", "GCST": "s"}
for x in c19.itertuples():
    at = 23.6 < x.mb < 23.8
    c = C1 if at else GR
    m = "o" if x.projectId == "UKB_PPP_EUR" else "s"
    ax.plot(x.mb, x.mlp, m, color=c, ms=2.8 if m == "o" else 2.5, mec="none", zorder=3 if at else 2)
ax.axvspan(24.4, 27.2, color=PAL["faint"], lw=0, zorder=0)
ax.set_yscale("log")
ax.set_ylim(4, 1200)
ax.set_xlim(22.4, 28.3)
ax.set_xticks([23, 24, 25, 26, 27, 28])
ax.set_xlabel("Chromosome 19 position (Mb)")
ax.set_ylabel("Plasma CN1, \u2212log10 P")
ax.text(22.85, 100, f"{gene('ZNF91')}\nregion", fontsize=6, ha="center", va="bottom", linespacing=1.1)
ax.text(25.8, 6, "centromere", fontsize=6, ha="center", va="bottom")
ax.plot([], [], "o", color=GR, ms=2.8, mec="none", label="UKB-PPP")
ax.plot([], [], "s", color=GR, ms=2.5, mec="none", label="other studies")
ax.plot([], [], "o", color=C1, ms=2.8, mec="none", label=gene("ZNF675") + " alleles")
ax.legend(loc="upper right", bbox_to_anchor=(1.04, 1.04), fontsize=6, handletextpad=0.2)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- B: binding specificity across KZFPs
ax = mm_axes(fig, 58, 10, 28, 38)
style_axes(ax)
kc = pd.read_csv(RES / "kzfp_cndp1_counts.tsv", sep="\t")
ks = pd.read_csv(RES / "kzfp_cndp1_sites.tsv", sep="\t")
top = ks.groupby("kzfp").score_pct.max().rename("best").reset_index()
d = kc[kc.used].merge(top, on="kzfp")
for x in d.itertuples():
    c = C1 if x.kzfp == "ZNF675" else (C2 if x.kzfp == "ZNF765" else GR)
    ax.plot(100 * x.gene_rate_ge1, x.best, "o", color=c, ms=3.0, mec="none", zorder=3)
ax.axhline(90, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
for x in d.itertuples():
    if x.kzfp in ("ZNF675", "ZNF765", "ZNF534", "ZNF460"):
        dx, ha = (2.5, "left") if x.kzfp in ("ZNF765", "ZNF460") else (-2.5, "right")
        dy = {"ZNF675": 5, "ZNF460": 5, "ZNF534": -5, "ZNF765": 0}[x.kzfp]
        ax.text(100 * x.gene_rate_ge1 + dx, x.best + dy, x.kzfp, fontsize=6, ha=ha, va="center")
ax.set_xlim(0, 85)
ax.set_ylim(0, 102)
ax.set_xlabel("Genes with a peak (%)")
ax.set_ylabel("Best CNDP1 peak, score percentile")
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: liver CNDP1 RNA against plasma protein
ax = mm_axes(fig, 98, 10, 26, 38)
style_axes(ax)
g = N["gtex"]
lk = N["lookup"]
pts = [("rs8102710-T", lk["rs8102710_cndp1_plasma"]["beta"], g["cndp1_liver_rs8102710"], C1),
       ("rs4932922-A", lk["rs4932922_cndp1_plasma"]["beta"], g["cndp1_liver_rs4932922"], C2),
       ("cis lead", g["cislead_plasma_beta"], g["cndp1_liver_cislead"], PAL["blue_dark"])]
ax.plot([-0.4, 0.35], [-0.4, 0.35], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.axhline(0, color=PAL["light"], lw=0.6, zorder=0)
for lab, xp, d_, c in pts:
    ax.plot([xp, xp], [d_["lo_sd"], d_["hi_sd"]], color=c, lw=0.8)
    ax.plot(xp, d_["beta_sd"], "o", color=c, ms=3.2, mec="none")
ax.text(-0.36, 0.06, "rs8102710-T", fontsize=6, ha="left", va="bottom")
ax.text(0.19, -0.14, "rs4932922-A", fontsize=6, ha="center", va="top")
ax.text(0.25, 0.24, "cis lead", fontsize=6, ha="center", va="bottom")
ax.set_xlim(-0.4, 0.35)
ax.set_ylim(-0.4, 0.35)
ax.set_xlabel("Plasma CN1 (SD per allele)")
ax.set_ylabel(f"Liver {gene('CNDP1')} RNA (SD per allele)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: plasma, CSF, and brain
ax = mm_axes(fig, 147, 10, 21, 38)
style_axes(ax)
gt = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
br = gt[(gt.gene == "CNDP1") & gt.brain].sort_values("nes")
pl, cf, cl = lk["rs8102710_cndp1_plasma"], lk["rs8102710_cndp1_csf"], lk["csf_cis_lead"]
rows = [(3, pl, C1), (2, cf, C1), (1, cl, PAL["blue_dark"])]
for yi, d_, c in rows:
    ax.plot([d_["beta"] - 1.96 * d_["se"], d_["beta"] + 1.96 * d_["se"]], [yi, yi], color=c, lw=0.8)
    ax.plot(d_["beta"], yi, "o", color=c, ms=3.0, mec="none")
jit = np.linspace(-0.25, 0.25, len(br))
ax.scatter(br.beta_sd, 0 + jit, s=6, color=PAL["violet_mid"], edgecolor="none", zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks([3, 2, 1, 0])
ax.set_yticklabels(["Plasma protein", "CSF protein", "CSF, cis lead", "Brain RNA (13)"])
ax.set_ylim(-0.6, 3.6)
ax.set_xlim(-0.45, 0.25)
ax.set_xticks([-0.4, -0.2, 0, 0.2])
ax.set_xticklabels(["\u22120.4", "", "0", ""])
ax.set_xlabel("Effect (SD per allele)")
panel_letter(fig, ax, "D", dx_mm=-21)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote figures/fig2.pdf, figures/fig2.png and the site copy")
