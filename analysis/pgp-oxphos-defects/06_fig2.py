"""Figure 2: PGP under drug lesions of mitochondria, where it aggravates and where it does not. Reads results/ only."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

sys.path.insert(0, str(HERE))
from common import RES, load  # noqa: E402

s, dm = load("screens.json"), load("depmap.json")
bt = pd.read_csv(RES / "hek293_betas.tsv", sep="\t", index_col=0)
hist = pd.read_csv(RES / "hek293_hist.tsv", sep="\t")
dp = pd.read_csv(RES / "depmap_pgp.tsv", sep="\t")
OX_C, CAL_C, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]
rng = np.random.default_rng(0)

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: HEK293 betas, ethanol vs chloramphenicol
ax = mm_axes(fig, 13, 64, 40, 40)
style_axes(ax)
other = bt[~bt.ribo]
ax.scatter(other.beta_EtOH, other.beta_CAP, s=0.8, c=GREY, lw=0, rasterized=True, zorder=2)
rb = bt[bt.ribo]
ax.scatter(rb.beta_EtOH, rb.beta_CAP, s=3, c=PAL["violet_mid"], lw=0, zorder=3)
vals = bt[["beta_EtOH", "beta_CAP"]].to_numpy()
lim = (min(-2.6, vals.min() - 0.05), max(1.0, vals.max() + 0.05))   # cover every gene
ax.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
for g, c, dx, dy in (("PGP", OX_C, 0.12, -0.12), ("PFKP", CAL_C, 0.12, -0.05), ("GOT1", CAL_C, -0.15, 0.22)):
    x, y = bt.at[g, "beta_EtOH"], bt.at[g, "beta_CAP"]
    ax.scatter(x, y, s=12, c=c, lw=0, zorder=5)
    ax.text(x + dx, y + dy, gene(g), fontsize=6, ha="left" if dx > 0 else "right", va="center")
ax.set_xlim(lim)
ax.set_ylim(lim)
ax.set_xticks([-2, -1, 0, 1])
ax.set_yticks([-2, -1, 0, 1])
ax.set_xlabel("Gene score, vehicle (beta)")
ax.set_ylabel("Gene score, chloramphenicol (beta)")

# ------------------------------------------------------------------ B: chloramphenicol-specific score distribution
ax = mm_axes(fig, 66, 64, 40, 40)
style_axes(ax)
mid = (hist.lo + hist.hi) / 2
wbin = float((hist.hi - hist.lo).iloc[0])
ax.bar(mid, 100 * hist.n_all / hist.n_all.sum(), wbin, color=PAL["light"], lw=0, label="All genes")
ax.step(mid, 100 * hist.n_ribo / hist.n_ribo.sum(), where="mid", color=PAL["violet_mid"], lw=0.8,
        label="Mitochondrial ribosome")
for g, c, yy, ha in (("PGP", OX_C, 30, "center"), ("PFKP", CAL_C, 30, "center"), ("GOT1", CAL_C, 26, "center")):
    v = s["hek293"]["CAP"][g]["score"]
    ax.plot([v, v], [0, yy - 1], color=c, lw=0.7)
    ax.text(v, yy, gene(g), fontsize=6, ha=ha, va="bottom")
ax.set_xlim(-1.4, 1.0)
ax.set_ylim(0, 36)
ax.set_xlabel("Chloramphenicol minus vehicle")
ax.set_ylabel("Genes (%)")
ax.legend(loc="upper right", bbox_to_anchor=(1.1, 1.02), fontsize=5.5)

# ------------------------------------------------------------------ C: PGP percentile across lesion screens
k, h = s["k562_to2019"], s["hek293"]
rows = [  # label, percentile (fraction), class
    ("K562 piericidin (I)", k["piericidin"]["PGP"]["pct"], "etc"),
    ("K562 metformin (I)", k["metformin"]["PGP"]["pct"], "etc"),
    ("NALM-6 mubritinib (I)", s["mubritinib"]["pct"], "etc"),
    ("K562 antimycin (III)", k["antimycin"]["PGP"]["pct"], "etc"),
    ("K562 oligomycin (V)", k["oligomycin"]["PGP"]["pct"], "etc"),
    ("K562 antimycin + oligomycin", k["AO"]["PGP"]["pct"], "etc"),
    ("HEK293 chloramphenicol", h["CAP"]["PGP"]["pct"], "tl"),
    ("HEK293 chloramphenicol + actinonin", h["ACTCAP"]["PGP"]["pct"], "tl"),
    ("K562 chloramphenicol", k["chloramphenicol"]["PGP"]["pct"], "tl"),
    ("HEK293 actinonin", h["ACT"]["PGP"]["pct"], "tl"),
    ("K562 ethidium bromide", k["ethidium_bromide"]["PGP"]["pct"], "dna"),
    ("RKO IMT1", s["imt1"]["pct"], "dna"),
    ("NALM-6 ONC201", s["onc"]["ONC201"]["PGP"]["pct"], "clpp"),
    ("NALM-6 ONC212", s["onc"]["ONC212"]["PGP"]["pct"], "clpp"),
]
CC = {"etc": PAL["blue"], "tl": PAL["violet"], "dna": PAL["sage"], "clpp": PAL["mauve"]}
NAME = {"etc": "Respiratory chain or ATP synthase", "tl": "Mitochondrial translation",
        "dna": "mtDNA loss or transcription", "clpp": "ClpP activation"}
ax = mm_axes(fig, 141, 11, 28, 80)
style_axes(ax)
ys = np.arange(len(rows))[::-1]
for (lab, p, c), y in zip(rows, ys):
    ax.plot([100 * p, 100], [y, y], color=PAL["light"], lw=0.6, zorder=1)
    ax.scatter(100 * p, y, s=14, c=CC[c], lw=0, zorder=3, clip_on=False)
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows], fontsize=6)
ax.set_xscale("log")
ax.set_xlim(0.01, 100)
ax.set_xticks([0.01, 0.1, 1, 10, 100])
ax.set_xticklabels(["0.01", "0.1", "1", "10", "100"])
ax.minorticks_off()
for v in (25, 75):
    ax.axvline(v, color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)), zorder=0)
ax.set_xlabel(f"{gene('PGP')} percentile among genes\n(low = more depleted)")
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.5, mfc=CC[c], mec="none", label=NAME[c]) for c in CC],
          loc="lower left", bbox_to_anchor=(-0.9, 1.01), ncol=1, fontsize=5.5)

# ------------------------------------------------------------------ D: DepMap, complex I-low lines
ax = mm_axes(fig, 13, 11, 93, 36)
style_axes(ax)
genes = ["PGP", "GOT1", "PFKP"]
for i, g in enumerate(genes):
    for j, (lowflag, c) in enumerate(((False, GREY), (True, OX_C if g == "PGP" else CAL_C))):
        v = dp.loc[dp.ci_low == lowflag, f"{g}_gene_effect"].dropna()
        x0 = 3 * i + j
        ax.scatter(x0 + rng.uniform(-0.3, 0.3, len(v)), v, s=1.5, c=c, lw=0, rasterized=True, zorder=2)
        q1, md, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([x0 - 0.38, x0 + 0.38], [md, md], color=PAL["ink"], lw=0.9, zorder=4)
        ax.plot([x0, x0], [q1, q3], color=PAL["ink"], lw=0.6, zorder=4)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
nl, nr = dm["n_low"], dm["n_lines"] - dm["n_low"]
ax.set_xticks([0, 1, 3, 4, 6, 7])
ax.set_xticklabels([f"Other\n({nr})", f"Complex I-low\n({nl})"] * 3, fontsize=5.5)
# gene labels sit above the highest line; limits cover every line
d_vals = dp[[f"{g}_gene_effect" for g in genes]].to_numpy().ravel()
d_vals = d_vals[np.isfinite(d_vals)]
lab_y = max(0.62, d_vals.max() + 0.04)
for i, g in enumerate(genes):
    ax.text(3 * i + 0.5, lab_y, gene(g), ha="center", va="bottom", fontsize=6.5)
ax.set_ylim(min(-1.3, d_vals.min() - 0.05), lab_y + 0.13)
ax.set_xlim(-0.6, 7.6)
ax.set_ylabel("Gene effect (Chronos)")

for a, l in zip(fig.axes, "ABCD"):
    panel_letter(fig, a, l, dx_mm=-11 if l != "C" else -33, dy_mm=0.5 if l != "C" else 12.5)
audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "pgp-oxphos-defects"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", site / "fig2.png")
print("fig2 written")
