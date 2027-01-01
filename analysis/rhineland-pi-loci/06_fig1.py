"""Figure 1: the low-frequency PI loci carry the marks of a genotype error confined to part of the Rhineland sample."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, gene, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

R = HERE / "results"
num = json.load(open(HERE / "numbers.json"))
C_EX, C_DE, C_BOTH, C_CTRL, C_PIC = PAL["magenta"], PAL["blue"], PAL["sage"], PAL["mid"], PAL["sage"]
C_RARE = PAL["ink2"]  # panel A: rare leads in neutral gray, so magenta keeps one meaning (too common)
fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: PI share of credible sets by lead frequency
ax = mm_axes(fig, 12, 66, 50, 38)
style_axes(ax, grid=True)
sh = pd.read_csv(R / "pi_share_by_study.tsv", sep="\t").set_index("study")
order = ["Landstra", "Landstra without RONLY23", "Cadby", "Ottensmann", "Harshfield"]
labels = ["Landstra", "Landstra\nwithout\nthe 23", "Cadby", "Otten-\nsmann", "Harsh-\nfield"]
x = np.arange(len(order))
ax.bar(x - 0.19, 100 * sh.loc[order, "share_rare"], 0.36, color=C_RARE, label="Lead MAF < 0.05", zorder=2)
ax.bar(x + 0.19, 100 * sh.loc[order, "share_common"], 0.36, color=C_CTRL, label="Lead MAF ≥ 0.05", zorder=2)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylabel("PI or LPI credible sets (%)")
ax.set_ylim(0, 34)
ax.legend(loc="upper right", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: frequency in the summary statistics vs gnomAD
ax = mm_axes(fig, 76, 66, 40, 38)
style_axes(ax)
fp = pd.read_csv(R / "frequency_points.tsv", sep="\t")
fp["maf_file"] = np.minimum(fp.file_af, 1 - fp.file_af)
fp["maf_gn"] = np.minimum(fp.gn, 1 - fp.gn)
lo, hi = 1e-5, 0.15
xx = np.array([lo, hi])
ax.fill_between(xx, xx * 0.67, xx * 1.5, color=PAL["faint"], lw=0, zorder=0)
ax.plot(xx, xx, color=PAL["ink2"], lw=0.5, ls="--", zorder=1)
for s, c, m, sz, lab in [("CTRL", C_CTRL, "o", 7, "Matched rare non-PI leads"),
                         ("both", C_BOTH, "s", 14, "Rare PI leads, both cohorts"),
                         ("DEFICIT", C_DE, "o", 14, "Rhineland only, too rare"),
                         ("EXCESS", C_EX, "o", 14, "Rhineland only, too common")]:
    d = fp[fp["sub"] == s]
    ax.scatter(d.maf_gn, d.maf_file, s=sz, color=c, marker=m, lw=0, zorder=3 if s != "CTRL" else 2, label=lab)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(lo, hi)
ax.set_ylim(3e-3, 0.15)
ax.set_xlabel("MAF in gnomAD, non-Finnish European")
ax.set_ylabel("MAF in the summary statistics")
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.04), fontsize=5.5, handletextpad=0.1, labelspacing=0.2)
panel_letter(fig, ax, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: implied sample size
ax = mm_axes(fig, 131, 66, 36, 38)
style_axes(ax, grid=True)
pi = pd.read_csv(R / "rare_pi_leads.tsv", sep="\t")
grp = [("EXCESS", C_EX, 0), ("DEFICIT", C_DE, 0), ("both", C_BOTH, 1)]
rng = np.random.default_rng(1)
for s, c, xi in grp:
    d = pi[pi["sub"] == s]
    jit = (rng.random(len(d)) - 0.5) * 0.35
    ax.scatter(xi + jit, d.n_ratio, s=12, color=c, marker="s" if s == "both" else "o", lw=0, zorder=3)
ax.axhline(num["implied_rhineland_only"], color=PAL["ink2"], lw=0.5, ls="--", zorder=1)
ax.axhline(1.0, color=PAL["ink2"], lw=0.5, ls=":", zorder=1)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Rhineland\nonly (23)", "Both\ncohorts (4)"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0.7, 1.22)
ax.set_ylabel("Implied n / reported n")
panel_letter(fig, ax, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: replication in CLSA and GCKD
ax = mm_axes(fig, 12, 10, 92, 40)
style_axes(ax)
rp = pd.read_csv(R / "replication_pairs.tsv", sep="\t")
rp = rp[(rp.present) & (rp.testable == True)]
thr = num["replication_threshold_z"]
ax.axhspan(-thr, thr, color=PAL["faint"], lw=0, zorder=0)
ax.axhline(0, color=PAL["ink2"], lw=0.4, zorder=1)
for coh, m in (("CLSA", "o"), ("GCKD", "^")):
    d = rp[(rp.group == "RONLY23") & (rp.cohort == coh)]
    ax.scatter(d.zexp, d.signed_z, s=12, marker=m, color=C_DE, lw=0, alpha=0.85, zorder=3,
               label=f"Rhineland-only leads, {coh}")
    k = rp[(rp.group == "PICTRL") & (rp.cohort == coh)]
    ax.scatter(k.zexp, k.signed_z, s=16, marker=m, color=C_BOTH, lw=0, zorder=3, label=f"Common PI leads, {coh}")
mb = rp[rp.variant == "19_54171328_C_T"]
ax.annotate(gene("MBOAT7"), (mb.zexp.max(), mb.signed_z.max()), xytext=(4, 0), textcoords="offset points",
            fontsize=5.5, va="center")
ax.set_xlabel("Expected z at half the discovery effect")
ax.set_ylabel("Observed z, discovery direction")
ax.set_xlim(3.8, 7.4)
ax.set_ylim(-4, 16)
ax.set_yticks([0, 5, 10, 15])
ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.6), fontsize=5.5, labelspacing=0.25, ncol=2, columnspacing=1.0)
panel_letter(fig, ax, "D", dx_mm=-10)

# ------------------------------------------------------------------ E: allele-frequency shift without an effect
ax = mm_axes(fig, 127, 10, 40, 40)
style_axes(ax)
sp = pd.read_csv(R / "subset_shift_points.tsv", sep="\t")
ax.axhline(1.0, color=PAL["ink2"], lw=0.4, zorder=1)
for g, c, s, lab in (("CTRL", C_CTRL, 6, "Matched controls"), ("PICTRL", C_PIC, 12, "Other PI loci"),
                     ("RONLY23", None, 12, None)):
    d = sp[sp.group == g]
    if g == "RONLY23":
        for sub, cc, lab2 in (("EXCESS", C_EX, "Too common"), ("DEFICIT", C_DE, "Too rare")):
            e = d[d["sub"] == sub]
            ax.scatter(e.z, np.exp(e.log_ratio), s=s, color=cc, lw=0, zorder=3, label=lab2)
    else:
        ax.scatter(d.z, np.exp(d.log_ratio), s=s, color=c, lw=0, zorder=2, label=lab)
ax.set_yscale("log")
ax.set_yticks([0.5, 0.8, 1, 1.25, 1.6, 2])
ax.set_yticklabels(["0.5", "0.8", "1", "1.25", "1.6", "2"])
ax.minorticks_off()
ax.set_ylim(0.45, 2.2)  # one too-rare variant shifts down to 0.51 and 0.64
ax.set_xlim(-6.5, 6.5)
ax.set_xlabel("z for the sparse PI species")
ax.set_ylabel("Allele frequency, measured\nparticipants / all participants")
ax.legend(loc="upper left", fontsize=5.5, labelspacing=0.2, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "E", dx_mm=-12)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "rhineland-pi-loci"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
