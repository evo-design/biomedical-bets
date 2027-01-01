#!/usr/bin/env python3
"""Figure 1: over the exon that atlases call PTER's last exon, cortical RNA runs in the C1QL3 direction.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import shutil

from matplotlib.patches import Rectangle, FancyArrowPatch

from common import *  # noqa: F401,F403

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F401,F403

NUM = json.load(open(HERE / "numbers.json"))
G = pd.read_csv(RES / "gtex_exons.tsv", sep="\t")
E = pd.read_csv(RES / "encode_shares.tsv", sep="\t")
L = pd.read_csv(RES / "longread_libraries.tsv", sep="\t")
ENDS = pd.read_csv(RES / "longread_ends.tsv", sep="\t")
C_C1, C_PT, C_O = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(118)

# ------------------------------------------------------------------ (A) locus schematic, to scale
ax = mm_axes(fig, 8, 66, 98, 44)
x0, x1 = 16_503_500, 16_523_000
ax.set_xlim(x0, x1)
ax.set_ylim(0, 44)
ax.axis("off")
ax.axvspan(I[0], I[1], ymin=0.16, ymax=0.86, color=PAL["faint"], lw=0, zorder=0)
# PTER, plus strand
yp = 29
ax.plot([x0 + 200, I[0]], [yp, yp], color=INK, lw=0.6, zorder=1)
ax.add_patch(Rectangle((PTER_EX5[0], yp - 2.2), PTER_EX5[1] - PTER_EX5[0], 4.4, fc=C_PT, ec=INK, lw=0.5, zorder=2))
ax.add_patch(Rectangle((I[0], yp - 2.2), I[1] - I[0], 4.4, fc=PAL["blue_light"], ec=INK, lw=0.5, zorder=2))
ax.text(x0 + 200, yp + 4.5, f"{gene('PTER')} (plus strand)", ha="left", va="bottom", fontsize=6)
ax.text(PTER_EX5[0] + 70, yp - 4, "exon 5", ha="center", va="top", fontsize=6)
ax.text((I[0] + I[1]) / 2, yp + 4.5, "annotated last exon\n(GTEx exon 6)", ha="center", va="bottom", fontsize=6)
ax.add_patch(FancyArrowPatch((x0 + 1200, yp), (x0 + 2400, yp), arrowstyle="-|>", mutation_scale=5, color=INK,
                             lw=0.6, zorder=3))
# C1QL3, minus strand
yc = 14
ax.plot([C1QL3_LAST[1], C1QL3_EX1[0]], [yc, yc], color=INK, lw=0.6, zorder=1)
ax.add_patch(Rectangle((C1QL3_EX1[0], yc - 2.2), C1QL3_EX1[1] - C1QL3_EX1[0], 4.4, fc=C_C1, ec=INK, lw=0.5, zorder=2))
ax.add_patch(Rectangle((C1QL3_LAST[0], yc - 2.2), C1QL3_LAST[1] - C1QL3_LAST[0], 4.4, fc=PAL["magenta_light"],
                       ec=INK, lw=0.5, zorder=2))
ax.text(C1QL3_EX1[1], yc - 4.2, f"{gene('C1QL3')} (minus strand)", ha="right", va="top", fontsize=6)
ax.text((C1QL3_EX1[0] + C1QL3_EX1[1]) / 2, yc + 3.2, "exon 1", ha="center", va="bottom", fontsize=6)
ax.text((C1QL3_LAST[0] + C1QL3_LAST[1]) / 2, yc - 4.2, "last exon", ha="center", va="top", fontsize=6)
ax.add_patch(FancyArrowPatch((C1QL3_EX1[0] - 600, yc), (C1QL3_EX1[0] - 1800, yc), arrowstyle="-|>",
                             mutation_scale=5, color=INK, lw=0.6, zorder=3))
ax.plot([C1QL3_END, C1QL3_END], [yc - 2.2, yc + 5.5], color=INK, lw=0.6, zorder=3)
ax.text(C1QL3_END, yc + 6, "main 3′ end", ha="center", va="bottom", fontsize=6)
# scale bar
ax.plot([x1 - 2200, x1 - 200], [3, 3], color=INK, lw=0.8)
ax.text(x1 - 1200, 4, "2 kb", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-6)

# ------------------------------------------------------------------ (B) GTEx exon 6 / exon 3 density
ax = mm_axes(fig, 124, 70, 44, 40)
style_axes(ax)
nb, br = G[~G.brain], G[G.brain]
ax.scatter(nb.C1QL3_TPM, nb.density_ratio_6_over_3, s=9, color=C_O, lw=0, zorder=3)
ax.scatter(br.C1QL3_TPM, br.density_ratio_6_over_3, s=11, color=C_C1, lw=0, zorder=4)
ax.set_xscale("log")
ax.set_yscale("log")
ax.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (3, 3)), zorder=1)
for t, lab, dx, dy in [("Brain_Cortex", "cortex", 1.6, 0.55), ("Brain_Caudate_basal_ganglia", "caudate", 1.6, 4.5)]:
    r = G[G.tissue == t].iloc[0]
    ax.annotate(lab, (r.C1QL3_TPM, r.density_ratio_6_over_3), xytext=(r.C1QL3_TPM * dx, r.density_ratio_6_over_3 * dy),
                fontsize=6, ha="center", va="center",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=1, shrinkB=1.5))
ax.set_xlabel(f"{gene('C1QL3')} median TPM")
ax.set_ylabel("Exon 6 / exon 3 read density")
ax.set_xlim(0.03, 30)
ax.set_ylim(0.4, 500)
ax.set_xticks([0.1, 1, 10])
ax.set_xticklabels(["0.1", "1", "10"])
ax.set_yticks([1, 10, 100])
ax.set_yticklabels(["1", "10", "100"])
ax.minorticks_off()
panel_letter(fig, ax, "B", dx_mm=-11)

# ------------------------------------------------------------------ (C) ENCODE stranded share
ax = mm_axes(fig, 14, 12, 42, 42)
style_axes(ax)
rng = np.random.default_rng(1)
groups = [("dlpfc", "Adult\nDLPFC"), ("brain_other", "Other\nbrain"), ("nonbrain_adult", "Adult\nnon-brain")]
for i, (key, lab) in enumerate(groups):
    x = E[E.set.str.startswith("dlpfc")] if key == "dlpfc" else E[E.set == key]
    col = C_C1 if key != "nonbrain_adult" else C_O
    ax.scatter(i + rng.uniform(-0.22, 0.22, len(x)), 100 * x.minus_share_I, s=7, color=col, lw=0, zorder=3)
    m = 100 * x.minus_share_I.median()
    ax.plot([i - 0.32, i + 0.32], [m, m], color=INK, lw=0.8, zorder=4)
ax.set_xticks(range(3))
ax.set_xticklabels([f"{lab}\n({n})" for (_, lab), n in zip(groups, [
    NUM["encode"]["dlpfc_experiments"], NUM["encode"]["brain_other_samples"], NUM["encode"]["nonbrain_tissues"]])])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(-3, 103)
ax.set_ylabel("Signal on minus strand (%)")
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ (D) long reads per library
ax = mm_axes(fig, 72, 12, 40, 42)
style_axes(ax)
rng = np.random.default_rng(2)
cols = [("pacbio", "dlpfc", "Cortex\nPacBio"), ("ont", "dlpfc", "Cortex\nONT RNA"), ("pacbio", "nonbrain", "Non-brain\nPacBio")]
for i, (plat, st, lab) in enumerate(cols):
    x = L[(L.platform == plat) & (L.set == st)]
    ev = x[x.evaluable]
    col = C_C1 if st == "dlpfc" else C_O
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(ev)), 100 * ev.c1ql3_frac, s=7 + 0.08 * (ev.C1QL3_dir + ev.PTER_dir).clip(
        upper=400), color=col, lw=0, zorder=3, alpha=0.9)
    m = 100 * ev.c1ql3_frac.median()
    ax.plot([i - 0.3, i + 0.3], [m, m], color=INK, lw=0.8, zorder=4)
ax.set_xticks(range(3))
ax.set_xticklabels([f"{lab}\n({int(((L.platform == p) & (L.set == s) & L.evaluable).sum())})" for p, s, lab in cols])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(-3, 103)
ax.set_ylabel(f"Reads in {gene('C1QL3')} direction (%)")
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ (E) 3' ends of cortical PacBio reads
ax = mm_axes(fig, 126, 12, 42, 42)
style_axes(ax)
e = ENDS[ENDS.set == "dlpfc"]
bins = np.arange(16_510_400, 16_514_201, 100)
c1 = e[e.direction == "C1QL3"].end3.clip(bins[0], bins[-1] - 1)
pt = e[e.direction == "PTER"].end3.clip(bins[0], bins[-1] - 1)
ax.axvspan(I[0], I[1], color=PAL["faint"], lw=0, zorder=0)
ax.hist(c1, bins=bins, color=C_C1, lw=0, zorder=2, label=f"{gene('C1QL3')} direction")
ax.hist(pt, bins=bins, color=C_PT, lw=0, zorder=3, label=f"{gene('PTER')} direction")
ax.set_xlim(bins[0], bins[-1])
ax.set_xticks([16_511_000, 16_512_000, 16_513_000, 16_514_000])
ax.set_xticklabels(["16.511", "16.512", "16.513", "16.514"])
ax.set_xlabel("3′ end on chr10 (Mb)")
ax.set_ylabel("Cortical PacBio reads")
ax.legend(loc="upper right", fontsize=6)
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
