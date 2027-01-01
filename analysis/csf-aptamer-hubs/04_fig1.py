"""Figure 1: two missense variants move several unrelated SomaScan aptamers in spinal fluid, but spinal-fluid Olink
assays of the same proteins do not move; AGT itself and TGFBI by platform; how often one region moves many aptamers;
and plasma KRT18 variants read in spinal fluid.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies fig1.png to
site/assets/figures/csf-aptamer-hubs/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
H = pd.read_csv(RES / "hub_effects.tsv", sep="\t")
K = pd.read_csv(RES / "krt18_controls_aligned.tsv", sep="\t")
loci = pd.read_csv(RES / "specificity_loci.tsv", sep="\t")
SOMA, OLINK, MS = PAL["magenta"], PAL["blue"], PAL["sage"]  # colors mark the platform in every panel


def row(rs, target, assay, fluid, cohort):
    g = H[(H.variant == rs) & (H.target == target) & (H.assay == assay) & (H.fluid == fluid) & (H.cohort == cohort)]
    if len(g) != 1:
        raise SystemExit(f"{len(g)} rows for {rs} {target} {assay} {fluid} {cohort}")
    return g.iloc[0]


def zpanel(ax, rs, groups, xlim, xticks, label_x):
    """Dot plot of z for each readout, grouped; open circles mark the z expected on Olink from the SomaScan effect."""
    y = 0
    ys = []
    for title, color, items in groups:
        y -= 0.4
        ax.text(label_x, y, title, fontsize=6, ha="right", va="center", style="italic")
        y -= 1
        for target, assay, fluid, cohort, lab in items:
            r = row(rs, target, assay, fluid, cohort)
            z = float(np.clip(r.z, xlim[0], xlim[1]))
            ax.scatter([z], [y], s=12, color=color, lw=0, zorder=3)
            if assay == "Olink" and fluid == "CSF":
                s = row(rs, target, "SomaScan", "CSF", "Western 2024")
                ze = s.beta / r.se
                ax.plot([ze, z], [y, y], color=color, lw=0.5, ls=(0, (2, 1.5)), zorder=2)
                ax.scatter([ze], [y], s=12, facecolor="white", edgecolor=color, lw=0.7, zorder=3)
            ax.text(label_x, y, lab, fontsize=6, ha="right", va="center")
            ys.append(y)
            y -= 1
        y -= 0.3
    ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
    for v in (-5.45, 5.45):          # |z| for P = 5e-8
        if xlim[0] < v < xlim[1]:
            ax.axvline(v, color=PAL["light"], lw=0.5, zorder=0)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_ylim(y + 0.6, 0.2)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)


FIG_H = 140
fig = new_figure(FIG_H)


def title(x_mm, y_mm, text):
    fig.text(x_mm / 171.9, y_mm / FIG_H, text, fontsize=7, ha="left", va="center")


# ---------------------------------------------------------------- A: PNPO R116Q (rs17679445-A)
ax = mm_axes(fig, 42, 70, 40, 62)
style_axes(ax)
W24, CSF = "Western 2024", "CSF"
zpanel(ax, "rs17679445", [
    ("Spinal fluid, SomaScan", SOMA, [
        ("KRT18", "SomaScan", CSF, W24, "KRT18"),
        ("PNPO", "SomaScan", CSF, W24, "PNPO"),
        ("PLA2G2E (aptamer 13670)", "SomaScan", CSF, W24, "PLA2G2E (13670)"),
        ("MGAT4C", "SomaScan", CSF, W24, "MGAT4C"),
        ("PLA2G2E (aptamer 2447)", "SomaScan", CSF, W24, "PLA2G2E (2447)")]),
    ("Spinal fluid, Olink", OLINK, [("KRT18", "Olink", CSF, "Western 2026", "KRT18")]),
    ("Plasma, SomaScan", SOMA, [
        ("KRT18", "SomaScan", "plasma", "QBB", "KRT18 (Qatar)"),
        ("PNPO", "SomaScan", "plasma", "Yang 2025", "PNPO (US)"),
        ("PLA2G2E (aptamer 13670)", "SomaScan", "plasma", "Yang 2025", "PLA2G2E (13670, US)")]),
    ("Plasma, Olink", OLINK, [("KRT18", "Olink", "plasma", "UKB-PPP", "KRT18 (UK Biobank)")]),
], xlim=(-34, 6), xticks=[-30, -20, -10, 0], label_x=-35.5)
ax.set_xlabel("z per A allele")
title(7, 135.6, f"{gene('PNPO')} R116Q (rs17679445)")
panel_letter(fig, ax, "A", dx_mm=-40)

# ---------------------------------------------------------------- B: AGT haplotype (rs4762-A)
ax = mm_axes(fig, 128, 70, 40, 62)
style_axes(ax)
zpanel(ax, "rs4762", [
    ("Spinal fluid, SomaScan", SOMA, [(t, "SomaScan", CSF, W24, t) for t in
                                      ("PUS7", "SPRN", "TPMT", "TG", "RFESD", "PGK1", "HRAS", "SLIT3")]),
    ("Spinal fluid, Olink", OLINK, [(t, "Olink", CSF, "Western 2026", t) for t in ("TPMT", "TG", "HRAS")]),
    ("Plasma, SomaScan", SOMA, [
        ("PUS7", "SomaScan", "plasma", "Shetland", "PUS7 (Shetland)"),
        ("SPRN", "SomaScan", "plasma", "Yang 2025", "SPRN (US)"),
        ("SLIT3", "SomaScan", "plasma", "Yang 2025", "SLIT3 (US)")]),
], xlim=(-4, 28), xticks=[0, 10, 20], label_x=-5.2)
ax.set_xlabel("z per A allele")
title(99, 135.6, f"{gene('AGT')} haplotype (rs4762)")
panel_letter(fig, ax, "B", dx_mm=-34)

# ---------------------------------------------------------------- C: AGT itself and TGFBI at rs4762, by platform
ax = mm_axes(fig, 42, 12, 34, 44)
style_axes(ax)
items = [("AGT", "SomaScan", CSF, W24, "AGT, spinal fluid, SomaScan", SOMA),
         ("AGT", "Olink", CSF, "Western 2026", "AGT, spinal fluid, Olink", OLINK),
         ("AGT", "Olink", "plasma", "UKB-PPP", "AGT, plasma, Olink", OLINK),
         ("AGT", "mass spectrometry", "plasma", "Niu 2025", "AGT, plasma, mass spec.", MS),
         ("TGFBI", "Olink", "plasma", "UKB-PPP", "TGFBI, plasma, Olink", OLINK),
         ("TGFBI", "mass spectrometry", "plasma", "Niu 2025", "TGFBI, plasma, mass spec.", MS)]
for i, (t, assay, fluid, cohort, lab, c) in enumerate(items):
    r = row("rs4762", t, assay, fluid, cohort)
    y = -i - (0.6 if i >= 4 else 0)
    ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [y, y], color=c, lw=0.8)
    ax.scatter([r.beta], [y], s=12, color=c, lw=0, zorder=3)
    ax.text(-0.53, y, lab, fontsize=6, ha="right", va="center")
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_xlim(-0.5, 0.75)
ax.set_xticks([-0.4, 0, 0.4])
ax.set_ylim(-6.2, 0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Effect per rs4762-A (SD)")
panel_letter(fig, ax, "C", dx_mm=-40)

# ---------------------------------------------------------------- D: proteins per region, spinal-fluid SomaScan
ax = mm_axes(fig, 92, 12, 34, 44)
style_axes(ax)
S = N["specificity"]
cap = 20
k = np.minimum(loci.n_traits.values, cap)
vals, cnt = np.unique(k, return_counts=True)
ax.bar(vals, cnt, width=0.8, color=PAL["mid"], lw=0)
for n_tr, lab in [(S["pnpo_locus_traits"], gene("PNPO")), (S["agt_locus_traits"], gene("AGT"))]:
    h = cnt[vals == n_tr][0]
    ax.bar([n_tr], [h], width=0.8, color=SOMA, lw=0)
    ax.text(n_tr, h * 1.3, lab, fontsize=6, ha="center", va="bottom", rotation=90)
ax.set_yscale("log")
ax.set_ylim(0.7, 1500)
ax.set_xlim(0.2, cap + 0.8)
ax.set_xticks([1, 5, 10, 15, 20])
ax.set_xticklabels(["1", "5", "10", "15", "\u226520"])
ax.set_xlabel("Proteins linked to the region")
ax.set_ylabel(f"Regions (of {S['n_loci']})")
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: plasma KRT18 variants read in spinal fluid
ax = mm_axes(fig, 142, 12, 26, 44)
style_axes(ax)
cols = [("plasma", "Olink", "Plasma\nOlink", OLINK), ("CSF", "Olink", "Spinal\nfluid\nOlink", OLINK),
        ("CSF", "SomaScan", "Spinal\nfluid\nSomaScan", SOMA)]
for i, (fluid, assay, lab, c) in enumerate(cols):
    g = K[(K.fluid == fluid) & (K.assay == assay)].sort_values("variant")
    x = i + np.linspace(-0.15, 0.15, len(g)) if len(g) > 1 else np.array([i])
    ax.scatter(x, g.z_up, s=10, color=c, lw=0, zorder=3)
    if fluid == "CSF" and assay == "Olink":
        ax.scatter(x, g.z_expected, s=10, facecolor="white", edgecolor=c, lw=0.7, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=0)
ax.set_xticks(range(len(cols)))
ax.set_xticklabels([c[2] for c in cols], fontsize=6)
ax.set_xlim(-0.5, len(cols) - 0.5)
ax.set_ylim(-3, 16)
ax.set_ylabel("KRT18, z per plasma-raising allele")
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "csf-aptamer-hubs"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
print("wrote figures/fig1")
