"""Figure 2: low cardiac ART1 is shared by humans and several other mammals, holds at every human age, and does not
return in failing hearts. Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to
the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import AN, REPO, RES, SLUG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(AN / "numbers.json"))
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
SITE.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(5)
COL = {"high": PAL["magenta"], "intermediate": PAL["violet_mid"], "low": PAL["ink2"]}
FLOOR = 0.01
SHORT = {"Rhesus macaque": "rhesus", "Cynomolgus macaque": "cynomolgus", "Pig-tailed macaque": "pig-tailed",
         "Sooty mangabey": "mangabey"}
GLAB = {"Apes": "apes", "Monkeys": "monkeys", "Rodents and rabbit": "rodents,\nrabbit",
        "Carnivores and hoofed mammals": "dog and\nhoofed mammals", "Marsupial and monotreme": "marsupial,\nmonotreme"}


def ylog(v):
    return np.log10(np.asarray(v, dtype=float) + FLOOR)


def tpm_axis(ax, top=300):
    ticks = [0, 0.1, 1, 10, 100]
    ax.set_yticks(ylog(ticks))
    ax.set_yticklabels(["0", "0.1", "1", "10", "100"])
    ax.set_ylim(ylog(0) - 0.15, ylog(top))


fig = new_figure(63)
B, H = 15, 37

# (A) adult heart ART1 across mammals (Bgee), species median with experiment medians
ax = mm_axes(fig, 13, B, 96, H)
style_axes(ax)
sp = pd.read_csv(RES / "bgee_species.tsv", sep="\t")
sp = sp[sp.art1_heart_tpm.notna()].reset_index(drop=True)
x, xt, xl, gpos = 0, [], [], []
for grp, d in sp.groupby("group", sort=False):
    x0 = x
    for r in d.itertuples():
        ev = [float(t.split(":")[1]) for t in r.art1_heart_by_exp.split(";")]
        ax.scatter(np.full(len(ev), x) + rng.uniform(-0.18, 0.18, len(ev)), ylog(ev), s=4, color=PAL["mid"], lw=0, zorder=2)
        ax.scatter([x], ylog([r.art1_heart_tpm]), s=22, color=COL[sp.loc[r.Index, "class"]], lw=0, zorder=3)
        xt.append(x)
        xl.append(SHORT.get(r.label, r.label.lower()))
        x += 1
    gpos.append((x0, x - 1, grp))
    x += 0.7
for v in [2, 10]:
    ax.axhline(ylog(v), color=PAL["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
tpm_axis(ax)
ax.set_xticks(xt)
ax.set_xticklabels(xl, rotation=45, ha="right", rotation_mode="anchor", fontsize=6)
ax.set_xlim(-0.7, x - 0.5)
ax.set_ylabel(f"Adult heart {gene('ART1')} (TPM)")
for a, b, g in gpos:
    ax.plot([a - 0.3, b + 0.3], [ylog(300) - 0.02] * 2, color=PAL["ink"], lw=0.6, clip_on=False)
    ax.text((a + b) / 2, ylog(300) + 0.06, GLAB[g], ha="center", va="bottom", fontsize=5.5, linespacing=1.0)
panel_letter(fig, ax, "A", dx_mm=-11, dy_mm=7)

# (B) human heart ART1 from embryo to adult (Bgee libraries)
ax = mm_axes(fig, 120, B, 21, H)
style_axes(ax)
hh = pd.read_csv(RES / "bgee_human_heart_libraries.tsv", sep="\t")
G = ["prenatal", "postnatal, under 18 years", "adult"]
for i, g in enumerate(G):
    v = hh[hh.group == g].ART1.values
    ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), ylog(v), s=4, color=PAL["mid"], lw=0, zorder=2)
    ax.plot([i - 0.32, i + 0.32], [ylog(np.median(v))] * 2, color=PAL["ink"], lw=0.9, zorder=3)
ax.axhline(ylog(1), color=PAL["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
tpm_axis(ax)
ax.set_xticks(range(3))
ax.set_xticklabels(["prenatal", "under 18", "adult"], rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel(f"Human heart {gene('ART1')} (TPM)")
panel_letter(fig, ax, "B", dx_mm=-11, dy_mm=7)

# (C) failing and non-failing human left ventricles (MAGNet)
ax = mm_axes(fig, 152, B, 18, H)
style_axes(ax)
mg = pd.read_csv(RES / "magnet_samples_tpm.tsv", sep="\t")
E = [("Non-Failing Donor", "non-failing"), ("Dilated cardiomyopathy (DCM)", "dilated"),
     ("Hypertrophic cardiomyopathy (HCM)", "hypertrophic"), ("Peripartum cardiomyopathy (PPCM)", "peripartum")]
for i, (e, lab) in enumerate(E):
    v = mg[mg.etiology == e].ART1.values
    ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), ylog(v), s=2.5, color=PAL["mid"], lw=0, zorder=2)
    ax.plot([i - 0.32, i + 0.32], [ylog(np.median(v))] * 2, color=PAL["ink"], lw=0.9, zorder=3)
ax.axhline(ylog(1), color=PAL["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
tpm_axis(ax)
ax.set_xticks(range(len(E)))
ax.set_xticklabels([l for _, l in E], rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(E) - 0.4)
ax.set_ylabel(f"Left ventricle {gene('ART1')} (TPM)")
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=7)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
