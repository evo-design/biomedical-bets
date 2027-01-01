"""Make the four-panel comparison from the donor tables."""
from pathlib import Path
import shutil
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes
from paths import REPO

OUT = HERE / "results"
# Panel A colors cell types; panels B and D color age groups with a separate pair.
AGE = {"infant": "sage", "toddler": "mid", "older": "magenta"}
d = pd.read_table(OUT / "donor_ratios.tsv")
v = pd.read_table(OUT / "velmeshev.tsv")
j = pd.read_table(OUT / "jeffries.tsv")
checks = pd.read_table(OUT / "contrasts.tsv", index_col="comparison")
fig = new_figure(52)


def panel(x, w, letter, offset):
    ax = mm_axes(fig, x, 10, w, 35)
    style_axes(ax, grid=letter != "C")
    panel_letter(fig, ax, letter, dx_mm=offset, dy_mm=2)
    return ax


def points(ax, x, values, color, marker="o", width=0.12):
    values = np.asarray(values)
    positions = np.linspace(-width, width, len(values))
    ax.scatter(x + positions, values, color=PAL[color], edgecolor="white",
               lw=0.3, s=14, marker=marker, zorder=3)
    median = 2**np.median(np.log2(values))
    ax.plot([x-width-.04, x+width+.04], [median, median], lw=0.8, color=PAL["ink"], zorder=4)


a = panel(12, 33, "A", -10.5)
for k, mask in enumerate([d.age < 1, d.age.between(1, 3, inclusive="left"), d.age >= 3]):
    points(a, k-.19, 2**d.ex[mask], "blue")
    points(a, k+.19, 2**d.lx[mask], "violet")
a.set(xticks=[0, 1, 2], xticklabels=["<1", "1–2", "3–17"], xlim=(-.51, 2.51),
      ylim=(0, 750), yticks=[0, 200, 400, 600], xlabel="Age (years)",
      ylabel=f"{gene('SCN1A')} RNA (CPM + 1)")
for label, color in [("Excitatory", "blue"), ("Inhibitory", "violet")]:
    a.scatter([], [], color=PAL[color], s=13, label=label)
a.legend(ncol=2, columnspacing=.7, loc="lower center", bbox_to_anchor=(.5, 1))

b = panel(56, 29, "B", -8)
for mask, group, label in [(d.age < 1, "infant", "<1"), (d.age.between(1, 3, inclusive="left"), "toddler", "1–2"),
                           (d.age >= 3, "older", "3–17")]:
    b.scatter(d.age[mask], d.ratio[mask], s=14, color=PAL[AGE[group]], edgecolor="white", lw=.3, zorder=3,
              label=label)
b.legend(loc="upper left", handletextpad=.1, borderaxespad=.2, labelspacing=.25)
b.set_xscale("function", functions=(np.log1p, np.expm1))
b.set(xlim=(-.15, 20), ylim=(.10, .61), yticks=[.2, .3, .4, .5, .6], xlabel="Age (years)",
      ylabel="Excitatory / inhibitory")
b.set_xticks([0, 1, 3, 8, 17], [0, 1, 3, 8, 17])

c = panel(108, 22, "C", -19)
labels = {
    "paired": "Main groups", "at_least_100": "≥100 nuclei", "area9": "Area 9",
    "all_inhibitory": "All inhibitory", "SCN2A": gene("SCN2A"), "SCN8A": gene("SCN8A")
}
c.axvline(1, color=PAL["mid"], lw=.6, zorder=1)
for row, name in enumerate(labels):
    t = checks.loc[name]
    color = PAL["ink2"] if row < 4 else PAL["mid"]
    c.plot([t.low, t.high], [row, row], lw=1, color=color)
    c.scatter(t.fold, row, color=color, s=13, zorder=3)
c.set(yticks=list(range(len(labels))), yticklabels=list(labels.values()), ylim=(5.5, -.5),
      xticks=[.5, 1, 1.5, 2], xticklabels=["0.5", "1", "1.5", "2"], xlim=(.43, 2.42),
      xlabel="Older / infant ratio")

e = panel(142, 28, "D", -8)
for k, (ratio, age) in enumerate([(v.ratio, v.years), (j.ext / j["inb-pv"], j.age),
                                 (j.ext / j["inb-sst"], j.age)]):
    points(e, k-.19, ratio[age < 1], AGE["infant"], width=.08)
    points(e, k+.19, ratio[age >= 3], AGE["older"], width=.11)
e.set(xticks=[0, 1, 2], xticklabels=[f"{gene('LHX6')}+\nVelmeshev", "PV\nJeffries", "SST\nJeffries"],
      xlim=(-.48, 2.49), ylim=(.12, 1.01), yticks=[.2, .4, .6, .8, 1.0], ylabel="Excitatory / inhibitory")
for label, color in [("Infant", AGE["infant"]), ("Older", AGE["older"])]:
    e.scatter([], [], color=PAL[color], s=13, label=label)
e.legend(ncol=2, columnspacing=.7, loc="lower center", bbox_to_anchor=(.5, 1))

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
site = REPO / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", site / "fig1.png")
