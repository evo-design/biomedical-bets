"""Figure 1: in TP53, MSH2, MLH1, and PTEN, alleles carried by another mammal are mostly benign in ClinVar, and within
ClinVar classes they score wild-type-like in saturation mutagenesis maps more often; AlphaMissense class absorbs the
signal."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((HERE / "numbers.json").read_text())
C = N["mave_carriage"]["classes"]
M = N["maps"]

fig = new_figure(height_mm=62)

# A: share of ClinVar missense alleles carried by at least one other mammal, by class
ax = mm_axes(fig, 33, 10, 38, 42)
order = [("BLB", "Benign or\nlikely benign"), ("CONF", "Conflicting"), ("VUS", "Uncertain\nsignificance"),
         ("PLP", "Pathogenic or\nlikely pathogenic")]
for i, (k, lab) in enumerate(order):
    f = 100 * C[k]["carried"] / C[k]["alleles"]
    ax.barh(i, f, height=0.6, color=PAL["blue"], lw=0)
    ax.text(f + 0.8, i, f"{C[k]['carried']:,} of {C[k]['alleles']:,}", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([o[1] for o in order])
ax.invert_yaxis()
ax.set_xlim(0, 40)
ax.set_xticks([0, 10, 20, 30, 40])
ax.set_xlabel("Alleles carried by another\nmammal species (%)")
style_axes(ax)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "A", dx_mm=-31, dy_mm=6)

# B: Mantel-Haenszel odds ratios, carried -> wild-type-like map score
ax = mm_axes(fig, 118, 10, 46, 46)
rows = [("all", "All three classes", PAL["blue"]),
        ("TP53", "TP53", PAL["blue"]), ("MSH2", "MSH2", PAL["blue"]), ("PTEN", "PTEN", PAL["blue"]),
        ("MLH1", "MLH1", PAL["blue"]),
        ("vus", "Uncertain significance only", PAL["blue"]),
        (None, None, None),
        ("identity_blosum", "+ site identity and BLOSUM62", PAL["violet"]),
        ("am_class", "+ AlphaMissense class", PAL["violet"]),
        (None, None, None),
        ("am_lb_alone", "AlphaMissense likely benign\n(instead of carriage)", PAL["magenta"])]
lo_lim, hi_lim = 0.5, 60
y = 0
ticks, labels = [], []
for key, lab, col in rows:
    if key is None:
        y += 0.5
        continue
    r = M[key]
    hi = min(r["hi"], hi_lim)
    ax.plot([r["lo"], hi], [y, y], color=col, lw=1.0, solid_capstyle="butt")
    if r["hi"] > hi_lim:
        ax.annotate("", xy=(hi_lim * 1.08, y), xytext=(hi_lim * 0.8, y),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, mutation_scale=5))
    ax.plot(r["or"], y, "s", ms=3.6, color=col, mec="white", mew=0.4, zorder=3)
    ticks.append(y)
    labels.append(lab)
    y += 1
ax.axvline(1, color=PAL["ink2"], lw=0.6, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(lo_lim, hi_lim * 1.15)
ax.set_xticks([0.5, 1, 2, 5, 10, 20, 50])
ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "50"])
ax.minorticks_off()
ax.set_yticks(ticks)
ax.set_yticklabels(labels)
for t in ax.get_yticklabels():
    if t.get_text() in ("TP53", "MSH2", "PTEN", "MLH1"):
        t.set_fontstyle("italic")
ax.set_ylim(y - 0.4, -0.6)
ax.set_xlabel("Odds ratio, wild-type-like score\n(95% CI, strata gene, map, and class)")
style_axes(ax)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "B", dx_mm=-44, dy_mm=2)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "mammal-carried-missense"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
