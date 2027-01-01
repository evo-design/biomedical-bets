"""Figure 2: pathogenic missense alleles carried by another mammal more often act through splicing, a pattern that
disappears within AlphaMissense classes."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((HERE / "numbers.json").read_text())
S = N["splicing"]

fig = new_figure(height_mm=60)

# A: share of P/LP alleles with each splicing mark, carried vs not carried
ax = mm_axes(fig, 14, 10, 50, 38)
outs = [("stated", "Splicing stated\nby a submitter"), ("sai2", "SpliceAI\n0.2 or more"), ("edge", "Within 2 nt of\nan exon junction")]
w = 0.36
for i, (k, lab) in enumerate(outs):
    r = S[k]
    for j, (frac, n, d, col) in enumerate([(r["carried_frac"], r["carried_events"], r["carried"], PAL["blue"]),
                                            (r["other_frac"], r["other_events"], r["other"], PAL["mid"])]):
        x = i + (j - 0.5) * w * 1.1
        ax.bar(x, 100 * n / d, width=w, color=col, lw=0)
        ax.text(x, 100 * n / d + 0.4, f"{n:,}/{d:,}", ha="center", va="bottom", fontsize=5, rotation=90)
ax.set_xticks(range(len(outs)))
ax.set_xticklabels([o[1] for o in outs])
ax.set_ylim(0, 22)
ax.set_ylabel("Pathogenic or likely\npathogenic alleles (%)")
style_axes(ax)
ax.tick_params(axis="x", length=0)
hs = [mpatches.Patch(color=PAL["blue"], label="Carried by another mammal"),
      mpatches.Patch(color=PAL["mid"], label="Not carried")]
ax.legend(handles=hs, ncol=2, loc="lower left", bbox_to_anchor=(-0.02, 1.0), columnspacing=0.9, handlelength=0.8)
panel_letter(fig, ax, "A", dx_mm=-12, dy_mm=8)

# B: Mantel-Haenszel odds ratios, carried -> splicing mark (strata gene)
ax = mm_axes(fig, 112, 10, 54, 44)
rows = [("H", "Pathogenic alleles", None),
        ("stated", "Splicing stated", PAL["blue"]), ("sai2", "SpliceAI 0.2 or more", PAL["blue"]),
        ("sai5", "SpliceAI 0.5 or more", PAL["blue"]), ("edge", "Exon edge", PAL["blue"]),
        ("H", "Benign alleles (control)", None),
        ("edge_blb", "Exon edge", PAL["mid"]), ("sai2_blb", "SpliceAI 0.2 or more", PAL["mid"]),
        ("H", "Pathogenic, strata gene and AlphaMissense class", None),
        ("stated_am_class", "Splicing stated", PAL["violet"]), ("sai2_am_class", "SpliceAI 0.2 or more", PAL["violet"]),
        ("edge_am_class", "Exon edge", PAL["violet"])]
y, ticks, labels = 0, [], []
for key, lab, col in rows:
    if key == "H":
        y += 0.35 if y else 0
        ax.text(0.21, y, lab, ha="left", va="center", fontsize=6, style="italic", zorder=4,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
        y += 0.9
        continue
    r = S[key]
    ax.plot([r["lo"], r["hi"]], [y, y], color=col, lw=1.0, solid_capstyle="butt")
    ax.plot(r["or"], y, "s", ms=3.6, color=col, mec="white", mew=0.4, zorder=3)
    ticks.append(y)
    labels.append(lab)
    y += 1
ax.axvline(1, color=PAL["ink2"], lw=0.6, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(0.2, 6)
ax.set_xticks([0.2, 0.5, 1, 2, 5])
ax.set_xticklabels(["0.2", "0.5", "1", "2", "5"])
ax.minorticks_off()
ax.set_yticks(ticks)
ax.set_yticklabels(labels)
ax.set_ylim(y - 0.4, -0.6)
ax.set_xlabel("Odds ratio, carried vs not carried (95% CI)")
style_axes(ax)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "B", dx_mm=-34, dy_mm=2)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "mammal-carried-missense"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
