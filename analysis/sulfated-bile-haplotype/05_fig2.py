"""Figure 2: the sulfated bile acid signals colocalise with TMIGD1 and BLMH QTLs alike, and with the plasma protein
signals. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import PAL, INK, SEQ_BLUE, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import HERE, RES  # noqa: E402

REPO = HERE.parents[1]
N = json.loads((HERE / "numbers.json").read_text())
X = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")

fig = new_figure(height_mm=58)

# ---------------------------------------------------------------- A: colocalisation matrix
ROWS = ["GCDCA-3S plasma (Surendran)", "GCDCA-3S plasma (Schlosser)", "GCDCA-3S urine (Schlosser)",
        "TCDCA-3S plasma (Chen)", "TCDCA-3S plasma (Schlosser)", "TCDCA-3S urine (Schlosser)"]
COLS = ["TMIGD1 colon", "TMIGD1 rectum", "TMIGD1 ileal enterocytes", "BLMH eQTL", "BLMH plasma", "EPCAM plasma",
        "GPA33 plasma"]
CLAB = [(gene("TMIGD1"), "colon"), (gene("TMIGD1"), "rectum"), (gene("TMIGD1"), "ileal cells"),
        (gene("BLMH"), "best set"), ("BLMH", ""), ("EpCAM", ""), ("GPA33", "")]
cw, rh = 11.0, 6.0  # cell size in mm
ax = mm_axes(fig, 40, 6, cw * len(COLS), rh * len(ROWS))
ax.set_xlim(0, len(COLS))
ax.set_ylim(len(ROWS), 0)
ax.axis("off")
edges = [0.8, 0.9, 0.95, 0.98]  # H4 bins -> the four lightest steps of the blue ramp (ink text stays legible)
SHADE = [PAL["faint"]] + SEQ_BLUE[:4]


def colour(h):
    return SHADE[sum(h >= e for e in edges)]


for i, r in enumerate(ROWS):
    for j, c in enumerate(COLS):
        v = N["coloc"][r][c]
        if v is None:
            ax.add_patch(Rectangle((j + 0.04, i + 0.06), 0.92, 0.88, fc="white", ec=PAL["light"], lw=0.4))
            ax.text(j + 0.5, i + 0.5, "–", ha="center", va="center", fontsize=6)
            continue
        h = v["h4"]
        ax.add_patch(Rectangle((j + 0.04, i + 0.06), 0.92, 0.88, fc=colour(h), ec="none"))
        ax.text(j + 0.5, i + 0.5, f"{h:.3f}" if h < 0.9995 else ">0.999", ha="center", va="center", fontsize=5.5)
for i, r in enumerate(ROWS):
    ax.text(-0.12, i + 0.5, r.split(" ", 1)[1], ha="right", va="center", fontsize=5.5)
ax.text(-2.15, 1.5, "GCDCA-3S", ha="center", va="center", fontsize=6, rotation=90)
ax.text(-2.15, 4.5, "TCDCA-3S", ha="center", va="center", fontsize=6, rotation=90)
ax.plot([-1.95, -1.95], [0.1, 2.9], color=INK, lw=0.5, clip_on=False)
ax.plot([-1.95, -1.95], [3.1, 5.9], color=INK, lw=0.5, clip_on=False)
for j, (a, b) in enumerate(CLAB):
    ax.text(j + 0.5, -0.5 if b else -0.3, a, ha="center", va="bottom", fontsize=5.5)
    if b:
        ax.text(j + 0.5, -0.1, b, ha="center", va="bottom", fontsize=5.5)
for x0, x1, lab in ((0, 4, "Gene expression (eQTL)"), (4, 7, "Plasma protein (UKB-PPP pQTL)")):
    ax.plot([x0 + 0.08, x1 - 0.08], [-1.05, -1.05], color=INK, lw=0.5, clip_on=False)
    ax.text((x0 + x1) / 2, -1.15, lab, ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-30, dy_mm=9)

# colour key
kx = mm_axes(fig, 40 + cw * len(COLS) + 3, 6, 3, rh * len(ROWS))
kx.set_xlim(0, 1)
kx.set_ylim(0, len(SHADE))
kx.axis("off")
for k, c in enumerate(SHADE):
    kx.add_patch(Rectangle((0, k), 1, 1, fc=c, ec="white", lw=0.4))
for k, e in enumerate(edges):
    kx.text(1.4, k + 1, f"{e:.2f}", ha="left", va="center", fontsize=5.5)
kx.text(0.5, len(SHADE) + 0.25, "H4", ha="center", va="bottom", fontsize=5.5)

# ---------------------------------------------------------------- B: GTEx v8 effects on BLMH and TMIGD1
ax = mm_axes(fig, 145, 9, 24, 42)
style_axes(ax)
tis = ["Small_Intestine_Terminal_Ileum", "Colon_Transverse", "Colon_Sigmoid", "Kidney_Cortex", "Artery_Tibial",
       "Whole_Blood"]
tlab = ["Terminal ileum", "Transverse colon", "Sigmoid colon", "Kidney cortex", "Tibial artery", "Whole blood"]
for g, col, dy in (("BLMH", PAL["blue"], -0.16), ("TMIGD1", PAL["magenta"], 0.16)):
    first = True
    for i, t in enumerate(tis):
        x = X[(X.gene == g) & (X.tissue == t)]
        if not len(x):
            continue
        r = x.iloc[0]
        ax.plot([r.nes - 1.96 * r.se, r.nes + 1.96 * r.se], [i + dy, i + dy], color=INK, lw=0.5)
        ax.plot(r.nes, i + dy, "o", ms=3.2, mfc=col, mec=INK, mew=0.35, label=gene(g) if first else None)
        first = False
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(range(len(tis)))
ax.set_yticklabels(tlab)
ax.set_ylim(len(tis) - 0.4, -0.6)
ax.set_xlim(-0.45, 0.3)
ax.set_xticks([-0.4, -0.2, 0, 0.2])
ax.set_xticklabels(["−0.4", "−0.2", "0", "0.2"])
ax.set_xlabel("eQTL effect (GTEx v8)")
ax.tick_params(axis="y", length=0)
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.02), fontsize=5.5, handletextpad=0.2)
panel_letter(fig, ax, "B", dx_mm=-24, dy_mm=3)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "sulfated-bile-haplotype"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("fig2 written")
