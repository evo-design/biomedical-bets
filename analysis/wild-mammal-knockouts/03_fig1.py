"""Fig. 1: overview of the fourteen gene losses (from results/overview.tsv, written by 01_overview.py).

(A) For each loss, the gene (and its protein where the names differ), the lineage that lost it, and the drug, proposed
    target, or pathway it bears on, grouped as on the page.
(B) The evidence: the share of the lineage's assemblies (species for ALKAL1 and ABCG8) that TOGA calls lost or
    uncertain ("not counted" for CXCL11, whose part reads the canid genomes directly); which
    kinds of inactivating lesion are shared across species or assemblies of the lineage; the lineage genomes that
    carry a broken copy when aligned directly, out of those examined; and the number of separate losses each part
    supports.

Writes figures/fig1.pdf and figures/fig1.png, and copies the PNG to site/assets/figures/wild-mammal-knockouts/.
"""
import csv
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, gene, new_figure, mm_axes, save, audit_text  # noqa: E402

SLUG = "wild-mammal-knockouts"
rows = list(csv.DictReader(open(HERE / "results" / "overview.tsv"), delimiter="\t"))
assert len(rows) == 14

GROUPS = [("clotting_lipids", "Clotting and lipids"),
          ("metabolism", "Metabolism, inflammation, and growth signaling"),
          ("pregnancy", "Pregnancy"),
          ("regeneration", "Regeneration in spiny mice")]

# layout (mm)
W = 171.9
HEAD = 17.0          # column headers
GROW = 4.6           # group header row
ROW = 6.6            # data row
H = HEAD + len(GROUPS) * GROW + len(rows) * ROW + 1.0
X_GENE, X_LIN, X_DRUG = 1.0, 17.5, 57.5
X_BAR, BAR_W = 95.5, 20.0
X_FRAC = X_BAR + BAR_W + 1.2
X_LES = [128.5, 135.0, 141.5]
X_DIR = 150.0
X_LOSS = 158.0

fig = new_figure(H)
ax = mm_axes(fig, 0, 0, W, H)
ax.set_xlim(0, W)
ax.set_ylim(0, H)
ax.axis("off")

FS = 6.0
top = H - HEAD
# column headers
ax.text(X_GENE, top + 1.2, "Gene", fontsize=FS, va="bottom")
ax.text(X_LIN, top + 1.2, "Lineage that lost it", fontsize=FS, va="bottom")
ax.text(X_DRUG, top + 1.2, "Drug, target, or pathway", fontsize=FS, va="bottom")
ax.text(X_BAR, top + 1.2, "TOGA calls lost\nor uncertain loss", fontsize=FS, va="bottom", linespacing=1.1)
ax.text((X_LES[0] + X_LES[-1]) / 2, top + 13.2, "Shared lesions", fontsize=FS, va="bottom", ha="center")
for x, lab in zip(X_LES, ["Stop", "Frameshift", "Deletion"]):
    ax.text(x, top + 1.2, lab, fontsize=FS, rotation=90, ha="center", va="bottom")
ax.plot([X_LES[0] - 2.6, X_LES[-1] + 2.6], [top + 12.8, top + 12.8], color=INK, lw=0.4)
ax.text(X_DIR, top + 1.2, "Broken in\ndirect\nalignments", fontsize=FS, va="bottom", ha="center", linespacing=1.1)
ax.text(X_LOSS, top + 1.2, "Separate\nlosses", fontsize=FS, va="bottom", linespacing=1.1)
ax.plot([0, W], [top, top], color=INK, lw=0.5)

y = top
for key, title in GROUPS:
    y -= GROW
    ax.add_patch(Rectangle(
        (0, y + 0.3), W, GROW - 0.6, facecolor=PAL["faint"], edgecolor="none", zorder=0))
    ax.text(X_GENE, y + GROW / 2, title, fontsize=FS, va="center", style="italic")
    for r in [r for r in rows if r["group"] == key]:
        y -= ROW
        yc = y + ROW / 2
        g = gene(r["gene"])
        if r["protein"] != r["gene"]:
            ax.text(X_GENE, yc + 1.1, g, fontsize=7, va="center")
            ax.text(X_GENE, yc - 1.5, r["protein"], fontsize=5.5, va="center")
        else:
            ax.text(X_GENE, yc, g, fontsize=7, va="center")
        ax.text(X_LIN, yc, r["lineage"].replace("|", "\n"), fontsize=FS, va="center", linespacing=1.15)
        ax.text(X_DRUG, yc, r["drug"].replace("|", "\n"), fontsize=FS, va="center", linespacing=1.15)
        if r["toga_k"] == "":          # TOGA calls not counted for this part
            ax.text(X_BAR, yc, "not counted", fontsize=FS, va="center", style="italic")
        else:
            k, n = int(r["toga_k"]), int(r["toga_n"])
            ax.add_patch(Rectangle(
                (X_BAR, yc - 1.3), BAR_W, 2.6, facecolor=PAL["light"], edgecolor="none"))
            ax.add_patch(Rectangle(
                (X_BAR, yc - 1.3), BAR_W * k / n, 2.6, facecolor=PAL["magenta"], edgecolor="none"))
            ax.text(X_FRAC, yc, f"{k}/{n}", fontsize=FS, va="center")
        for x, col in zip(X_LES, ["stop", "fs", "deletion"]):
            on = r[col] == "1"
            ax.scatter([x], [yc], s=16 if on else 9, marker="o", linewidths=0.5,
                       facecolor=PAL["magenta"] if on else "white", edgecolor=PAL["magenta"] if on else PAL["mid"],
                       zorder=3)
        ax.text(X_DIR, yc, f"{r['direct_k']}/{r['direct_n']}", fontsize=FS, va="center", ha="center")
        ax.text(X_LOSS, yc, r["losses_label"], fontsize=FS, va="center")
    ax.plot([0, W], [y, y], color=PAL["mid"], lw=0.3)

# panel letters: A over the descriptive columns, B over the evidence columns
fig.text(0.6 / W, (H - 0.4) / H, "A", fontsize=9, fontweight="bold", color=INK, ha="left", va="top")
fig.text((X_BAR - 4.6) / W, (H - 0.4) / H, "B", fontsize=9, fontweight="bold", color=INK, ha="left", va="top")
ax.plot([X_BAR - 2.6, X_BAR - 2.6], [y + 0.5, H - 1.0], color=PAL["mid"], lw=0.3)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print(f"wrote {out}.png and {site / 'fig1.png'}")
