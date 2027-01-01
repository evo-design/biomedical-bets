"""Step 7: Figure 1, coupling of ALDH16A1 and DERA proteins beyond their RNAs (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from common import A, FIG, SITE, read_tsv

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((A / "numbers.json").read_text())
fig = new_figure(118)
TOP, BOT, H = 70.0, 10.0, 40.0

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 2, TOP - 2, 44, H + 6)
ax.set_xlim(0, 44)
ax.set_ylim(0, 46)
ax.axis("off")


def box(x, y, w, h, text, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.5", fc=fc, ec="none"))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6.5)


box(2, 32, 16, 7, gene("ALDH16A1") + " RNA", PAL["faint"])
box(26, 32, 16, 7, gene("DERA") + " RNA", PAL["faint"])
box(2, 8, 16, 7, "ALDH16A1\nprotein", PAL["violet_light"])
box(26, 8, 16, 7, "DERA\nprotein", PAL["magenta_light"])
for (x0, y0, x1, y1, lw, ls, col) in [(10, 31, 10, 16.5, 0.9, "-", PAL["ink2"]), (34, 31, 34, 16.5, 0.6, (0, (2, 2)),
                                                                                       PAL["mid"]),
                                      (12, 31, 31, 16.5, 1.2, "-", PAL["magenta"])]:
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=lw, ls=ls, color=col))
ax.plot([19.2, 24.8], [11.5, 11.5], color=PAL["violet"], lw=2.2, solid_capstyle="round")
ax.text(22, 4.2, "bound pair", ha="center", va="center", fontsize=6)
ax.text(36.5, 24, "weak", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=2, dy_mm=-3)

# ------------------------------------------------------------------ B: protein and RNA coupling by cohort
ax = mm_axes(fig, 60, TOP - 4, 40, H + 4)
style_axes(ax)
t = read_tsv("tumor_pair_models.tsv").pivot(index="cohort", columns="model", values="rho")
nm = read_tsv("normal_pair_models.tsv").pivot(index="cohort", columns="model", values="rho")
order = list(t.sort_values("PP_both_RNAs").index)
labels = order + [f"{c} adjacent" for c in nm.sort_values("PP_both_RNAs").index]
rows = [(t.loc[c, "PP_both_RNAs"], t.loc[c, "RR"]) for c in order] + \
       [(nm.loc[c, "PP_both_RNAs"], nm.loc[c, "RR"]) for c in nm.sort_values("PP_both_RNAs").index]
y = np.r_[np.arange(len(order)), np.arange(len(nm)) + len(order) + 0.8]
ax.axvline(0, color=PAL["mid"], lw=0.5)
for yy, (pp, rr), lab in zip(y, rows, labels):
    ax.plot([rr, pp], [yy, yy], color=PAL["light"], lw=0.8, zorder=1)
    filled = "adjacent" not in lab
    ax.scatter(pp, yy, s=12, color=PAL["magenta"] if filled else "white", edgecolor=PAL["magenta"], lw=0.7, zorder=3)
    ax.scatter(rr, yy, s=12, color=PAL["mid"] if filled else "white", edgecolor=PAL["ink2"], lw=0.7, zorder=3)
ax.set_yticks(y)
ax.set_yticklabels([lab.replace("CCRCC adjacent", "Kidney adj.").replace("LSCC adjacent", "Lung (LSCC) adj.")
                    .replace("LUAD adjacent", "Lung (LUAD) adj.").replace("HNSCC adjacent", "Head, neck adj.")
                    for lab in labels], fontsize=5.5)
ax.set_xlim(-0.45, 1.0)
ax.set_xlabel("Partial rank correlation")
ax.scatter([], [], s=12, color=PAL["magenta"], label="Proteins")
ax.scatter([], [], s=12, color=PAL["mid"], edgecolor=PAL["ink2"], lw=0.7, label="RNAs")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-17)

# ------------------------------------------------------------------ C: which RNA predicts DERA protein
ax = mm_axes(fig, 116, TOP, 52, H)
style_axes(ax)
f = read_tsv("scan_DERAprot_by_rna.tsv")
bins = np.arange(-0.3, 0.42, 0.01)
ax.hist(f.median_rho, bins=bins, color=PAL["mid2"], lw=0)
ax.set_yscale("log")
v = N["scan_forward"]["rho"]
ax.axvline(v, color=PAL["magenta"], lw=0.9, ymax=0.6)
ax.text(v, 0.63, gene("ALDH16A1"), transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6)
ax.set_xlim(-0.3, 0.42)
ax.set_ylim(0.7, 3e3)
ax.set_xlabel(f"Median partial correlation with DERA protein")
ax.set_ylabel(f"Transcripts ({N['scan_forward']['tested']:,})")
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: which RNA predicts ALDH16A1 protein
ax = mm_axes(fig, 14, BOT, 46, H)
style_axes(ax)
rv = read_tsv("scan_ALDH16A1prot_by_rna.tsv")
ax.hist(rv.median_rho, bins=bins, color=PAL["mid2"], lw=0)
ax.set_yscale("log")
v = N["scan_reverse"]["rho"]
ax.axvline(v, color=PAL["violet"], lw=0.9, ymax=0.6)
ax.text(v, 0.63, gene("DERA"), transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6)
ax.set_xlim(-0.3, 0.42)
ax.set_ylim(0.7, 3e3)
ax.set_xlabel("Median partial correlation with ALDH16A1 protein")
ax.set_ylabel(f"Transcripts ({N['scan_reverse']['tested']:,})")
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ E: cell lines, both directions
ax = mm_axes(fig, 76, BOT, 36, H)
style_axes(ax)
L = N["lines"]
xs = np.arange(2)
w = 0.36
fwd = [L["CCLE"]["forward_rho"], L["ProCan"]["forward_rho"]]
rev = [L["CCLE"]["reverse_rho"], L["ProCan"]["reverse_rho"]]
ax.bar(xs - w / 2, fwd, w, color=PAL["magenta"], lw=0, label=gene("ALDH16A1") + " RNA, DERA protein")
ax.bar(xs + w / 2, rev, w, color=PAL["violet_mid"], lw=0, label=gene("DERA") + " RNA, ALDH16A1 protein")
for x, v, rk in [(xs[0] - w / 2, fwd[0], L["CCLE"]["forward_rank"]), (xs[1] - w / 2, fwd[1], L["ProCan"]["forward_rank"]),
                 (xs[0] + w / 2, rev[0], L["CCLE"]["reverse_rank"]), (xs[1] + w / 2, rev[1], L["ProCan"]["reverse_rank"])]:
    ax.text(x, v + 0.012, f"{rk:,}", ha="center", va="bottom", fontsize=5.5)
ax.set_xticks(xs)
# line counts of the forward and reverse models (ProCan's differ because of missing values)
ax.set_xticklabels([f"{p}\n({L[p]['n']} lines)" if L[p]["n"] == L[p]["reverse_n"]
                    else f"{p}\n({L[p]['n']} / {L[p]['reverse_n']} lines)" for p in ("CCLE", "ProCan")])
ax.set_ylim(0, 0.62)
ax.set_ylabel("Partial rank correlation")
ax.legend(loc="upper right", bbox_to_anchor=(1.05, 1.08), fontsize=5.5)
panel_letter(fig, ax, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: CCLE protein residuals
ax = mm_axes(fig, 128, BOT, 40, H)
style_axes(ax)
c = read_tsv("ccle_lines_values.tsv").dropna(subset=["dera_resid"])
ax.scatter(c.aldh16a1_resid, c.dera_resid, s=4, lw=0, color=PAL["blue"], alpha=0.7)
b = np.polyfit(c.aldh16a1_resid, c.dera_resid, 1)
xx = np.array([c.aldh16a1_resid.min(), c.aldh16a1_resid.max()])
ax.plot(xx, b[0] * xx + b[1], color=PAL["ink2"], lw=0.6)
ax.set_xlabel("ALDH16A1 protein residual (rank)")
ax.set_ylabel("DERA protein residual (rank)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
