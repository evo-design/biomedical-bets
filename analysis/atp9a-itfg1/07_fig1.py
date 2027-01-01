"""Step 7: Figure 1, ATP9A RNA predicts ITFG1 protein in tumors and cell lines (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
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


box(2, 34, 16, 7, gene("ATP9A") + " RNA", PAL["faint"])
box(26, 34, 16, 7, gene("ATP9B") + " RNA", PAL["faint"])
box(2, 19, 16, 7, "ATP9A\nflippase", PAL["magenta_light"])
box(26, 19, 16, 7, "ATP9B\nflippase", PAL["violet_light"])
box(10, 3, 20, 7, "ITFG1 protein", PAL["faint"])
for (x0, y0, x1, y1, lw, ls, col) in [(10, 33, 10, 27.5, 0.9, "-", PAL["ink2"]), (34, 33, 34, 27.5, 0.9, "-", PAL["ink2"]),
                                      (12, 18, 17, 11.5, 1.2, "-", PAL["magenta"]),
                                      (32, 18, 25, 11.5, 0.6, (0, (2, 2)), PAL["mid"])]:
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=lw, ls=ls, color=col))
ax.text(35, 14.5, "weak", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=2, dy_mm=-3)

# ------------------------------------------------------------------ B: which RNA predicts ITFG1 protein (CPTAC)
ax = mm_axes(fig, 62, TOP, 48, H)
style_axes(ax)
f = read_tsv("scan_ITFG1prot_by_rna.tsv")
bins = np.arange(-0.3, 0.46, 0.01)
ax.hist(f.median_rho, bins=bins, color=PAL["mid2"], lw=0)
ax.set_yscale("log")
sf = N["scan_forward"]
ax.axvline(sf["atp9a_rho"], color=PAL["magenta"], lw=0.9, ymax=0.6)
ax.text(sf["atp9a_rho"], 0.63, gene("ATP9A"), transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6)
ax.axvline(sf["atp9b_rho"], color=PAL["violet_mid"], lw=0.9, ymax=0.85)
ax.text(sf["atp9b_rho"], 0.88, gene("ATP9B"), transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6)
ax.set_xlim(-0.3, 0.46)
ax.set_ylim(0.7, 3e3)
ax.set_xlabel("Median partial correlation with ITFG1 protein")
ax.set_ylabel(f"Transcripts ({sf['tested']:,})")
panel_letter(fig, ax, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: per tumor type, ATP9A and ATP9B
ax = mm_axes(fig, 132, TOP, 36, H)
style_axes(ax)
t = read_tsv("tumor_models.tsv").pivot(index="cohort", columns="model", values="rho").sort_values("forward")
y = np.arange(len(t))
ax.axvline(0, color=PAL["mid"], lw=0.5)
for yy, (c, r) in zip(y, t.iterrows()):
    ax.plot([r.paralog, r.forward], [yy, yy], color=PAL["light"], lw=0.8, zorder=1)
ax.scatter(t.forward, y, s=12, color=PAL["magenta"], zorder=3, label=gene("ATP9A"))
ax.scatter(t.paralog, y, s=12, color=PAL["violet_mid"], zorder=3, label=gene("ATP9B"))
ax.set_yticks(y)
ax.set_yticklabels(t.index, fontsize=5.5)
ax.set_xlim(-0.3, 0.8)
ax.set_xlabel("Partial correlation with ITFG1 protein")
ax.legend(loc="lower right", fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-13)

# ------------------------------------------------------------------ D: cell lines
ax = mm_axes(fig, 14, BOT, 42, H)
style_axes(ax)
L = N["lines"]
xs = np.arange(2)
w = 0.26
sets = [("forward", PAL["magenta"], gene("ATP9A") + " RNA, ITFG1 protein"),
        ("paralog_adj_ATP9A", PAL["violet_mid"], gene("ATP9B") + " RNA, ITFG1 protein,\ngiven " + gene("ATP9A") + " RNA"),
        ("reverse", PAL["mid"], gene("ITFG1") + " RNA, ATP9A protein")]
for i, (k, col, lab) in enumerate(sets):
    vals = [L["CCLE"][k], L["ProCan"][k]]
    ax.bar(xs + (i - 1) * w, vals, w, color=col, lw=0, label=lab)
for j, p in enumerate(["CCLE", "ProCan"]):
    ax.text(xs[j] - w, L[p]["forward"] + 0.012, f"{L[p]['atp9a_rank']:,}", ha="center", va="bottom", fontsize=5.5)
# the ATP9A protein measurement covers fewer ProCan lines; label that bar with its own n
if L["ProCan"]["reverse_n"] != L["ProCan"]["forward_n"]:
    ax.text(xs[1] + w + 0.05, L["ProCan"]["reverse"] + 0.012, f"n = {L['ProCan']['reverse_n']}", ha="center", va="bottom", fontsize=5.5)
ax.axhline(0, color=PAL["ink"], lw=0.5)
ax.set_xticks(xs)
ax.set_xticklabels([f"CCLE\n({L['CCLE']['forward_n']} lines)", f"ProCan\n({L['ProCan']['forward_n']} lines)"])
ax.set_ylim(-0.02, 0.75)
ax.set_ylabel("Partial rank correlation")
ax.legend(loc="upper right", bbox_to_anchor=(1.08, 1.08), fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ E: which protein follows ATP9A RNA (CPTAC)
ax = mm_axes(fig, 72, BOT, 46, H)
style_axes(ax)
p = read_tsv("scan_ATP9Arna_by_protein.tsv")
bins = np.arange(-0.25, 0.46, 0.01)
ax.hist(p.median_rho, bins=bins, color=PAL["mid2"], lw=0)
ax.set_yscale("log")
sp = N["scan_protein_side"]
ax.axvline(sp["itfg1_rho"], color=PAL["magenta"], lw=0.9, ymax=0.6)
ax.text(sp["itfg1_rho"], 0.63, "ITFG1", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6)
ps = p.set_index("gene")
# TFRC and ITGB1 sit 0.006 apart, so their lines share one label
for g in ["SLC2A1", "ITGB1", "TFRC"]:
    ax.axvline(ps.loc[g, "median_rho"], color=PAL["blue"], lw=0.7, ymax=0.87)
ax.text(ps.loc["SLC2A1", "median_rho"] - 0.01, 0.9, "SLC2A1", transform=ax.get_xaxis_transform(), ha="right",
        va="bottom", fontsize=5.5)
ax.text(ps.loc["TFRC", "median_rho"] + 0.01, 0.9, "ITGB1, TFRC", transform=ax.get_xaxis_transform(), ha="left",
        va="bottom", fontsize=5.5)
ax.set_xlim(-0.25, 0.46)
ax.set_ylim(0.7, 3e3)
ax.set_xlabel(f"Median partial correlation with {gene('ATP9A')} RNA")
ax.set_ylabel(f"Proteins ({sp['tested']:,})")
panel_letter(fig, ax, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: copy number of ATP9A and ITFG1 protein
ax = mm_axes(fig, 136, BOT, 32, H)
style_axes(ax)
w = 0.36
a1 = [L["CCLE"]["cn_forward"], L["ProCan"]["cn_forward"]]
a2 = [L["CCLE"]["cn_forward_adj_ATP9A_RNA"], L["ProCan"]["cn_forward_adj_ATP9A_RNA"]]
ax.bar(xs - w / 2, a1, w, color=PAL["dusty"], lw=0, label="Unadjusted for " + gene("ATP9A") + " RNA")
ax.bar(xs + w / 2, a2, w, color=PAL["blue_light"], lw=0, label="Given " + gene("ATP9A") + " RNA")
ax.axhline(0, color=PAL["ink"], lw=0.5)
ax.set_xticks(xs)
ax.set_xticklabels(["CCLE", "ProCan"])
ax.set_ylim(-0.01, 0.2)
ax.set_ylabel("Partial correlation of " + gene("ATP9A") + "\ncopy number with ITFG1 protein")
ax.legend(loc="upper right", bbox_to_anchor=(1.1, 1.1), fontsize=5.5)
panel_letter(fig, ax, "F", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
