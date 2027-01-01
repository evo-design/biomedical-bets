"""Figure 1: six gene-loss calls of the 2011 naked mole-rat genome paper have intact reading frames in later assemblies.

Reads only results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil

import matplotlib.patches as mp
import pandas as pd

from common import ASM, CLAIMS, DISPUTED, FIG, HERE, PAPER_SYMBOL, RES, SIX
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save

N = json.load(open(HERE / "numbers.json"))
S = pd.read_csv(RES / "claims_status.tsv", sep="\t").set_index(["gene", "asm"])
T = pd.read_csv(RES / "toga_classes.tsv", sep="\t").set_index(["gene", "toga_assembly"])
SUM = pd.read_csv(RES / "claim_summary.tsv", sep="\t").set_index("gene")

C_OK, C_FS, C_NC, C_NO, C_UN = PAL["sage_light"], PAL["magenta"], PAL["lavender"], PAL["mid2"], PAL["wheat"]
fig = new_figure(height_mm=112)

# ---- A: status of the eight genes in four assemblies and two TOGA runs ---------------------------------------------
rows = SIX + DISPUTED
ypos = {g: i + (0.5 if g in DISPUTED else 0) for i, g in enumerate(rows)}
nrow = len(rows) + 0.5
AX0, AY0, AW, AH = 33, 60, 58, 40
ax = mm_axes(fig, AX0, AY0, AW, AH)
cols = ASM + ["toga_hetGla2", "toga_HLhetGla3"]
xpos = {c: i + (0.35 if c.startswith("toga") else 0) for i, c in enumerate(cols)}
for g in rows:
    y = ypos[g]
    for a in ASM:
        r = S.loc[(g, a)]
        if r.status == "intact" and isinstance(r.nc_donor, str) and r.nc_donor:
            col, txt = C_NC, r.nc_donor.split(":")[1]
        elif r.status == "intact":
            col, txt = C_OK, ""
        else:
            col, txt = C_FS, f"{int(r.fs)} fs" if r.fs else f"{int(r.st)} stop"
        ax.add_patch(mp.Rectangle((xpos[a] + 0.05, y + 0.08), 0.9, 0.84, color=col, lw=0))
        if txt:
            ax.text(xpos[a] + 0.5, y + 0.52, txt, ha="center", va="center", fontsize=5.5)
    for ta in ["hetGla2", "HLhetGla3"]:
        k = T.loc[(g, ta)].toga_class
        ax.add_patch(mp.Rectangle((xpos["toga_" + ta] + 0.05, y + 0.08), 0.9, 0.84, color=C_OK if k == "I" else C_NC, lw=0))
        ax.text(xpos["toga_" + ta] + 0.5, y + 0.52, k, ha="center", va="center", fontsize=5.5)
ax.set_xlim(0, xpos["toga_HLhetGla3"] + 1)
ax.set_ylim(nrow, 0)
ax.set_xticks([xpos[c] + 0.5 for c in cols])
ax.set_xticklabels(["2011\nshort\nread", "2012\nshort\nread", "2025\nlong\nread", "2026\nlong\nread", "TOGA\nhetGla2",
                    "TOGA\nHLhetGla3"], fontsize=5.5)
ax.xaxis.tick_top()
ax.tick_params(axis="x", length=0, pad=1.5)
ax.set_yticks([ypos[g] + 0.5 for g in rows])
ax.set_yticklabels([gene(g) + (f" ({PAPER_SYMBOL[g]})" if g in PAPER_SYMBOL else "") for g in rows])
ax.tick_params(axis="y", length=0, pad=1.5)
for s in ax.spines.values():
    s.set_visible(False)
lists = {"GUCY2D": "Vision", "SLC24A1": "Vision", "AZIN2": "Sperm.", "DEDD": "Sperm.", "CNOT4": "RING", "RNF5": "RING",
         "GNAT2": "Vision", "CRYBA4": "Vision"}
for g in rows:
    ax.text(-2.55, ypos[g] + 0.52, lists[g], ha="right", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-31, dy_mm=8)

# legend for A and B
lx = mm_axes(fig, 2, 39, 125, 7)
lx.axis("off")
lx.set_xlim(0, 125)
lx.set_ylim(0, 7)
for (xx, yy, col, lab) in [(0, 4.2, C_OK, "Intact reading frame (TOGA: I, intact)"),
                           (0, 0.2, C_FS, "Frameshift (fs) or premature stop"),
                           (55, 4.2, C_NC, "Intact frame with a non-canonical splice donor (TOGA: UL, uncertain loss)"),
                           (55, 0.2, PAL["blue"], "RefSeq model with RNA-seq support for every intron")]:
    lx.add_patch(mp.Rectangle((xx, yy), 2.6, 2.2, color=col, lw=0))
    lx.text(xx + 3.6, yy + 1.1, lab, va="center", fontsize=6)

# ---- B: RefSeq RNA-seq support, rows aligned with A ----------------------------------------------------------------
bx = mm_axes(fig, AX0 + AW + 4, AY0, 27, AH)
for g in rows:
    r = N[f"refseq_{g}"]
    y = ypos[g] + 0.5
    if r["samples_all_introns"] > 0:
        bx.barh(y, r["samples_all_introns"], height=0.62, color=PAL["blue"], lw=0)
        bx.text(r["samples_all_introns"] + 3, y, str(r["samples_all_introns"]), va="center", fontsize=5.5)
    else:
        bx.text(3, y, f"none ({r['rnaseq_coverage_pct']}% covered)", va="center", fontsize=5.5)
bx.set_ylim(nrow, 0)
bx.set_yticks([])
bx.set_xlim(0, 112)
bx.set_xticks([0, 50, 100])
bx.spines["left"].set_visible(False)
bx.set_xlabel("RNA-seq samples supporting\nevery intron (2025 RefSeq)", fontsize=6)
panel_letter(fig, bx, "B", dx_mm=-2, dy_mm=8)

# ---- C: random control proteins intact per assembly ----------------------------------------------------------------
cx = mm_axes(fig, 141, AY0 - 3, 28, AH + 3)
labs = ["2011\nshort", "2012\nshort", "2025\nlong", "2026\nlong"]
for i, a in enumerate(ASM):
    v = N[f"controls_{a}"]["pct_intact"]
    cx.bar(i, v, width=0.66, color=PAL["magenta_light"] if a == "hetgla1" else PAL["blue_light"], lw=0)
    cx.text(i, v + 1.5, f"{v:.1f}", ha="center", va="bottom", fontsize=5.5)
cx.set_xticks(range(len(ASM)))
cx.set_xticklabels(labs, fontsize=5.5)
cx.set_xlim(-0.6, len(ASM) - 0.4)
cx.set_ylim(0, 100)
cx.set_ylabel("Random human proteins with an\nintact frame (%)", fontsize=6)
cx.tick_params(axis="x", length=0)
panel_letter(fig, cx, "C", dx_mm=-11, dy_mm=8)

# ---- D: every gene named in an inactivation call of the paper -------------------------------------------------------
groups = [("Table 2 (vision)", CLAIMS["table2"][:10]), ("", CLAIMS["table2"][10:]),
          ("Vision GO list, melatonin", CLAIMS["visual_go"] + CLAIMS["melatonin"]),
          ("Spermatogenesis list", CLAIMS["spermatogenesis"]), ("RING-domain list", CLAIMS["ring"])]
colmap = {"no_intact_ortholog": C_NO, "intact_all_four": C_OK, "lesion_in_2011_assembly_only": C_OK,
          "intact_frame_noncanonical_donor": C_NC, "not_resolved": C_UN, "not_tested": "white"}
DW, DH = 168, 31
dx = mm_axes(fig, 2, 1, DW, DH)
dx.axis("off")
dx.set_xlim(0, DW)
dx.set_ylim(0, DH)
BW, BH, GAP, LX = 12.4, 4.0, 0.7, 31
for i, (lab, genes) in enumerate(groups):
    y = DH - 4 - i * (BH + GAP)
    dx.text(LX - 1.5, y + BH / 2, lab, ha="right", va="center", fontsize=6)
    for j, g in enumerate(genes):
        k = SUM.loc[g].cls
        x = LX + j * (BW + GAP)
        dx.add_patch(mp.Rectangle((x, y), BW, BH, facecolor=colmap[k], edgecolor=PAL["mid"] if k == "not_tested" else "none",
                                  lw=0.4))
        dx.text(x + BW / 2, y + BH / 2, gene(g),
                ha="center", va="center", fontsize=5.5)
for xx, col, lab in [(2, C_NO, f"No intact ortholog-level copy ({N['class_no_intact_ortholog']})"),
                     (46, C_OK, f"Intact in later assemblies ({len(SIX)})"),
                     (86, C_NC, f"Non-canonical donor ({N['class_intact_frame_noncanonical_donor']})"),
                     (120, C_UN, f"Not resolved ({N['class_not_resolved']})"),
                     (146, "white", f"Not tested ({N['class_not_tested']})")]:
    dx.add_patch(mp.Rectangle((xx, 0.4), 2.6, 2.2, facecolor=col, edgecolor=PAL["mid"] if col == "white" else "none", lw=0.4))
    dx.text(xx + 3.6, 1.5, lab, va="center", fontsize=6)
panel_letter(fig, dx, "D", dx_mm=0, dy_mm=-3.5)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site/assets/figures/mole-rat-loss-calls"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", site / "fig1.png")
