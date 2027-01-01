"""Step 6: Figure 1 (reads only results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, OLINK, RES, SITE  # noqa: E402
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
Z = 1.959964
C_LEAD, C_S2, C_OTHER = PAL["magenta"], PAL["blue"], PAL["mid"]

sets = pd.read_csv(RES / "ot_sets.tsv", sep="\t")
mem = pd.read_csv(RES / "members_vep.tsv", sep="\t")
life = pd.read_csv(RES / "lifespan_signals.tsv", sep="\t")
lv = pd.read_csv(RES / "lead_vs_signal2.tsv", sep="\t").set_index("outcome")
plat = pd.read_csv(RES / "platforms.tsv", sep="\t").iloc[0]
cs = pd.read_csv(RES / "coloc_summary.tsv", sep="\t")
genes = json.load(open(RES / "locus_annotation.json"))["genes_grch38"]   # APOH, PRKCA; written by 03_harmonize.py

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: APOH pQTL signals along the locus
ax = mm_axes(fig, 13, 66, 50, 32)
style_axes(ax)
leads = mem[mem["is_lead"]].sort_values("rank")
X0, X1 = 66.17, 66.42
ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
for _, x in leads.iterrows():
    pos = int(x["variantId"].split("_")[1]) / 1e6
    col = C_LEAD if x["rank"] == 1 else (C_S2 if x["rank"] == 2 else C_OTHER)
    ax.plot([pos, pos], [0, x["reportedBeta"]], color=col, lw=0.9, zorder=2)
    ax.scatter([pos], [x["reportedBeta"]], s=14, color=col, zorder=3, lw=0)
    dy = 0.09 if x["reportedBeta"] >= 0 else -0.09
    ax.text(pos, x["reportedBeta"] + dy, str(int(x["rank"])), ha="center", va="bottom" if dy > 0 else "top", fontsize=6)
ax.set_xlim(X0, X1)
ax.set_ylim(-1.75, 0.75)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylabel(f"{gene('APOH')} pQTL effect\n(SD per alt. allele)")
panel_letter(fig, ax, "A", dx_mm=-11)
# gene track
gx = mm_axes(fig, 13, 58, 50, 7)
gx.set_xlim(X0, X1)
gx.set_ylim(0, 1)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
for g, d in genes.items():
    a, b = max(d["start"] / 1e6, X0), min(d["end"] / 1e6, X1)
    gx.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
        (a, 0.62), b - a, 0.28, color=PAL["light"], lw=0))
    gx.text((a + b) / 2, 0.30, gene(g), ha="center", va="center", fontsize=6)
gx.set_xticks([66.2, 66.3, 66.4])
gx.set_xticklabels(["66.2", "66.3", "66.4"])
gx.set_xlabel("Chromosome 17 position (Mb, GRCh38)")

# ------------------------------------------------------------------ B: parental lifespan by signal
ax = mm_axes(fig, 92, 62, 40, 36)
style_axes(ax)
labels = {1: "1  Cys325Gly", 2: "2  intronic", 3: "3  intronic", 4: "4  upstream", 6: "6  intergenic"}
rows = [(labels[int(x["rank"])], x["wald"], x["wald_se"], C_LEAD if x["rank"] == 1 else (C_S2 if x["rank"] == 2 else C_OTHER), "o")
        for _, x in life.sort_values("rank").iterrows()]
iv = N["lifespan"]["ivw_other"]
rows.append(("Signals 2\u20134, 6 pooled", iv["est"], iv["se"], PAL["ink2"], "D"))
for i, (lab, b, se, col, mk) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.plot([b - Z * se, b + Z * se], [y, y], color=col, lw=0.9)
    ax.scatter([b], [y], s=16 if mk == "o" else 12, marker=mk, color=col, zorder=3, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.axvline(N["lifespan"]["s1"]["wald"], color=C_LEAD, lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.11, 0.2)
ax.set_xlabel("Parental lifespan per SD higher APOH\n(\u2212log hazard ratio, longer life > 0)")
panel_letter(fig, ax, "B", dx_mm=-26)

# ------------------------------------------------------------------ C: Olink and SomaScan at the lead
ax = mm_axes(fig, 152, 62, 18, 36)
style_axes(ax)
vals = [("Olink", plat["olink_beta"], plat["olink_se"]), ("SomaScan", plat["soma_beta"], plat["soma_se"])]
for i, (lab, b, se) in enumerate(vals):
    ax.bar(i, b, width=0.6, color=PAL["magenta_light"] if i else C_LEAD, lw=0)
    ax.plot([i, i], [b - Z * se, b + Z * se], color=PAL["ink"], lw=0.6)
ax.axhline(0, color=PAL["ink2"], lw=0.5)
ax.set_xticks([0, 1])
ax.set_xticklabels([v[0] for v in vals], rotation=35, ha="right", rotation_mode="anchor")
ax.set_ylim(-1.9, 0)
ax.set_yticks([-1.5, -1, -0.5, 0])
ax.set_yticklabels(["\u22121.5", "\u22121", "\u22120.5", "0"])
ax.set_ylabel("Cys325Gly effect on APOH\n(SD per allele)")
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: lead against signal 2, per SD APOH
ax = mm_axes(fig, 34, 11, 62, 34)
style_axes(ax)
order = [("PU_30870", "Triglycerides"), ("FG_I9_AF", "Atrial fibrillation"), ("PU_30780", "LDL cholesterol"),
         ("PU_30640", "Apolipoprotein B"), ("PU_30790", "Lipoprotein(a)"), ("FG_RX_STATIN", "Statin use"),
         ("timmers", "Parental lifespan")]
for i, (o, lab) in enumerate(order):
    y = len(order) - 1 - i
    x = lv.loc[o]
    for b, se, col, mk, dy in ((x["lead_wald"], x["lead_se"], C_LEAD, "o", 0.16), (x["s2_wald"], x["s2_se"], C_S2, "s", -0.16)):
        ax.plot([b - Z * se, b + Z * se], [y + dy, y + dy], color=col, lw=0.9)
        ax.scatter([b], [y + dy], s=13, marker=mk, color=col, zorder=3, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.axhline(4.5, color=PAL["light"], lw=0.5)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([o[1] for o in order][::-1])
ax.set_ylim(-0.6, len(order) - 0.4)
ax.set_xlabel("Effect per SD higher APOH (outcome units)")
ax.scatter([], [], s=13, marker="o", color=C_LEAD, label="Signal 1 (Cys325Gly)")
ax.scatter([], [], s=13, marker="s", color=C_S2, label="Signal 2 (intronic)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.99), ncol=2, handletextpad=0.2, columnspacing=1.2)
panel_letter(fig, ax, "D", dx_mm=-26)

# ------------------------------------------------------------------ E: colocalization with lipid traits and AF
ax = mm_axes(fig, 128, 11, 42, 34)
style_axes(ax)
traits = ["LDL cholesterol", "Apolipoprotein B", "Total cholesterol", "Lipoprotein(a)", "Triglycerides",
          "Atrial fibrillation"]
for i, t in enumerate(traits):
    y = len(traits) - 1 - i
    for rank, col, dy in ((1, C_LEAD, 0.17), (2, C_S2, -0.17)):
        x = cs[(cs["rank"] == rank) & (cs["trait"] == t)].iloc[0]
        h = 0.0 if pd.isna(x["max_h4"]) else x["max_h4"]
        ax.barh(y + dy, h, height=0.32, color=col, lw=0)
ax.axvline(0.8, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(range(len(traits)))
ax.set_yticklabels(traits[::-1])
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_ylim(-0.6, len(traits) - 0.4)
ax.set_xlabel("Highest colocalization H4")
panel_letter(fig, ax, "E", dx_mm=-24)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
