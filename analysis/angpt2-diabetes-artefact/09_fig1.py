"""Figure 1: the ANGPT2 'cis' signal that tracks diabetes sits at PPP1R3B, is shared by 61 other proteins, and is not
reproduced by the ANGPT2 variants next to the gene. Reads only results/ and numbers.json."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, RES, SITE  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
sets = pd.read_csv(RES / "angpt2_credible_sets.tsv", sep="\t")
reg = pd.read_csv(RES / "finngen_region.tsv", sep="\t")
prot = pd.read_csv(RES / "rs4841133_proteins.tsv", sep="\t")
al = pd.read_csv(RES / "allelic_series.tsv", sep="\t")
PPP, PROX, OTH = PAL["magenta"], PAL["blue"], PAL["mid"]
coords = pd.read_csv(RES / "gene_coords.tsv", sep="\t").set_index("symbol")
a_tss, a_start, a_end = (int(coords.loc["ANGPT2", c]) for c in ["tss", "start", "end"])
p_tss, p_start, p_end = (int(coords.loc["PPP1R3B", c]) for c in ["tss", "start", "end"])
MB = 1e6

fig = new_figure(height_mm=116)

# ------------------------------------------------------------------ A: ANGPT2 credible sets on chromosome 8
ax = mm_axes(fig, 13, 64, 80, 40)
style_axes(ax)
cis = sets[~sets["isTransQtl"]].copy()
ax.axvspan((a_start - MB) / MB, (a_end + MB) / MB, color=PAL["blue_light"], alpha=0.45, lw=0, zorder=0)
ax.text((a_start - MB) / MB + 0.06, 101, "UK Biobank cis window (1 Mb)", fontsize=5.8, ha="left", va="top")
ax.annotate("", xy=(10.0, 108), xytext=(5.3, 108), annotation_clip=False,
            arrowprops=dict(arrowstyle="<->", lw=0.6, color=PAL["ink2"], shrinkA=0, shrinkB=0))
ax.text(7.65, 110, "Open Targets cis window (5 Mb from the start site) spans the plot", fontsize=5.8, ha="center", va="bottom")
for _, s in cis.iterrows():
    col = PPP if s["lead"] == "8_9326154_A_G" else PROX
    x = s["pos"] / MB
    ax.plot([x, x], [0, s["mlog10p"]], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
    ax.plot(x, s["mlog10p"], "o", ms=3.2, mfc=col, mec=col, zorder=3)
lead = cis[cis["lead"] == "8_9326154_A_G"].iloc[0]
ax.text(lead["pos"] / MB, lead["mlog10p"] + 5, "rs4841133", fontsize=5.8, ha="center", va="bottom")
top = cis.sort_values("mlog10p").iloc[-1]
ax.text(top["pos"] / MB + 0.12, top["mlog10p"], top["rsid"], fontsize=5.8, ha="left", va="center")
ax.axhline(0, color=PAL["ink2"], lw=0.4, zorder=1)
for g0, g1, name in [(a_start, a_end, "ANGPT2"), (p_start, p_end, "PPP1R3B")]:
    ax.add_patch(Rectangle((g0 / MB, -11), max(g1 - g0, 25000) / MB, 5, color=PAL["ink"], lw=0))
    ax.text(g0 / MB - 0.06, -8.5, gene(name), fontsize=5.8, ha="right", va="center")
y_br = 40
ax.annotate("", xy=(lead["pos"] / MB, y_br), xytext=(a_tss / MB, y_br),
            arrowprops=dict(arrowstyle="<->", lw=0.6, color=PAL["ink2"], shrinkA=0, shrinkB=0))
ax.text((lead["pos"] + a_tss) / 2 / MB, y_br + 2, f"{N['shared']['dist_angpt2_mb_2dp']:.2f} Mb", fontsize=5.8,
        ha="center", va="bottom")
ax.set_xlim(5.3, 10.0)
ax.set_ylim(-14, 100)
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_xticks([6, 7, 8, 9, 10])
ax.set_xlabel("Chromosome 8 position (Mb)")
ax.set_ylabel("ANGPT2 −log10 P")
panel_letter(fig, ax, "A", dx_mm=-11, dy_mm=5)

# ------------------------------------------------------------------ B: FinnGen type 2 diabetes around rs4841133
ax = mm_axes(fig, 110, 64, 58, 40)
style_axes(ax)
x = reg["pos"] / MB
inset = reg["in_angpt2_set"]
ax.scatter(x[~inset], reg.loc[~inset, "mlogp"], s=1.5, c=OTH, linewidths=0, zorder=2, rasterized=True)
ax.scatter(x[inset], reg.loc[inset, "mlogp"], s=9, c=PPP, linewidths=0, zorder=3)
ax.text(9.326154 + 0.03, reg["mlogp"].max(), "rs4841133 and\n4 proxies", fontsize=5.8, ha="left", va="center")
ax.axhline(0, color=PAL["ink2"], lw=0.4, zorder=1)
ax.add_patch(Rectangle((p_start / MB, -1.45), (p_end - p_start) / MB, 0.6, color=PAL["ink"], lw=0))
ax.text(p_start / MB - 0.015, -1.15, gene("PPP1R3B"), fontsize=5.8, ha="right", va="center")
ax.set_xlim(8.826154, 9.826154)
ax.set_ylim(-1.7, 12)
ax.set_yticks([0, 2, 4, 6, 8, 10, 12])
ax.set_xticks([8.9, 9.1, 9.3, 9.5, 9.7])
ax.set_xlabel("Chromosome 8 position (Mb)")
ax.set_ylabel("Type 2 diabetes −log10 P")
panel_letter(fig, ax, "B", dx_mm=-11, dy_mm=5)

# ------------------------------------------------------------------ C: UKB-PPP proteins whose credible sets hold rs4841133
ax = mm_axes(fig, 13, 11, 42, 38)
style_axes(ax)
pr = prot.sort_values("p_lead").reset_index(drop=True)
pr["ml"] = -np.log10(pr["p_lead"])
cols = [PPP if t == "ANGPT2" else OTH for t in pr["target"]]
ax.bar(np.arange(1, len(pr) + 1), pr["ml"], width=0.8, color=cols, lw=0)
ia = int(pr.index[pr["target"] == "ANGPT2"][0])
ax.annotate("ANGPT2, the one\nlabeled cis", xy=(ia + 1, pr.loc[ia, "ml"] + 1), xytext=(ia + 9, 45),
            fontsize=5.8, ha="left", va="center",
            arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["ink2"], shrinkA=1, shrinkB=1))
ax.text(len(pr), 72, f"{N['shared']['ukbppp_other']} other proteins,\nall labeled trans", fontsize=5.8, ha="right",
        va="top")
ax.set_xlim(0, len(pr) + 1)
ax.set_ylim(0, 75)
ax.set_xticks([1, 20, 40, 60])
ax.set_xlabel("UK Biobank protein (rank by P)")
ax.set_ylabel("−log10 P at the locus")
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: diabetes effect against ANGPT2 effect per variant
ax = mm_axes(fig, 72, 11, 42, 38)
style_axes(ax)
d = al.copy()
flip = np.sign(d["pqtl_beta"])          # orient every lead to its ANGPT2-raising allele
d["bx"], d["by"] = d["pqtl_beta"] * flip, d["fg_beta"] * flip
xs = np.array([0, 0.175])
ax.plot(xs, xs * N["allelic"]["ppp1r3b_wald"], color=PPP, lw=0.7, ls=(0, (3, 2)), zorder=1)
ax.plot(xs, xs * N["allelic"]["ivw"], color=PROX, lw=0.7, zorder=1)
ax.axhline(0, color=PAL["ink2"], lw=0.4, zorder=0)
for _, r in d.iterrows():
    prim = r["role"] == "PPP1R3B set"
    excl = "excluded" in r["role"]
    col = PPP if prim else PROX
    ax.plot([r["bx"], r["bx"]], [r["by"] - 1.96 * r["fg_se"], r["by"] + 1.96 * r["fg_se"]], color=col, lw=0.7, zorder=2)
    ax.plot(r["bx"], r["by"], "o", ms=3.2, mfc="white" if excl else col, mec=col, mew=0.7, zorder=3)
r1 = d[d["rsid"] == "rs1968586"].iloc[0]
ax.text(r1["bx"], r1["by"] - 0.016, "rs1968586", fontsize=5.8, ha="center", va="top")
r0 = d[d["rsid"] == "rs4841133"].iloc[0]
ax.text(r0["bx"] - 0.006, r0["by"] + 0.01, "rs4841133", fontsize=5.8, ha="right", va="center")
ax.text(0.175, 0.175 * N["allelic"]["ppp1r3b_wald"] + 0.006, "Slope set by\nrs4841133", fontsize=5.8, ha="right",
        va="bottom")
ax.text(0.003, -0.009, "Gene-proximal fit", fontsize=5.8, ha="left", va="top")
ax.set_xlim(0, 0.18)
ax.set_ylim(-0.06, 0.12)
ax.set_xticks([0, 0.05, 0.1, 0.15])
ax.set_yticks([-0.05, 0, 0.05, 0.1])
ax.set_xlabel("ANGPT2 increase per allele (SD, approx.)")
ax.set_ylabel("Type 2 diabetes log odds per allele")
panel_letter(fig, ax, "D", dx_mm=-12)

# ------------------------------------------------------------------ E: Wald ratios
ax = mm_axes(fig, 141, 11, 27, 38)
style_axes(ax)
order = ["rs4841133", "rs1968586", "rs2959812", "rs55633437", "rs73184454"]
rows = [(r, al.set_index("rsid").loc[r]) for r in order]
for i, (rs, a) in enumerate(rows):
    col = PPP if rs == "rs4841133" else PROX
    ax.plot([a["wald"] - 1.96 * a["wald_se"], a["wald"] + 1.96 * a["wald_se"]], [-i, -i], color=col, lw=0.9,
            solid_capstyle="butt")
    ax.plot(a["wald"], -i, "o", ms=3.2, mfc=col, mec=col)
iv, ivse = N["allelic"]["ivw"], N["allelic"]["ivw_se"]
yi = -len(rows) - 0.2
ax.fill([iv - 1.96 * ivse, iv, iv + 1.96 * ivse, iv], [yi, yi + 0.32, yi, yi - 0.32], color=PROX, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks([-i for i in range(len(rows))] + [yi])
ax.set_yticklabels(order + ["Pooled (4)"], fontsize=5.8)
ax.set_xlim(-0.7, 0.9)
ax.set_xticks([-0.5, 0, 0.5])
ax.set_ylim(yi - 0.7, 0.6)
ax.set_xlabel("Log odds per SD ANGPT2")
panel_letter(fig, ax, "E", dx_mm=-17)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
