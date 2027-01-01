"""Figure 1 of fam151a-zygotic-knockouts: FAM151A is among the most strongly induced genes of human zygotic genome
activation, yet five truncating alleles give 1,281 homozygous carriers in gnomAD, close to Hardy-Weinberg expectation
within ancestry groups.

    python3 -I analysis/fam151a-zygotic-knockouts/04_fig1.py

Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

SLUG = "fam151a-zygotic-knockouts"
A = REPO / "analysis" / SLUG
R = A / "results"
N = json.loads((A / "numbers.json").read_text())
G, Zj = N["gnomad"], N["zga"]
C_F, C_O, C_K = PAL["magenta"], PAL["mid"], PAL["blue"]
rng = np.random.default_rng(1)

fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: protein with the truncating alleles
ax = mm_axes(fig, 5, 57, 58, 39)
L = G["length"]
ax.set_xlim(-65, L + 15)
ax.set_ylim(0, 10)
ax.axis("off")
y0 = 3.2
ax.add_patch(mpatches.Rectangle((1, y0 - 0.3), L - 1, 0.6, color=PAL["mid2"], lw=0))
for (s, e), lab in zip(G["pfam_domains"], ("domain 1", "domain 2")):
    ax.add_patch(mpatches.Rectangle((s, y0 - 0.75), e - s, 1.5, color=PAL["blue_light"], lw=0))
    ax.text((s + e) / 2, y0, lab, ha="center", va="center", fontsize=5.5)
ax.text(1, y0 - 1.5, "1", ha="center", va="top", fontsize=5.5)
ax.text(L, y0 - 1.5, f"{L}", ha="center", va="top", fontsize=5.5)
al = sorted(G["alleles"], key=lambda a: a["last_codon"])
maxh = max(a["hom"] for a in al)
# one row of labels in short (one-letter) protein notation, in the order of the alleles along the protein, placed so
# that no leader line crosses another line or a stalk
AA = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
      "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
      "Tyr": "Y", "Val": "V", "Ter": "*"}


def short(hgvsp):
    out = hgvsp.replace("p.", "")
    for k, v in AA.items():
        out = out.replace(k, v)
    return out


lab_x = [-10, 105, 220, 335, 470]
yl = 9.9
for a, xl in zip(al, lab_x):
    x = a["last_codon"]
    top = y0 + 0.75 + 0.6 + 1.8 * np.log10(a["hom"] + 1) / np.log10(maxh + 1)
    ax.plot([x, x], [y0 + 0.75, top], color=C_F, lw=0.8)
    ax.plot(x, top, "o", ms=2.8, color=C_F, mec="none")
    name = short(a["hgvsp"]) if a["hgvsp"] else a["hgvsc"]
    ax.text(xl, yl, name, ha="center", va="top", fontsize=4.8)
    ax.text(xl, yl - 0.7, f"n = {a['hom']:,}", ha="center", va="top", fontsize=4.8)
    ax.plot([xl, x], [yl - 1.55, top + 0.25], color=PAL["mid"], lw=0.4)
ax.text(L / 2, 0.4, "FAM151A residue", ha="center", va="bottom", fontsize=5.5)

# ---------------------------------------------------------------- B: FAM151A per cell across preimplantation stages
cells = pd.read_csv(R / "fam151a_cells.tsv", sep="\t")
stages = [("oocyte", "Oocyte"), ("zygote", "Zygote"), ("2cell", "2-cell"), ("4cell", "4-cell"), ("8cell", "8-cell"),
          ("morula", "Morula"), ("blastocyst", "Blastocyst")]
axb = mm_axes(fig, 76, 64, 42, 32)
style_axes(axb)
OFF = 0.1
for i, (s, lab) in enumerate(stages):
    v = cells[(cells.dataset == "GSE36552") & (cells.group == s)].rpkm.values
    yv = np.log10(v + OFF)
    col = C_F if s == "8cell" else PAL["violet_mid"]
    axb.scatter(i + rng.uniform(-0.22, 0.22, len(v)), yv, s=3, color=col, lw=0, zorder=2)
    axb.plot([i - 0.3, i + 0.3], [np.log10(np.median(v) + OFF)] * 2, color=PAL["ink"], lw=0.8, zorder=3)
axb.set_xticks(range(len(stages)))
axb.set_xticklabels([l for _, l in stages], rotation=40, ha="right", rotation_mode="anchor")
axb.set_yticks(np.log10(np.array([0, 1, 10, 100, 1000]) + OFF))
axb.set_yticklabels(["0", "1", "10", "100", "1,000"])
axb.set_ylabel(f"{gene('FAM151A')} RPKM per cell")
axb.set_ylim(np.log10(OFF) - 0.15, np.log10(3000))
axb.tick_params(axis="x", length=0)

# ---------------------------------------------------------------- C: the ZGA8 set ranked by induction
Z = pd.read_csv(R / "zga8.tsv", sep="\t")
axc = mm_axes(fig, 132, 64, 36, 32)
style_axes(axc)
axc.scatter(Z.rank_fold, Z.log2fold, s=2.2, color=C_O, lw=0, zorder=1)
known = ["ZSCAN4", "DUXA", "LEUTX"]
K = Z[Z.symbol.isin(known)]
axc.scatter(K.rank_fold, K.log2fold, s=8, color=C_K, lw=0, zorder=2, label="known 8-cell genes")
f = Z[Z.symbol == "FAM151A"].iloc[0]
axc.scatter([f.rank_fold], [f.log2fold], s=16, color=C_F, lw=0, zorder=3)
axc.annotate(f"{gene('FAM151A')}, rank {int(f.rank_fold)}", (f.rank_fold, f.log2fold),
             xytext=(f.rank_fold * 2.2, f.log2fold + 0.9), fontsize=5.5,
             arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
axc.set_xscale("log")
axc.set_xlim(0.8, len(Z) * 1.25)
axc.set_xticks([1, 10, 100, len(Z)])
axc.set_xticklabels(["1", "10", "100", f"{len(Z)}"])
axc.xaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
axc.set_xlabel("Rank among 8-cell-induced genes")
axc.set_ylabel("Induction over oocyte\nand zygote (log2)")
axc.set_ylim(2.6, 11.8)
axc.legend(loc="lower left", fontsize=5, borderaxespad=0.0, handletextpad=0.1, markerscale=1.2)

# ---------------------------------------------------------------- D: FAM151A by embryonic day (independent dataset)
axd = mm_axes(fig, 13, 12, 34, 34)
style_axes(axd)
days = ["E3", "E4", "E5", "E6", "E7"]
for i, dday in enumerate(days):
    v = cells[(cells.dataset == "E-MTAB-3929") & (cells.group == dday)].rpkm.values
    yv = np.log10(v + OFF)
    sub = rng.choice(len(v), size=min(len(v), 150), replace=False)
    axd.scatter(i + rng.uniform(-0.25, 0.25, len(sub)), yv[sub], s=2, color=PAL["violet_mid"], lw=0, zorder=2)
    axd.plot([i - 0.32, i + 0.32], [np.log10(np.median(v) + OFF)] * 2, color=PAL["ink"], lw=0.8, zorder=3)
axd.set_xticks(range(len(days)))
axd.set_xticklabels(["Day 3", "Day 4", "Day 5", "Day 6", "Day 7"], rotation=40, ha="right", rotation_mode="anchor")
axd.set_yticks(np.log10(np.array([0, 1, 10, 100, 1000, 10000]) + OFF))
axd.set_yticklabels(["0", "1", "10", "100", "1,000", "10,000"])
axd.set_ylabel(f"{gene('FAM151A')} RPKM per cell")
axd.tick_params(axis="x", length=0)

# ---------------------------------------------------------------- E: observed against expected homozygotes, main allele
m = G["main"]
axe = mm_axes(fig, 70, 12, 38, 34)
style_axes(axe)
cats = [("observed", "Observed", C_F), ("hom_exp_ancestry", "Expected within\nancestry groups", PAL["violet_mid"]),
        ("hom_exp_pooled", "Expected, pooled", C_O)]
for j, cs in enumerate(("exome", "genome")):
    vals = [m[f"hom_{cs}"], m[f"hom_exp_ancestry_{cs}"], m[f"hom_exp_pooled_{cs}"]]
    for k, ((_, lab, col), v) in enumerate(zip(cats, vals)):
        axe.scatter(j * 4 + k, v, s=22, color=col, lw=0, zorder=3, label=lab if j == 0 else None)
axe.set_xlim(-0.8, 6.8)
axe.set_yscale("log")
axe.set_ylim(30, 3000)
axe.set_yticks([30, 100, 300, 1000, 3000])
axe.set_yticklabels(["30", "100", "300", "1,000", "3,000"])
axe.yaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
axe.set_xticks([1, 5])
axe.set_xticklabels([f"Exomes\n({m['n_people_exome']:,.0f})", f"Genomes\n({m['n_people_genome']:,.0f})"])
axe.tick_params(axis="x", length=0)
axe.set_ylabel("Homozygotes, p.Pro335AlafsTer4")
axe.legend(loc="upper right", fontsize=5, borderaxespad=0.0, handlelength=0.8)

# ---------------------------------------------------------------- F: by ancestry group
Gg = pd.read_csv(R / "gnomad_main_by_group.tsv", sep="\t")
Gg = Gg[(Gg.hom_exp >= 1) | (Gg.hom >= 1)]
axf = mm_axes(fig, 128, 12, 34, 34)
style_axes(axf)
lo, hi = 0.25, 1500
axf.plot([lo, hi], [lo, hi], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
names = {"nfe": "Non-Finnish European", "fin": "Finnish", "remaining": "Remaining", "asj": "Ashkenazi Jewish",
         "amr": "Admixed American", "mid": "Middle Eastern", "afr": "African", "sas": "South Asian"}
for cs, mk, col in (("exome", "o", C_F), ("genome", "s", PAL["violet"])):
    s = Gg[Gg.callset == cs]
    axf.scatter(s.hom_exp.clip(lower=lo * 1.2), s.hom.clip(lower=lo * 1.2), s=9, marker=mk, color=col, lw=0,
                label=cs + "s", zorder=2)
for r in Gg[(Gg.callset == "exome") & Gg.group.isin(["nfe", "fin", "remaining"])].itertuples():
    axf.annotate(names[r.group], (r.hom_exp, r.hom), xytext=(-4, 3), textcoords="offset points", ha="right",
                 fontsize=5)
axf.set_xscale("log")
axf.set_yscale("log")
axf.set_xlim(lo, hi)
axf.set_ylim(lo, hi)
ticks = [1, 10, 100, 1000]
axf.set_xticks(ticks)
axf.set_xticklabels([f"{t:,}" for t in ticks])
axf.set_yticks(ticks)
axf.set_yticklabels([f"{t:,}" for t in ticks])
axf.xaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
axf.yaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
axf.set_xlabel("Expected homozygotes")
axf.set_ylabel("Observed homozygotes")
axf.legend(loc="lower right", fontsize=5, borderaxespad=0.0, handletextpad=0.1)

for a_, l_, dx in ((ax, "A", -3.0), (axb, "B", -11.0), (axc, "C", -12.0), (axd, "D", -11.0), (axe, "E", -11.0),
                   (axf, "F", -10.0)):
    panel_letter(fig, a_, l_, dx_mm=dx)
audit_text(fig)
(A / "figures").mkdir(exist_ok=True)
save(fig, str(A / "figures/fig1"))
site = REPO / "site/assets/figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(A / "figures/fig1.png", site / "fig1.png")
print("wrote fig1")
