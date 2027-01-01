"""Figure 1: the camelid APOC3 stop, its spread across assemblies, and its expression in liver.

Reads results/*.tsv and numbers.json; writes figures/fig1.{pdf,png}.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullLocator

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
P = N["protein"]


def rd(name):
    return pd.read_csv(RES / name, sep="\t", keep_default_na=False)


fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: protein schematic
ax = mm_axes(fig, 8, 68, 96, 38)
ax.set_xlim(-6, 104)
ax.set_ylim(0, 10)
ax.axis("off")
sig, mat = P["signal_peptide"], P["human_mature"]
L = P["human_precursor"]
site = P["site_precursor"]
g0, g1 = P["gap_precursor_start"], P["gap_precursor_end"]
before = P["camelid_residues_before_stop"]
aro_h = [a + sig for a in P["aromatic_mature_kept"] + P["aromatic_mature_lost"] + P["aromatic_mature_changed"]]
H = 1.3


def bar(y, x0, x1, color, hatch=None):
    ax.add_patch(Rectangle((x0, y - H / 2), x1 - x0, H, facecolor=color, edgecolor=INK, lw=0.4, hatch=hatch))


# human
yh, yc = 7.4, 3.0
bar(yh, 0, sig, PAL["light"])
bar(yh, sig, site - 1, PAL["blue_light"])
bar(yh, site - 1, L, PAL["magenta_light"])
ax.text(-1.5, yh, "Human", ha="right", va="center")
for a in aro_h:
    ax.plot([a - 0.5, a - 0.5], [yh + H / 2, yh + H / 2 + 0.7], color=INK, lw=0.5)
ax.text(sig / 2, yh - 1.5, "signal", ha="center", va="top", fontsize=6)
ax.text((site - 1 + L) / 2, yh + H / 2 + 0.9, "lost in camelids", ha="center", va="bottom", fontsize=6)
ax.annotate("", xy=(site - 0.5, yh - H / 2 - 0.1), xytext=(site - 0.5, yh - H / 2 - 1.4),
            arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.5, mutation_scale=5))
ax.text(site + 0.5, yh - H / 2 - 1.6, f"E{P['site_mature']} (codon {site})", ha="left", va="top", fontsize=6)
# camelid: residues 1..g0-1, gap, then to the stop
bar(yc, 0, sig, PAL["light"])
bar(yc, sig, g0 - 1, PAL["blue_light"])
ax.plot([g0 - 1, g1], [yc, yc], color=INK, lw=0.5, ls=(0, (1.5, 1.2)))
bar(yc, g1, site - 1, PAL["blue_light"])
ax.text(site + 0.3, yc, "stop (TAA)", ha="left", va="center", fontsize=6)
ax.text(-1.5, yc, "Camelids", ha="right", va="center")
ax.text((g0 - 1 + g1) / 2, yc - H / 2 - 0.4, f"{P['gap_len']} residues absent", ha="center", va="top", fontsize=6)
for a in P["aromatic_mature_kept"]:
    x = a + sig - 0.5
    ax.plot([x, x], [yc + H / 2, yc + H / 2 + 0.7], color=INK, lw=0.5)
# residue scale
for v in (1, sig + 1, 60, site, L):
    ax.text(v - 0.5, 0.2, str(v), ha="center", va="bottom", fontsize=6)
ax.text(L + 2, 0.2, "precursor residue", ha="left", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=-1)

# ------------------------------------------------------------------ B: TOGA calls
C = rd("toga_calls.tsv")
grp = {"Tylopoda": "Camelids", "Ruminantia": "Ruminants", "Suina": "Pigs, peccaries", "Whippomorpha": "Whales, hippos"}
C["group"] = C.order.map(grp).fillna("Other mammals")
order = ["Camelids", "Ruminants", "Pigs, peccaries", "Whales, hippos", "Other mammals"]
classes = [("I", "intact", PAL["blue_light"]), ("PI", "partly intact", PAL["dusty"]),
           ("UL", "uncertain loss", PAL["magenta"]), ("L", "lost", PAL["violet"]),
           ("M", "missing or other", PAL["mid2"])]
ax = mm_axes(fig, 130, 74, 32, 30)
style_axes(ax)
for i, gname in enumerate(order):
    sub = C[C.group == gname]
    n = len(sub)
    left = 0
    for c, lab, col in classes:
        k = int((sub.APOC3 == c).sum()) if c != "M" else int((~sub.APOC3.isin(["I", "PI", "UL", "L"])).sum())
        ax.barh(i, k / n, left=left, color=col, edgecolor="none", height=0.62)
        left += k / n
    ax.text(1.02, i, str(n), va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order)
ax.invert_yaxis()
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel(f"Share of assemblies ({gene('APOC3')} call)")
handles = [Rectangle((0, 0), 1, 1, color=col) for _, _, col in classes]
ax.legend(handles, [lab for _, lab, _ in classes], loc="upper center", bbox_to_anchor=(0.2, -0.36), ncol=3,
          columnspacing=0.8, handlelength=0.8)
panel_letter(fig, ax, "B", dx_mm=-27, dy_mm=2.6)

# ------------------------------------------------------------------ C: raw genome checks
G = rd("genome_checks.tsv")
G = G.iloc[::-1].reset_index(drop=True)
lab = {"camdro_mezayen": "Dromedary (Mezayen)", "camdro_mcamdro1": "Dromedary (mCamDro1)",
       "cambac_camelus1": "Bactrian (Camelus.1.0)", "lamgla_dnazoo": "Llama", "vicpac_mvicpac1": "Alpaca (mVicPac1)",
       "vicpac_vicpac4": "Alpaca (VicPac4)", "susscr_ss11": "Pig (control)"}
ax = mm_axes(fig, 32, 14, 46, 32)
ax.set_xlim(-0.7, 2.7)
ax.set_ylim(-0.6, len(G) - 0.4)
for i, r in G.iterrows():
    ok_stop = r.site_codon == "TAA"
    ax.text(0, i, r.site_codon, ha="center", va="center", fontsize=6,
            bbox=dict(boxstyle="round,pad=0.25", fc=PAL["magenta_light"] if ok_stop else PAL["blue_light"], ec="none"))
    pig_q = f"{int(r.ss_APOC3_st)} / {int(r.ss_APOC3_fs)}"
    ax.text(1, i, pig_q, ha="center", va="center", fontsize=6)
    ap = float(r.hs_APOA1_qcov) == 1 and int(r.hs_APOA1_fs) == 0 and int(r.hs_APOA1_st) == 0
    ax.scatter([2], [i], s=14, marker="o", color=PAL["sage"] if ap else PAL["red"], edgecolor="none")
ax.set_yticks(range(len(G)))
ax.set_yticklabels([lab[x] for x in G.label])
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["codon at\nhuman E83", "stops /\nframeshifts", f"{gene('APOA1')}\nintact"])
ax.xaxis.tick_top()
for s in ("top", "right", "bottom", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(length=0)
panel_letter(fig, ax, "C", dx_mm=-28, dy_mm=7)

# ------------------------------------------------------------------ D: the missing exon-3 stretch
ax = mm_axes(fig, 86, 14, 30, 32)
style_axes(ax)
y = np.arange(len(G))
for i, r in G.iterrows():
    ax.plot([0, r.segment_null_max], [i, i], color=PAL["light"], lw=3, solid_capstyle="butt")
    ax.plot([r.segment_null_p95], [i], marker="|", color=PAL["ink2"], ms=5)
    ax.scatter([r.segment_best_score], [i], s=14, color=PAL["blue"] if r.group == "control" else PAL["magenta"],
               zorder=3, edgecolor="none")
ax.set_yticks(y)
ax.set_yticklabels([])
ax.set_ylim(-0.6, len(G) - 0.4)
ax.set_xlim(0, 100)
ax.set_xlabel("Best match score of the\n20-residue pig stretch")
panel_letter(fig, ax, "D", dx_mm=-5, dy_mm=7)

# ------------------------------------------------------------------ E: liver RNA reads
K = rd("rnaseq_kmers.tsv")
runs = sorted(K.run.unique())
ax = mm_axes(fig, 134, 16, 34, 28)
style_axes(ax)
cats = [("stop_TAA", "stop (TAA)", PAL["magenta"]), ("anc_GAG", "ancestral", PAL["mid"]),
        ("spliced_ex3_ex4", "exon 3-4 splice", PAL["blue"]), ("unspliced_ex3", "unspliced", PAL["mid"])]
w = 0.36
for j, run in enumerate(runs):
    d = dict(zip(K[K.run == run].kmer, K[K.run == run].reads.astype(int)))
    for i, (k, labk, col) in enumerate(cats):
        v = d[k] + (d["anc_GAA"] if k == "anc_GAG" else 0)
        x = i + (j - 0.5) * w
        ax.bar(x, max(v, 0.6), width=w * 0.92, color=col, edgecolor="none", alpha=1 if j == 0 else 0.6)
        ax.text(x, max(v, 0.6) * 1.25, str(v), ha="center", va="bottom", fontsize=5, rotation=90)
ax.set_yscale("log")
ax.set_ylim(0.5, 2e5)
ax.set_xticks(range(len(cats)))
ax.set_xticklabels([c[1] for c in cats], rotation=30, ha="right", rotation_mode="anchor")
ax.set_ylabel("Reads in 4 million spots")
ax.set_yticks([1, 10, 100, 1000, 10000])
ax.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
ax.yaxis.set_minor_locator(NullLocator())
ax.legend([Rectangle((0, 0), 1, 1, color=PAL["ink2"]), Rectangle((0, 0), 1, 1, color=PAL["ink2"], alpha=0.6)],
          ["camel 1", "camel 2"], loc="upper right", ncol=2, columnspacing=0.6, handlelength=0.8)
panel_letter(fig, ax, "E", dx_mm=-12, dy_mm=9)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
print("wrote", out)
