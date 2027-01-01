"""Figure 2: the HMTB-raising haplotype lowers KYAT3 mRNA and protein. Reads results/ (including the Ensembl genes of the
locus window in results/locus_genes.tsv, for the gene track) and numbers.json."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import ANCHOR, MARKERS, WIN_HI, WIN_LO  # noqa: E402

RES = HERE / "results"
num = json.load(open(HERE / "numbers.json"))
L = pd.read_csv(RES / "locus.tsv", sep="\t")
V = pd.read_csv(RES / "ld_vep.tsv", sep="\t")
G = pd.read_csv(RES / "gtex_kyat3.tsv", sep="\t")
P = pd.read_csv(RES / "cohort_panel.tsv", sep="\t")
E = pd.read_csv(RES / "eqtlgen_kyat3.tsv", sep="\t")
genes = pd.read_csv(RES / "locus_genes.tsv", sep="\t").to_dict("records")
ldset = set(V.pos)
C_HMTB, C_PROT, C_LD, C_OTHER = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]


def minus(s):
    return str(s).replace("-", "\u2212")


fig = new_figure(92)
xlo, xhi = WIN_LO / 1e6, WIN_HI / 1e6


def regional(ax, acc, col, ylab, ymax, yticks):
    d = L[L.acc == acc]
    inld = d.base_pair_location.isin(ldset)
    ax.scatter(d.base_pair_location[~inld] / 1e6, d.mlog10p[~inld], s=2.5, color=C_OTHER, lw=0, zorder=2)
    ax.scatter(d.base_pair_location[inld] / 1e6, d.mlog10p[inld], s=5, color=col, lw=0, zorder=3)
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(0, ymax)
    ax.set_yticks(yticks)
    ax.set_ylabel(ylab)
    style_axes(ax)


# ---------------------------------------------------------------- A, B: regional plots and genes
ax1 = mm_axes(fig, 14, 62, 78, 24)
regional(ax1, "GCST90200258", C_HMTB, "HMTB\n\u2212log10 p", 215, [0, 100, 200])
ax1.set_xticklabels([])
panel_letter(fig, ax1, "A", dx_mm=-12)
ax2 = mm_axes(fig, 14, 33, 78, 24)
regional(ax2, "GCST90241722", C_PROT, "KYAT3 protein\n\u2212log10 p", 13, [0, 5, 10])
ax2.set_xticklabels([])
panel_letter(fig, ax2, "B", dx_mm=-12)
gx = mm_axes(fig, 14, 11, 78, 13)
gx.set_xlim(xlo, xhi)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
rows = []
for g in sorted(genes, key=lambda g: g["start"]):
    name = g["name"]
    lvl = 0
    while any(r[0] == lvl and r[1] > g["start"] - 8000 for r in rows):
        lvl += 1
    rows.append((lvl, g["end"]))
    y = -lvl * 1.1
    a, b = max(g["start"], WIN_LO) / 1e6, min(g["end"], WIN_HI) / 1e6
    gx.plot([a, b], [y, y], color=C_HMTB if name == "KYAT3" else INK, lw=2.2 if name == "KYAT3" else 1.2,
            solid_capstyle="butt")
    gx.text((a + b) / 2, y + 0.3, gene(name), ha="center", va="bottom", fontsize=5.5)
gx.set_ylim(-max(r[0] for r in rows) * 1.1 - 0.6, 1.2)
gx.set_xlabel("Chromosome 1 position (Mb, GRCh38)")
gx.set_xticks([88.85, 88.9, 88.95, 89.0, 89.05])
for a in (ax1, ax2):
    a.axvline(MARKERS[ANCHOR][0] / 1e6, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=1)

# ---------------------------------------------------------------- C: GTEx tissues
k = G[G.geneSymbol == "KYAT3"].sort_values("nes_raise").reset_index(drop=True)
cx = mm_axes(fig, 110, 50, 56, 36)
style_axes(cx)
panel_letter(fig, cx, "C", dx_mm=-12)
brain = k.tissueSiteDetailId.str.startswith("Brain")
cx.scatter(np.arange(len(k))[~brain], k.nes_raise[~brain], s=7, color=PAL["sage"], lw=0, zorder=3, label="Other tissues")
cx.scatter(np.arange(len(k))[brain], k.nes_raise[brain], s=7, color=C_LD, lw=0, zorder=3, label="Brain")
cx.axhline(0, color=INK, lw=0.5)
cx.set_xlim(-1.5, len(k) + 0.5)
cx.set_ylim(-0.9, 0.1)
cx.set_yticks([-0.8, -0.6, -0.4, -0.2, 0])
cx.set_yticklabels([minus(f"{t:.1f}") if t else "0" for t in [-0.8, -0.6, -0.4, -0.2, 0]])
cx.set_xticks([])
cx.set_xlabel(f"GTEx tissues ({len(k)}), sorted")
cx.set_ylabel(f"Effect on {gene('KYAT3')} mRNA (NES)")
cx.legend(loc="lower right", fontsize=5.5, handletextpad=0.1, borderaxespad=0.3)

# ---------------------------------------------------------------- D: blood mRNA and protein
dx = mm_axes(fig, 132, 11, 34, 28)
style_axes(dx)
panel_letter(fig, dx, "D", dx_mm=-34)
pr = P[P.trait == "KYAT3 protein"].set_index("acc")
items = [("mRNA, blood (eQTLGen)", float(E.loc[E.marker == ANCHOR, "z_raise"].iloc[0]), PAL["ink2"]),
         ("Protein, plasma (INTERVAL)", float(pr.loc["GCST90241722", "z"]), C_PROT),
         ("Protein, plasma (Knight)", float(pr.loc["GCST90617717", "z"]), C_PROT),
         ("Protein, CSF (Knight)", float(pr.loc["GCST90421872", "z"]), C_PROT)]
for i, (lab, z, col) in enumerate(items):
    dx.barh([i], [z], height=0.55, color=col, lw=0)
dx.set_yticks(range(len(items)))
dx.set_yticklabels([x[0] for x in items], fontsize=6)
dx.tick_params(axis="y", length=0)
dx.set_ylim(len(items) - 0.5, -0.6)
dx.axvline(0, color=INK, lw=0.5)
dx.set_xlim(-55, 2)
dx.set_xticks([-50, -25, 0])
dx.set_xticklabels([minus(t) for t in [-50, -25, 0]])
dx.set_xlabel("z per HMTB-raising allele")

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "kyat3-hmtb"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
