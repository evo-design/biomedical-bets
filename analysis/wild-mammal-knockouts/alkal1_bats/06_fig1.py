"""Figure 1: ALKAL1 is lost across bats while ALKAL2 and ALK are kept (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import blended_transform_factory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
t = pd.read_csv(RES / "toga_assemblies.tsv", sep="\t", keep_default_na=False)
rank = pd.read_csv(RES / "bat_rank.tsv", sep="\t")
calls = pd.read_csv(RES / "slot_calls.tsv", sep="\t", keep_default_na=False)
tbn = pd.read_csv(RES / "slot_tblastn.tsv", sep="\t", keep_default_na=False).set_index("genome")
best = pd.read_csv(RES / "miniprot_best_hits.tsv", sep="\t")
hq = t[t.hq == 1]
LOST = ["L", "UL"]

C_I, C_UL, C_L, C_O = PAL["blue"], PAL["magenta_light"], PAL["magenta"], PAL["mid2"]
H = 136
fig = new_figure(height_mm=H)

# ---------------- A: genome-wide ranking of bat-specific loss
ax = mm_axes(fig, 12, 88, 38, 36)
style_axes(ax)
ax.scatter(100 * rank.other_lost_share, 100 * rank.bat_lost_share, s=1.2, color=PAL["mid"], lw=0, alpha=0.5,
           rasterized=True)
ax.plot([0, 100], [0, 100], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
r = rank[rank.gene == "ENSG00000196711"].iloc[0]
ax.scatter([100 * r.other_lost_share], [100 * r.bat_lost_share], s=14, color=C_L, lw=0.4, ec=INK, zorder=3)
ax.annotate(gene("ALKAL1"), (100 * r.other_lost_share, 100 * r.bat_lost_share), xytext=(14, -12),
            textcoords="offset points", fontsize=6, arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
ax.set_xlim(-2, 100)
ax.set_ylim(-2, 104)
ax.set_xticks([0, 50, 100])
ax.set_yticks([0, 50, 100])
ax.set_xlabel("Other placental species lost (%)")
ax.set_ylabel("Bat species lost (%)")
ax.text(98, 2, f"{N['rank_genes']:,} genes", ha="right", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-10, dy_mm=8)

# ---------------- B: TOGA calls in the 34 high-quality bats
bats = hq[hq.bat == 1]
genes_b = ["ALKAL1", "ALKAL2", "ALK", "LTK", "ST18", "RB1CC1"]
cat = {"I": "intact", "PI": "intact", "UL": "uncertain loss", "L": "lost"}
cols = [("intact", C_I), ("uncertain loss", C_UL), ("lost", C_L), ("missing", C_O)]
ax = mm_axes(fig, 72, 88, 32, 36)
style_axes(ax)
for i, g in enumerate(genes_b):
    c = bats[g].map(lambda s: cat.get(s, "missing"))
    left = 0
    for name, col in cols:
        v = int((c == name).sum())
        ax.barh(i, v, left=left, color=col, height=0.68, lw=0)
        left += v
ax.set_yticks(range(len(genes_b)))
ax.set_yticklabels([gene(g) for g in genes_b])
ax.invert_yaxis()
ax.set_xlim(0, len(bats))
ax.set_xticks([0, 17, 34])
ax.set_xlabel(f"Bat species (n = {len(bats)})")
ax.legend(handles=[Patch(fc=col, lw=0, label=name) for name, col in cols], loc="lower left",
          bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=0.8, handlelength=0.8, fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-16, dy_mm=8)

# ---------------- C: LTK and ALKAL1 losses by order
orders = [("Chiroptera", "Bats"), ("Carnivora", "Carnivores"), ("Ruminantia", "Ruminants"),
          ("Whippomorpha", "Whales and hippos"), ("Tylopoda", "Camelids"), ("Perissodactyla", "Odd-toed ungulates"),
          ("Rodentia", "Rodents"), ("Primates", "Primates")]
ax = mm_axes(fig, 140, 88, 28, 36)
style_axes(ax)
for i, (o, lab) in enumerate(orders):
    v = N["hq_by_order"][o]
    ax.barh(i - 0.19, 100 * v["LTK_lost"] / v["n"], color=PAL["ink2"], height=0.36, lw=0)
    ax.barh(i + 0.19, 100 * v["ALKAL1_lost"] / v["n"], color=C_L, height=0.36, lw=0)
    ax.text(103, i, f"{v['n']}", va="center", ha="left", fontsize=6)
ax.text(103, -1, "n", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(orders)))
ax.set_yticklabels([lab for _, lab in orders])
ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_xlabel("Species lost (%)")
ax.legend(handles=[Patch(fc=PAL["ink2"], lw=0, label=gene("LTK")), Patch(fc=C_L, lw=0, label=gene("ALKAL1"))],
          loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, handlelength=0.8, fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-30, dy_mm=8)

# ---------------- D: raw genomes, what the ALKAL1 slot between ST18 and RB1CC1 holds
EXONS = [(int(r.first_residue), int(r.last_residue))   # human ALKAL1 coding exons, from 04_tblastn.py
         for r in pd.read_csv(RES / "alkal1_exons.tsv", sep="\t").sort_values("exon").itertuples()]
PLEN = EXONS[-1][1]                    # protein length (129 residues)
s = calls.copy()
nrow = len(s)
X0, W = 66, 58                        # protein track, mm from the left edge
ax = mm_axes(fig, X0, 12, W, 62)
ax.set_xlim(0.5, PLEN + 0.5)
ax.set_ylim(nrow + 0.9, -1.5)
ax.axis("off")
tr = blended_transform_factory(fig.transFigure, ax.transData)
FW = 171.9


def col(x_mm, y, txt, **kw):
    ax.text(x_mm / FW, y, txt, transform=tr, va="center", fontsize=6, **kw)


mp_in = N["raw_miniprot_in_slot"]
ax.plot([96, 96], [-0.6, nrow - 0.1], color=PAL["ink2"], lw=0.4, ls=(0, (1.5, 1.5)), zorder=0)
for i, (_, x) in enumerate(s.iterrows()):
    name = x.genome.replace("_", " ").replace("Canis lupus familiaris", "Canis familiaris")
    col(3, i, x.family, ha="left")
    col(X0 - 2, i, f"$\\it{{{name.replace(' ', '~')}}}$", ha="right")
    stops = []
    if x.genome in tbn.index:
        stops = [int(v) for v in str(tbn.loc[x.genome, "stops_at_residue"]).split(",") if v]
    if x.final == "not evaluable":
        why = "gap in the slot" if "gap" in x.note else "flanks on two contigs"
        ax.plot([1, PLEN], [i, i], color=PAL["light"], lw=0.6, zorder=0)
        ax.text(65, i, why, ha="center", va="center", fontsize=6, bbox=dict(fc="white", ec="none", pad=0.3))
        note = "not evaluable"
    else:
        ax.plot([1, PLEN], [i, i], color=PAL["mid"], lw=0.4, zorder=0)
        full = x.final == "intact" or (x.genome in mp_in and mp_in[x.genome]["coverage_pct"] >= 90)
        ex = tbn.loc[x.genome, "exons_hit"] if x.genome in tbn.index else ""
        found = {1, 2, 3, 4} if full else {int(e) for e in str(ex).split(",") if e}
        for k, (a, b) in enumerate(EXONS, start=1):
            fc = (C_I if x.final == "intact" else PAL["mauve"]) if k in found else "white"
            ax.add_patch(Rectangle((a - 0.5, i - 0.32), b - a + 1, 0.64, fc=fc,
                                   ec=INK if k in found else PAL["mid"], lw=0.3, zorder=2))
        for p in stops:
            ax.plot([p], [i - 0.05], marker="v", ms=3.2, color=INK, mec="white", mew=0.3, zorder=4)
        if x.final == "none":
            note = f"no {gene('ALKAL1')} sequence"
        elif x.final == "intact":
            note = f"intact, {N['raw_control_alkal1_identity_pct'][x.genome]:.0f}% identity"
        elif x.genome in mp_in:
            m = mp_in[x.genome]
            parts = [f"{m['frameshifts']} frameshift"] * bool(m["frameshifts"]) + [f"{m['stops']} stop"] * bool(m["stops"])
            note = ", ".join(parts) + f", {m['identity_pct']:.0f}% identity"
        else:
            note = "fragments, stop at codon 96" if 96 in stops else "fragments with stop" if stops else "fragments"
    col(X0 + W + 2, i, note, ha="left")
    b2 = best[(best["genome"] == x.genome) & (best["query"] == "ALKL2")]
    ok2 = len(b2) and float(b2.coverage.iloc[0]) >= 0.9 and int(b2.frameshifts.iloc[0]) == 0 and int(b2.stops.iloc[0]) == 0
    ax.plot([163 / FW], [i], marker="o", ms=3, mfc=PAL["blue"] if ok2 else "white", mec=INK, mew=0.4, transform=tr,
            clip_on=False)
ax.plot([3 / FW, 166 / FW], [2.5, 2.5], color=PAL["mid"], lw=0.4, transform=tr, clip_on=False)
for k, (a, b) in enumerate(EXONS, start=1):
    ax.text((a + b) / 2, -1.2, f"exon {k}", ha="center", va="center", fontsize=6)
ax.text(96, nrow + 0.1, "codon 96", ha="center", va="top", fontsize=6)
col(3, -1.2, "Family", ha="left")
col(X0 + W + 2, -1.2, "In the slot", ha="left")
col(163, -1.2, f"{gene('ALKAL2')} intact", ha="center")
fig.legend(handles=[Patch(fc=C_I, ec=INK, lw=0.3, label="exon found, intact gene"),
                    Patch(fc=PAL["mauve"], ec=INK, lw=0.3, label="exon found, broken gene"),
                    Patch(fc="white", ec=PAL["mid"], lw=0.3, label="exon not found"),
                    Line2D([], [], marker="v", ls="none", ms=3, color=INK, label="stop codon")],
           loc="lower left", bbox_to_anchor=(X0 / FW, 0.005), ncol=4, fontsize=6, handlelength=1.0, columnspacing=1.2)
panel_letter(fig, ax, "D", dx_mm=-(X0 - 2), dy_mm=4)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
print("fig1 written")
