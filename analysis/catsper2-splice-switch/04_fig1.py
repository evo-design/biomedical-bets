"""Figure 1: the common CATSPER2 'null' allele moves the exon 11 acceptor 6 nt downstream in frame, and GTEx samples
inferred to be homozygous splice exon 11 at the backup acceptor (reads results/ and numbers.json; the Ensembl reference
sequence comes from results/variant_facts.json)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import ALT_INTRON_START, FIG, HERE, MANE_INTRON_START, MIN_READS, RES, SITE

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import MM, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
fig = new_figure(height_mm=106)

# A: the exon 11 acceptor region in transcript orientation (minus strand), reference and A alleles
seq = json.load(open(RES / "variant_facts.json"))["region_seq_minus_43632970_43632900"]
idx = lambda pos: 43632970 - pos  # noqa: E731
lo, hi = idx(MANE_INTRON_START + 14), idx(ALT_INTRON_START - 13)      # window: 14 intronic nt to 13 exonic nt
mane_i, alt_i = idx(MANE_INTRON_START - 1), idx(ALT_INTRON_START - 1)  # first exon base for each acceptor
var_i = idx(MANE_INTRON_START + 1)                                     # the -2 position (A of the MANE AG)
ax = mm_axes(fig, 44, 78, 100, 20)
ax.set_xlim(lo - 0.8, hi + 0.8)
ax.set_ylim(0, 4)
ax.axis("off")
rows = [(3.0, "Reference (c.1179-2A)", seq), (1.2, "Common variant (c.1179-2T)", seq[:var_i] + "T" + seq[var_i + 1:])]
for y, lab, s in rows:
    exon_start = mane_i if s[var_i] == "A" else alt_i
    for i in range(lo, hi + 1):
        ch = s[i] if i >= exon_start else s[i].lower()
        ax.text(i, y, ch, ha="center", va="center", fontsize=6.5)
    ax.add_patch(Rectangle((exon_start - 0.5, y - 0.45), hi - exon_start + 1.0, 0.9, facecolor=PAL["blue_light"],
                           edgecolor="none", zorder=0))
    ag = exon_start - 2
    ax.add_patch(Rectangle((ag - 0.5, y - 0.45), 2, 0.9, facecolor="none", edgecolor=PAL["ink"], lw=0.6))
    ax.text(lo - 1.6, y, lab, ha="right", va="center", fontsize=6)
ax.add_patch(Rectangle((var_i - 0.5, 1.2 - 0.45), 1, 0.9, facecolor=PAL["magenta_light"], edgecolor="none", zorder=0))
ax.text(mane_i + 0.5 - 1, 3.0 + 0.75, "acceptor used (AG)", ha="center", va="bottom", fontsize=5.5)
ax.text(alt_i - 1, 1.2 - 0.75, "backup acceptor, 6 nt downstream", ha="center", va="top", fontsize=5.5)
ax.text(hi + 1.2, 3.0, "exon 11", va="center", fontsize=5.5)
ax.text(hi + 1.2, 1.2, "exon 11, 2 codons\nshorter, in frame", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-40, dy_mm=1.5)

# A, lower row: where the two lost residues sit in the protein (UniProt Q96P56 topology)
P = N["protein"]
top = pd.read_csv(RES / "uniprot_topology.tsv", sep="\t")
ax = mm_axes(fig, 44, 60, 100, 12)
ax.set_xlim(-8, P["mane_len"] + 8)
ax.set_ylim(0, 3)
ax.axis("off")
ax.plot([1, P["mane_len"]], [1.4, 1.4], color=PAL["ink"], lw=1.2, solid_capstyle="butt")
for r in top.itertuples():
    if r.type in ("Transmembrane", "Intramembrane"):
        col = PAL["blue"] if r.type == "Transmembrane" else PAL["blue_light"]
        ax.add_patch(Rectangle((r.start - 0.5, 1.0), r.end - r.start + 1, 0.8, facecolor=col, edgecolor="none"))
    if r.type == "Region":
        ax.plot([r.start, r.end], [0.75, 0.75], color=PAL["mid"], lw=0.8)
        ax.text((r.start + r.end) / 2, 0.6, "disordered", ha="center", va="top", fontsize=5)
seg = top[top.type.isin(["Transmembrane", "Intramembrane"])]
ax.text((seg.start.min() + seg.end.max()) / 2, 2.0, "six membrane segments and pore", ha="center", va="bottom",
        fontsize=5.5)
x = (P["lost_first"] + P["lost_last"]) / 2
ax.plot([x, x], [1.0, 2.0], color=PAL["magenta"], lw=1.0)
ax.text(x, 2.1, f"Ser{P['lost_first']} and Ser{P['lost_last']}, removed", ha="center", va="bottom", fontsize=5.5)
ax.text(-14, 1.4, f"CATSPER2 protein ({P['mane_len']} residues)", ha="right", va="center", fontsize=6)
ax.text(1, 0.6, "1", ha="center", va="top", fontsize=5)
ax.text(P["mane_len"], 0.6, f"{P['mane_len']}", ha="center", va="top", fontsize=5)

# B: frequency of the A allele by gnomAD ancestry group (exomes and genomes combined)
anc = pd.read_csv(RES / "gnomad_by_ancestry.tsv", sep="\t")
anc = anc[anc.set == "joint"].sort_values("af", ascending=False)
ax = mm_axes(fig, 32, 11, 28, 38)
style_axes(ax)
for i, r in enumerate(anc.itertuples()):
    ax.barh(len(anc) - i, 100 * r.af, color=PAL["magenta"] if r.group == "afr" else PAL["mid"], height=0.7)
ax.set_yticks(range(len(anc), 0, -1))
ax.set_yticklabels(anc.name, fontsize=5.5)
ax.set_xlim(0, 100)
ax.set_xlabel("Variant allele frequency (%)")
panel_letter(fig, ax, "B", dx_mm=-26, dy_mm=3)

# C: per-sample share of exon 11 junction reads at the backup acceptor, GTEx samples with >= MIN_READS reads
s = pd.read_csv(RES / "junction_samples.tsv", sep="\t")
c = s[s.total >= MIN_READS]
ax = mm_axes(fig, 80, 11, 34, 38)
style_axes(ax)
ax.hist(100 * c.alt_share, bins=np.linspace(0, 100, 21), color=PAL["blue"], edgecolor="white", lw=0.3)
ax.set_xlim(0, 100)
ax.set_xlabel("Backup-acceptor share of reads (%)")
ax.set_ylabel("GTEx samples")
ax.text(50, ax.get_ylim()[1] * 0.97, f"{len(c):,} samples with ≥{MIN_READS} reads", ha="center", va="top", fontsize=5)
panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=3)

# D: testis donors, junction reads by inferred genotype class
t = pd.read_csv(RES / "junction_testis_donors.tsv", sep="\t")
t = t[t.total >= MIN_READS]
order = [("MANE only", "Reference\nacceptor only"), ("mixed", "Both"), ("alternative only", "Backup\nacceptor only")]
ax = mm_axes(fig, 132, 11, 34, 38)
style_axes(ax)
rng = np.random.default_rng(1)
for i, (k, lab) in enumerate(order):
    v = t[t["class"] == k].total
    ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), v, s=2, color=PAL["magenta"] if k == "alternative only"
               else PAL["mid"], lw=0, alpha=0.8)
    ax.plot([i - 0.3, i + 0.3], [v.median()] * 2, color=PAL["ink"], lw=0.9)
    ax.text(i, 1300, f"n = {len(v)}", ha="center", va="bottom", fontsize=5)
ax.set_yscale("log")
ax.set_ylim(8, 2500)
ax.set_yticks([10, 100, 1000])
ax.set_yticklabels(["10", "100", "1,000"])
ax.minorticks_off()
ax.set_xticks(range(3))
ax.set_xticklabels([o[1] for o in order], fontsize=5.5)
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Exon 11 junction reads (testis)")
panel_letter(fig, ax, "D", dx_mm=-12, dy_mm=3)

FIG.mkdir(exist_ok=True)
audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1")
