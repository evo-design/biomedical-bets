"""Figure 2: the human join is out of frame, the frame shift is shared with other Old World primates, and human
DMBT1 peptides end where the exon read without the tail ends."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.Seq import Seq
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import A, FIG, RES, SITE  # noqa: E402

N = json.loads((A / "numbers.json").read_text())
HUM, MOU, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]


SEQ = pd.read_csv(RES / "frame_sequences.tsv", sep="\t").set_index("tag").sequence   # written by 05_frame.py


def seq(tag):
    return SEQ[tag].upper()


fig = new_figure(height_mm=112)

# (A) codons across the join ------------------------------------------------------------------------------------
ax = mm_axes(fig, 4, 80, 164, 27)
ax.set_xlim(0, 164)
ax.set_ylim(0, 27)
ax.axis("off")
W = 6.2   # mm per codon


def row(y, label, exon, tail, don, col, n_tail):
    L = len(exon)
    n = (L - 1) // 3
    ph = (L - 1) % 3
    codons = [exon[1 + 3 * i:4 + 3 * i] for i in range(n)][-6:]
    x0 = 30
    ax.text(2, y + 0.4, label, ha="left", va="center", fontsize=7)
    for i, c in enumerate(codons):
        ax.add_patch(Rectangle((x0 + i * W, y - 2.2), W - 0.4, 4.4, fc=PAL["light"], ec="none"))
        ax.text(x0 + i * W + W / 2 - 0.2, y + 0.4, c, ha="center", va="center", fontsize=5.5)
        ax.text(x0 + i * W + W / 2 - 0.2, y - 4.2, str(Seq(c).translate()), ha="center", va="center", fontsize=6)
    xs = x0 + 6 * W
    # the codon split by the intron: exon part, then tail part (spliced) after a gap
    ex_part = exon[L - ph:]
    joined = (exon + tail)[1:]
    jcod = [joined[3 * (n + i):3 * (n + i) + 3] for i in range(n_tail)]
    prot = str(Seq("".join(jcod)).translate())
    ax.add_patch(Rectangle((xs, y - 2.2), W - 0.4, 4.4, fc=col, alpha=0.35, ec="none"))
    ax.text(xs + W / 2 - 0.2, y + 0.4, ex_part + "|" + jcod[0][ph:], ha="center", va="center", fontsize=5.5)
    ax.text(xs + W / 2 - 0.2, y - 4.2, prot[0], ha="center", va="center", fontsize=6)
    for i in range(1, n_tail):
        xx = xs + i * W
        ax.add_patch(Rectangle((xx, y - 2.2), W - 0.4, 4.4, fc=col, alpha=0.35, ec="none"))
        ax.text(xx + W / 2 - 0.2, y + 0.4, jcod[i], ha="center", va="center", fontsize=5.5)
        aa = prot[i]
        ax.text(xx + W / 2 - 0.2, y - 4.2, "stop" if aa == "*" else aa, ha="center", va="center", fontsize=6)
    return xs + n_tail * W


xe = row(19, "Mouse", seq("m_exon"), seq("m_tail"), seq("m_don"), MOU, 8)
ax.text(xe + 1, 19 - 4.2, f"... {N['frame']['mouse']['join_aa']} residues, membrane helix", ha="left", va="center", fontsize=6)
xe = row(6, "Human", seq("h_exon"), seq("h_tail"), seq("h_don"), HUM, 6)
ax.text(xe + 1, 6 - 4.2, f"{N['frame']['human']['join_aa']} residues, then stop", ha="left", va="center", fontsize=6)
ax.text(30 + 3 * W, 25.8, "last coding exon", ha="center", va="center", fontsize=6)
ax.text(30 + 6 * W + 4 * W, 25.8, "membrane-tail exon (spliced)", ha="center", va="center", fontsize=6)
ax.text(2, 19 - 4.2, f"exon {N['frame']['mouse']['exon_len']} nt, phase {N['frame']['mouse']['phase']}", ha="left",
        va="center", fontsize=6)
ax.text(2, 6 - 4.2, f"exon {N['frame']['human']['exon_len']} nt, phase {N['frame']['human']['phase']}", ha="left",
        va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-2)

# (B, C) species ------------------------------------------------------------------------------------------------
sp = pd.read_csv(RES / "frame_species.tsv", sep="\t")
common = {"homo_sapiens": "Human", "pan_troglodytes": "Chimpanzee", "pongo_abelii": "Orangutan",
          "nomascus_leucogenys": "Gibbon", "macaca_mulatta": "Rhesus macaque", "macaca_fascicularis": "Crab-eating macaque",
          "papio_anubis": "Olive baboon", "chlorocebus_sabaeus": "Green monkey", "callithrix_jacchus": "Marmoset",
          "carlito_syrichta": "Tarsier", "microcebus_murinus": "Mouse lemur", "otolemur_garnettii": "Galago",
          "tupaia_belangeri": "Tree shrew", "mus_musculus": "Mouse", "rattus_norvegicus": "Rat",
          "marmota_marmota_marmota": "Marmot", "heterocephalus_glaber_female": "Naked mole-rat",
          "oryctolagus_cuniculus": "Rabbit", "sus_scrofa": "Pig", "bos_taurus": "Cow", "ovis_aries": "Sheep",
          "equus_caballus": "Horse", "canis_lupus_familiaris": "Dog", "felis_catus": "Cat",
          "loxodonta_africana": "Elephant"}
sp["name"] = sp.species.map(common)
assert sp.name.notna().all()
ny = len(sp)
axb = mm_axes(fig, 30, 9, 40, 62)
axc = mm_axes(fig, 76, 9, 28, 62)
for a in (axb, axc):
    style_axes(a)
    a.set_ylim(ny - 0.4, -0.6)
for i, r in sp.reset_index(drop=True).iterrows():
    if pd.isna(r.get("aa_after_join")):
        axb.plot([2], [i], "x", ms=3, color=GREY, mew=0.7)
        continue
    tm = r.aa_after_join >= 40 and r.maxKD19_after_join >= 1.6
    col = MOU if tm else (HUM if r.aa_after_join == 5 else GREY)
    axb.plot([0, r.aa_after_join], [i, i], color=col, lw=1.0)
    axb.plot([r.aa_after_join], [i], "o", ms=2.6, color=col)
    # open ring (tail exon in the mouse frame) drawn larger and first, so that a filled dot (sequence after the
    # join) with the same value shows inside the ring instead of being hidden by it
    if not np.isnan(r.maxKD19_tail_mouse_frame):
        axc.plot([r.maxKD19_tail_mouse_frame], [i], "o", ms=4.6, mfc="white", mec=col, mew=0.6, zorder=2)
    if not np.isnan(r.maxKD19_after_join):
        axc.plot([r.maxKD19_after_join], [i], "o", ms=2.0, color=col, mew=0, zorder=3)
axb.set_yticks(range(ny))
axb.set_yticklabels(sp.name, fontsize=6)
axb.set_xlim(0, 95)
axb.set_xlabel("Residues encoded after the join")
axc.set_yticks(range(ny))
axc.set_yticklabels([])
axc.set_xlim(-0.2, 3.4)
axc.axvline(1.6, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axc.set_xlabel("Maximum hydropathy")
panel_letter(fig, axb, "B", dx_mm=-26)
panel_letter(fig, axc, "C", dx_mm=-4)

# (D) human peptides at the C-terminus --------------------------------------------------------------------------
pep = pd.read_csv(RES / "peptides.tsv", sep="\t")
h = pep[(pep.acc == "Q9UGM3") & pep.within_last_60].sort_values(["end", "begin"]).reset_index(drop=True)
L = int(h.length.iloc[0])
axd = mm_axes(fig, 116, 9, 50, 62)
style_axes(axd)
for i, r in h.iterrows():
    col = HUM if r.ends_at_c_terminus else GREY
    axd.plot([r.begin - 0.5, r.end + 0.5], [i, i], color=col, lw=2.2, solid_capstyle="butt")
axd.axvline(L + 0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)))
axd.set_xlim(min(L - 60, int(h.begin.min()) - 2), L + 6)   # whole peptides, including those that start earlier
axd.set_ylim(len(h) - 0.3, -0.7)
axd.set_yticks([])
axd.spines["left"].set_visible(False)
axd.set_xticks([L - 60, L - 40, L - 20, L])
axd.set_xlabel("Human DMBT1 residue")
axd.text(L + 1.5, len(h) - 1, "C-terminus", rotation=90, ha="left", va="bottom", fontsize=6)
panel_letter(fig, axd, "D", dx_mm=-4)

audit_text(fig)
save(fig, str(FIG / "fig2"))
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
