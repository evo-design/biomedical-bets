"""Figure 1: the Ubd locus and FAT10 reading frame in six spiny mice, five gerbils, and four murines; the Gabbr1
neighborhood; and TOGA UBD calls across Muroidea and mammals.

Inputs : results/locus_hsps.tsv, results/locus_summary.tsv, results/remnant_lesions.tsv, results/genome_status.tsv,
         results/toga_species.tsv, results/ubd_structure.json, numbers.json
Outputs: figures/fig1.{pdf,png}
"""
import json
import shutil
import sys

import pandas as pd
from matplotlib.patches import Rectangle

from common import FIG, HERE, REGION_END, REGION_START, RES, assemblies, ubd_structure_saved

sys.path.insert(0, str(HERE.parents[2] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
ASM = assemblies()
hsp = pd.read_csv(RES / "locus_hsps.tsv", sep="\t")
loc = pd.read_csv(RES / "locus_summary.tsv", sep="\t").set_index("genome")
les = pd.read_csv(RES / "remnant_lesions.tsv", sep="\t")
gst = pd.read_csv(RES / "genome_status.tsv", sep="\t").set_index("genome")
tsp = pd.read_csv(RES / "toga_species.tsv", sep="\t")
ST = ubd_structure_saved()
(E1S, E1E), (E2S, E2E) = ST["exons"]
AA = ST["aa"]
CDS1 = (E1E - ST["cds_start"] + 1) // 3   # codons in exon 1
COL_DEL = PAL["magenta_light"]
COL_ALN = PAL["mid"]
COL_FS = PAL["red"]


def short(sp):
    g, s = sp.split()
    return f"{g[0]}. {s}"


def kb(x):
    return (x - REGION_START) / 1000


fig = new_figure(122)
rows = [a["label"] for a in ASM]
n = len(rows)
gap_after = {"Aco_percivali": 0.6, "Pachyuromys_duprasi": 0.6}
ypos, y = {}, 0.0
for r in rows:
    ypos[r] = y
    y += 1 + gap_after.get(r, 0)
ymax = y - 1

# ---- A: nucleotide map of the Ubd region ----
axA = mm_axes(fig, 27, 50, 69, 64)
style_axes(axA)
d0, d1 = kb(N["deletion_mouse_start"]), kb(N["deletion_mouse_end"])
axA.add_patch(Rectangle((d0, -0.9), d1 - d0, ymax + 1.8, color=COL_DEL, lw=0, zorder=0))
for r in rows:
    yy = ypos[r]
    axA.plot([0, kb(REGION_END)], [yy, yy], color=PAL["light"], lw=0.5, zorder=1)
    for h in hsp[hsp["genome"] == r].itertuples():
        axA.add_patch(Rectangle((kb(h.mouse_start), yy - 0.28), kb(h.mouse_end) - kb(h.mouse_start), 0.56,
                                color=COL_ALN, lw=0, zorder=2))
# mouse gene model above the rows
gy = -1.9
axA.plot([kb(E1S), kb(E2E)], [gy, gy], color=INK, lw=0.6)
axA.add_patch(Rectangle((kb(E1S), gy - 0.25), kb(E1E) - kb(E1S), 0.5, color=PAL["blue_light"], lw=0))
axA.add_patch(Rectangle((kb(ST["cds_start"]), gy - 0.45), kb(E1E) - kb(ST["cds_start"]), 0.9, color=PAL["blue"], lw=0))
axA.add_patch(Rectangle((kb(E2S), gy - 0.45), kb(ST["cds_end"]) - kb(E2S), 0.9, color=PAL["blue"], lw=0))
axA.add_patch(Rectangle((kb(ST["cds_end"]), gy - 0.25), kb(E2E) - kb(ST["cds_end"]), 0.5, color=PAL["blue_light"], lw=0))
axA.text(kb(E1S) - 0.05, gy, "Mouse " + gene("Ubd"), ha="right", va="center", fontsize=6)
axA.text((kb(E1S) + kb(E1E)) / 2, gy - 0.75, "exon 1", ha="center", va="bottom", fontsize=5.5)
axA.text((kb(E2S) + kb(E2E)) / 2, gy - 0.75, "exon 2", ha="center", va="bottom", fontsize=5.5)
axA.set_xlim(0, kb(REGION_END))
axA.set_ylim(ymax + 0.8, gy - 1.1)
axA.set_yticks([ypos[r] for r in rows])
axA.set_yticklabels([short(a["species"]) for a in ASM])
for t in axA.get_yticklabels():
    t.set_fontstyle("italic")
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.set_xlabel("Mouse " + gene("Ubd") + " region (kb, GRCm39 chr17 from 37,503,500)")
for lab, first, last in [("Spiny mice", "Aco_russatus", "Aco_percivali"),
                         ("Gerbils", "Meriones_unguiculatus", "Pachyuromys_duprasi"),
                         ("Murines", "Mus_musculus", "Arvicanthis_niloticus")]:
    y0, y1 = ypos[first], ypos[last]
    axA.annotate("", xy=(-0.255, y0 - 0.3), xytext=(-0.255, y1 + 0.3), xycoords=("axes fraction", "data"),
                 arrowprops=dict(arrowstyle="-", color=INK, lw=0.5))
    axA.text(-0.29, (y0 + y1) / 2, lab, rotation=90, ha="center", va="center", transform=axA.get_yaxis_transform())
panel_letter(fig, axA, "A", dx_mm=-26)

# ---- B: FAT10 reading frame ----
axB = mm_axes(fig, 100, 50, 42, 64)
style_axes(axB)
axB.spines["left"].set_visible(False)
for r in rows:
    yy = ypos[r]
    L = loc.loc[r]
    axB.plot([1, AA], [yy, yy], color=PAL["light"], lw=0.5, zorder=1)
    # exon-1 codons are present in every genome (the exon aligns in each)
    axB.add_patch(Rectangle((0.5, yy - 0.28), CDS1, 0.56, color=COL_ALN, lw=0, zorder=2))
    if pd.isna(L["cds2_aln_qstart"]):
        axB.text(CDS1 + 6, yy, "exon-2 coding sequence deleted", va="center", ha="left", fontsize=5.5)
        continue
    c0 = CDS1 + (int(L["cds2_aln_qstart"]) - 1) // 3 + 1
    c1 = CDS1 + int(L["cds2_aln_qend"]) // 3
    gaps = les[(les["genome"] == r) & (les["kind"] == "deletion") & (les["effect"] == "in-frame")]
    segs, cur = [], c0
    for g in gaps.sort_values("codon").itertuples():
        segs.append((cur, g.codon))
        cur = g.codon + g.length // 3
    segs.append((cur, c1 + 1))
    for s0, s1 in segs:
        axB.add_patch(Rectangle((s0 - 0.5, yy - 0.28), s1 - s0, 0.56, color=COL_ALN, lw=0, zorder=2))
    for g in les[(les["genome"] == r) & (les["effect"] == "frameshift")].itertuples():
        axB.plot([g.codon, g.codon], [yy - 0.42, yy + 0.42], color=COL_FS, lw=1.2, zorder=3)
    for g in les[(les["genome"] == r) & (les["kind"] == "stop")].itertuples():
        axB.plot([g.codon], [yy - 0.55], marker="v", ms=3.2, color=INK, lw=0, zorder=4)
    idn = gst.loc[r, "m_Ubd_mp_identity"]
    if pd.notna(idn):
        axB.text(AA + 3, yy, f"{100 * idn:.0f}%", va="center", ha="left", fontsize=5.5)
axB.text(AA + 3, -1.0, "Identity", va="center", ha="left", fontsize=5.5)
axB.set_xlim(0, AA + 1)
axB.set_ylim(ymax + 0.8, -1.9 - 1.1)
axB.set_yticks([])
axB.set_xticks([1, 50, 100, AA])
axB.set_xlabel("Mouse FAT10 codon")
panel_letter(fig, axB, "B", dx_mm=-3)

# ---- C: Gabbr1 neighborhood ----
axC = mm_axes(fig, 156, 50, 14, 64)
style_axes(axC)
axC.spines["left"].set_visible(False)
for r in rows:
    yy = ypos[r]
    g = gst.loc[r]
    if bool(g["gabbr1_same_sequence"]):
        axC.plot([g["gabbr1_ubd_distance"] / 1000], [yy], "o", ms=2.6, color=PAL["blue"], lw=0)
    elif isinstance(g["gabbr1_contig"], str) and g["gabbr1_contig"]:
        axC.plot([0], [yy], marker="x", ms=3, color=INK, lw=0, mew=0.6)
    else:
        axC.text(0, yy, "nr", ha="center", va="center", fontsize=5.5)
axC.set_xlim(-12, 135)
axC.set_xticks([0, 60, 120])
axC.set_ylim(ymax + 0.8, -1.9 - 1.1)
axC.set_yticks([])
axC.set_xlabel("Distance to\n" + gene("Gabbr1") + " (kb)")
panel_letter(fig, axC, "C", dx_mm=-3)


# ---- D: TOGA calls in Muroidea by subfamily ----
def cat(c):
    cs = c.split(",")
    if "L" in cs:
        return "L"
    if "UL" in cs:
        return "UL"
    if "I" in cs or "PI" in cs:
        return "I"
    return "M"


CATS = [("L", "Lost", PAL["red"]), ("UL", "Uncertain loss", PAL["peach"]), ("I", "Intact", PAL["sage_light"]),
        ("M", "Missing or partial", PAL["light"])]
mu = tsp[tsp["muroidea"]].copy()
mu["cat"] = mu["calls"].map(cat)
mu["subfamily"] = mu["subfamily"].fillna("other").replace("", "other")
cnt = mu.groupby(["subfamily", "cat"]).size().unstack(fill_value=0)
cnt["tot"] = cnt.sum(axis=1)
first = ["Deomyinae"]
order = first + [s for s in cnt.sort_values("tot", ascending=False).index if s not in first]
axD = mm_axes(fig, 27, 9, 52, 28)
style_axes(axD)
for i, s in enumerate(order):
    left = 0
    for c, _, col in CATS:
        v = int(cnt.loc[s, c]) if c in cnt.columns else 0
        if v:
            axD.barh(i, v, left=left, color=col, height=0.7, lw=0)
            left += v
axD.set_yticks(range(len(order)))
axD.set_yticklabels([s + (" (spiny mice)" if s == "Deomyinae" else "") for s in order], fontsize=5.5)
axD.invert_yaxis()
axD.tick_params(axis="y", length=0)
axD.set_xlabel("Muroid species (TOGA " + gene("UBD") + " call)")
axD.set_xlim(0, 20)
axD.set_xticks([0, 5, 10, 15])
present = [(c, lab, col) for c, lab, col in CATS if c in cnt.columns and cnt[c].sum() > 0]
axD.legend(handles=[Rectangle((0, 0), 1, 1, color=col, lw=0) for _, _, col in present],
           labels=[lab for _, lab, _ in present], loc="lower right", fontsize=5.5)
panel_letter(fig, axD, "D", dx_mm=-26)

# ---- E: species with UBD lost and an inactivating mutation, by mammalian group ----
og = tsp.groupby("order").agg(n=("species", "size"), lost=("lost_with_mutation", "sum")).reset_index()
og = og[og["n"] >= 5].sort_values(["lost", "n"], ascending=[True, True])
axE = mm_axes(fig, 110, 9, 44, 28)
style_axes(axE)
yy = range(len(og))
axE.barh(list(yy), og["n"], color=PAL["light"], height=0.7, lw=0)
axE.barh(list(yy), og["lost"], color=PAL["red"], height=0.7, lw=0)
for i, r in enumerate(og.itertuples()):
    axE.text(r.n + 2, i, f"{int(r.lost)} of {int(r.n)}", va="center", ha="left", fontsize=5.5)
axE.set_yticks(list(yy))
axE.set_yticklabels(og["order"], fontsize=5.5)
axE.tick_params(axis="y", length=0)
axE.set_xlim(0, og["n"].max() * 1.25)
axE.set_xlabel("Mammal species in TOGA")
axE.legend(handles=[Rectangle((0, 0), 1, 1, color=PAL["red"], lw=0), Rectangle((0, 0), 1, 1, color=PAL["light"], lw=0)],
           labels=["Lost, with an inactivating mutation", "Other calls"], loc="lower right", fontsize=5.5)
panel_letter(fig, axE, "E", dx_mm=-22)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
print("fig1 written")
