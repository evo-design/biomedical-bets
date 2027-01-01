"""Figure 1: ANGPTL3 loss in rousettine fruit bats. (A) TOGA calls and shared inactivating mutations in the 13 fruit bat
assemblies; (B) ANGPTL3 inside its host gene DOCK7 in five assemblies searched directly, with the best ANGPTL3 match in
each RefSeq annotation; (C) angiopoietin-like family members in three RefSeq annotations."""
import csv
import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
CALL_COL = {"L": PAL["magenta"], "UL": PAL["magenta_light"], "I": PAL["blue_light"], "PI": PAL["blue_light"],
            "M": PAL["light"], "PM": PAL["light"]}


def ital(s):
    return gene(s.replace(" ", r"\ "))


def pill(ax, x, y, w, h, text, fc):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.18",
                                fc=fc, ec="none", lw=0))
    ax.text(x, y, text, ha="center", va="center", fontsize=6)


fig = new_figure(height_mm=133)

# ---------------- A: TOGA calls and shared mutations in fruit bats ----------------
calls = [r for r in csv.DictReader(open(RES / "toga_calls.tsv"), delimiter="\t") if r["family"] == "Pteropodidae"]
les = [r for r in csv.DictReader(open(RES / "lesions.tsv"), delimiter="\t") if r["masked"] == "unmasked"]
rous = sorted([r for r in calls if r["subfamily"] == "Rousettinae"], key=lambda r: (r["genus"] != "Rousettus", r["species"]))
other = sorted([r for r in calls if r["subfamily"] != "Rousettinae"], key=lambda r: r["species"])


def mut_label(mut, change):
    if mut == "FS_DEL":
        return f"{abs(int(change))}-nt\ndeletion"
    if mut == "FS_INS":
        return f"{abs(int(change))}-nt\ninsertion"
    if mut == "STOP":
        return "Stop\n" + change.replace("->", ">")
    raise ValueError(f"no label for mutation type {mut}")


# columns: the mutations shared by at least three rousettine assemblies (results/shared_lesions.tsv), ANGPTL3 by codon
# and then ANGPTL8; the layout below has four ANGPTL3 columns and one ANGPTL8 column
shared = [r for r in csv.DictReader(open(RES / "shared_lesions.tsv"), delimiter="\t") if int(r["n_carriers"]) >= 3]
shared.sort(key=lambda r: (r["gene"] != "ANGPTL3", int(r["codon"])))
COLS = [(r["gene"], r["codon"], r["mut"], r["change"], mut_label(r["mut"], r["change"])) for r in shared]
if [c[0] for c in COLS] != ["ANGPTL3"] * 4 + ["ANGPTL8"]:
    raise RuntimeError(f"figure layout expects four shared ANGPTL3 mutations and one ANGPTL8 stop, got {COLS}")
carriers = {c: {r["dir"] for r in les if (r["gene"], r["codon"], r["mut"], r["change"]) == c[:4]} for c in COLS}

axA = mm_axes(fig, 0, 57, 171.9, 74)
axA.set_xlim(0, 171.9)
axA.set_ylim(57, 131)
axA.axis("off")
row_h = 3.55
y0 = 115.5
x_lab = 4.0
xcall = {"ANGPTL3": 62.0, "DOCK7": 76.0, "ANGPTL8": 90.0}
xles = [108.0, 122.0, 136.0, 150.0, 164.0]
hdr_y = 123.5
axA.text(x_lab, hdr_y - 1.5, "Fruit bat assembly (TOGA)", ha="left", va="center", fontsize=6.5)
for g, x in xcall.items():
    axA.text(x, hdr_y - 1.5, gene(g), ha="center", va="center", fontsize=6.5)
axA.text((xcall["ANGPTL3"] + xcall["ANGPTL8"]) / 2, hdr_y + 4.5, "Gene call", ha="center", va="center", fontsize=6.5)
axA.text((xles[0] + xles[3]) / 2, hdr_y + 4.5, gene("ANGPTL3") + " mutations", ha="center", va="center", fontsize=6.5)
axA.text(xles[4], hdr_y + 4.5, gene("ANGPTL8"), ha="center", va="center", fontsize=6.5)
for x, c in zip(xles, COLS):
    axA.text(x, hdr_y - 1.5, f"codon {c[1]}\n{c[4]}", ha="center", va="center", fontsize=5.6, linespacing=1.05)
axA.plot([xles[0] - 5, xles[3] + 5], [hdr_y + 2.6, hdr_y + 2.6], color=PAL["mid"], lw=0.4)
axA.plot([xcall["ANGPTL3"] - 5, xcall["ANGPTL8"] + 5], [hdr_y + 2.6, hdr_y + 2.6], color=PAL["mid"], lw=0.4)
axA.plot([x_lab, 171.9], [hdr_y - 5.2, hdr_y - 5.2], color=PAL["mid"], lw=0.4)
y = y0
for grp, rows in [("Rousettine bats", rous), ("Other fruit bats", other)]:
    axA.text(x_lab, y, grp, ha="left", va="center", fontsize=6.5)
    y -= row_h
    for r in rows:
        axA.text(x_lab + 3, y, ital(r["species"]), ha="left", va="center", fontsize=6.3)
        for g, x in xcall.items():
            pill(axA, x, y, 10, 2.9, r[g], CALL_COL[r[g]])
        for x, c in zip(xles, COLS):
            if r["dir"] in carriers[c]:
                axA.plot([x], [y], marker="o", ms=3.6, color=PAL["magenta"], mec="none")
            else:
                axA.plot([x], [y], marker="o", ms=3.6, mfc="white", mec=PAL["mid"], mew=0.5)
        y -= row_h
    y -= 0.6
fig.text(0.0, 131 / 133, "A", fontsize=9, fontweight="bold", color=INK, ha="left", va="top")

# ---------------- B: ANGPTL3 inside DOCK7 in five assemblies ----------------
LAB = {"Rousettus_aegyptiacus_Raegyp2": (ital("Rousettus aegyptiacus"), "Raegyp2.0", "Raegyp2.0"),
       "Rousettus_aegyptiacus_mRouAeg1": (ital("Rousettus aegyptiacus"), "mRouAeg1", "mRouAeg1"),
       "Rousettus_madagascariensis": (ital("Rousettus madagascariensis"), "", None),
       "Pteropus_alecto": (ital("Pteropus alecto"), "", "ASM32557v1"),
       "Eidolon_dupreanum": (ital("Eidolon dupreanum"), "", None)}
order = list(LAB)
loc = N["locus"]
HLEN = 460
axB = mm_axes(fig, 37, 10, 45, 40)
for i, k in enumerate(order):
    v = loc[k]
    yy = -i
    axB.plot([0, HLEN], [yy, yy], color=PAL["light"], lw=3.2, solid_capstyle="butt")
    a, b = v["ANGPTL3_h_first_res"], v["ANGPTL3_h_last_res"]
    col = PAL["blue"] if v["angptl3_call"] == "intact" else PAL["magenta"]
    axB.plot([a - 1, b], [yy, yy], color=col, lw=3.2, solid_capstyle="butt")
    fs, st = v["ANGPTL3_h_fs"], v["ANGPTL3_h_st"]
    note = "intact" if v["angptl3_call"] == "intact" else f"{fs} FS, {st} stops"
    axB.text(HLEN + 12, yy, note, ha="left", va="center", fontsize=6)
    name, asm, _ = LAB[k]
    axB.text(-12, yy, name + (f" ({asm})" if asm else ""), ha="right", va="center", fontsize=6)
a3_codons = [int(c[1]) for c in COLS if c[0] == "ANGPTL3"]
for c in a3_codons:
    axB.plot([c], [0.75], marker="v", ms=3.0, color=PAL["ink2"], mec="none", clip_on=False)
axB.text(round((min(a3_codons) + max(a3_codons)) / 2), 1.25, "TOGA mutations", ha="center", va="bottom", fontsize=5.6)
axB.set_xlim(0, HLEN)
axB.set_ylim(-len(order) + 0.5, 1.0)
axB.set_yticks([])
axB.set_xticks([1, 100, 200, 300, 400, 460])
axB.set_xticklabels(["1", "100", "200", "300", "400", "460"])
axB.spines["left"].set_visible(False)
axB.set_xlabel("Human ANGPTL3 residue aligned inside " + gene("DOCK7"))
# DOCK7 and BLAST columns
axT = mm_axes(fig, 95, 10, 18, 40)
axT.set_xlim(0, 1)
axT.set_ylim(-len(order) + 0.5, 1.0)
axT.axis("off")
axT.text(0.5, 1.25, gene("DOCK7") + " aligned\n(identity)", ha="center", va="bottom", fontsize=5.8, linespacing=1.05)
for i, k in enumerate(order):
    v = loc[k]
    axT.text(0.5, -i, f"{v['dock7_cov_pct']:.0f}% ({v['dock7_ident_pct']:.1f}%)", ha="center", va="center", fontsize=6)
axU = mm_axes(fig, 114, 10, 20, 40)
axU.set_xlim(0, 1)
axU.set_ylim(-len(order) + 0.5, 1.0)
axU.axis("off")
axU.text(0.5, 1.25, "Best RefSeq match\nto ANGPTL3", ha="center", va="bottom", fontsize=5.8, linespacing=1.05)
for i, k in enumerate(order):
    asm = LAB[k][2]
    if asm is None:
        axU.text(0.5, -i, "not annotated", ha="center", va="center", fontsize=6, color=INK)
        continue
    bl = N["blast"][asm]
    short = bl["product"].replace("angiopoietin-related protein ", "ANGPTL")
    axU.text(0.5, -i, f"{short} ({bl['pident']:.1f}%)", ha="center", va="center", fontsize=6)
panel_letter(fig, axB, "B", dx_mm=-37, dy_mm=7)

# ---------------- C: ANGPTL family members in RefSeq annotations ----------------
asms = ["Raegyp2.0", "mRouAeg1", "ASM32557v1"]
alab = [ital("R. aegyptiacus") + "\nRaegyp2.0", ital("R. aegyptiacus") + "\nmRouAeg1", ital("P. alecto")]
members = [f"ANGPTL{i}" for i in range(1, 9)]
axC = mm_axes(fig, 150, 26, 19, 17)
for i, a in enumerate(asms):
    for j, m in enumerate(members):
        n = N["refseq"][a][m]["n_models"]
        axC.plot([j], [-i], marker="s", ms=4.0, mfc=PAL["violet"] if n > 0 else "white",
                 mec=PAL["violet"] if n > 0 else PAL["mid"], mew=0.6)
axC.set_xlim(-0.6, len(members) - 0.4)
axC.set_ylim(-len(asms) + 0.4, 0.6)
axC.set_yticks([-i for i in range(len(asms))])
axC.set_yticklabels(alab, fontsize=5.8, linespacing=1.0)
axC.set_xticks(range(len(members)))
axC.set_xticklabels([str(i) for i in range(1, 9)], fontsize=6)
axC.xaxis.tick_top()
axC.tick_params(axis="both", length=0)
for s_ in ["left", "bottom", "top", "right"]:
    axC.spines[s_].set_visible(False)
axC.text((len(members) - 1) / 2, 1.55, "RefSeq models,\nANGPTL1 to 8", ha="center", va="bottom", fontsize=5.8,
         linespacing=1.05)
panel_letter(fig, axC, "C", dx_mm=-11, dy_mm=14)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
print("wrote", out)
