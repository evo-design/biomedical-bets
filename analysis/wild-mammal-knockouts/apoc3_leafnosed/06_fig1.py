"""Figure 1: the APOC3 codon homologous to human Arg19 in leaf-nosed bats. (A) how canonical splicing builds codon 19
from the last base of coding exon 1 and the first two bases of exon 2; (B) the codon and its splice sites read from 13
genome assemblies, with the APOA1 control; (C) TOGA calls for APOC3 and APOA1 in leaf-nosed and mormoopid bats and the
assemblies with a codon-19 stop."""
import csv
import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle, Arc  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
STOPC, ARGC, GRAY = PAL["magenta"], PAL["blue_light"], PAL["light"]
CALL_COL = {"L": PAL["magenta"], "UL": PAL["magenta_light"], "I": PAL["blue_light"], "PI": PAL["blue_light"],
            "M": PAL["light"], "PM": PAL["light"]}


def ital(s):
    return gene(s.replace(" ", r"\ "))


def pill(ax, x, y, w, h, text, fc, fs=6):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.18",
                                fc=fc, ec="none", lw=0))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs)


fig = new_figure(height_mm=121)

# ---------------- A: schematic of the codon-19 junction ----------------
axA = mm_axes(fig, 0, 89, 171.9, 30)
axA.set_xlim(0, 171.9)
axA.set_ylim(0, 30)
axA.axis("off")


def last_four(group):
    """The last four residues of coding exon 1 (before the split codon 19), read from results/apoc3_reads.tsv."""
    tails = {r["exon1_aa"][-4:] for r in csv.DictReader(open(RES / "apoc3_reads.tsv"), delimiter="\t")
             if r["group"] == group and r["first_exon"] == "1"}
    if len(tails) != 1:
        raise SystemExit(f"{group}: exon-1 ends differ ({sorted(tails)}); panel A shows one")
    return "   ".join(tails.pop())


def junction(y, base, codon, label, colr, extra, tail):
    # exon 1 (end) box
    axA.add_patch(Rectangle((30, y - 2.2), 30, 4.4, fc=PAL["faint"], ec=INK, lw=0.5))
    axA.text(45, y, "…  " + tail, ha="center", va="center", fontsize=6)
    axA.add_patch(Rectangle((60, y - 2.2), 3.6, 4.4, fc=colr, ec=INK, lw=0.5))
    axA.text(61.8, y, base, ha="center", va="center", fontsize=6.5)
    # intron
    axA.plot([63.6, 98], [y, y], color=INK, lw=0.6)
    axA.text(66.5, y + 1.0, "gt", ha="center", va="bottom", fontsize=6)
    axA.text(95.0, y + 1.0, "ag", ha="center", va="bottom", fontsize=6)
    # exon 2 box
    axA.add_patch(Rectangle((98, y - 2.2), 26, 4.4, fc=PAL["faint"], ec=INK, lw=0.5))
    axA.add_patch(Rectangle((98, y - 2.2), 5.6, 4.4, fc=colr, ec=INK, lw=0.5))
    axA.text(100.8, y, "GA", ha="center", va="center", fontsize=6.5)
    axA.text(113.8, y, "…", ha="center", va="center", fontsize=6)
    axA.text(28, y, label, ha="right", va="center", fontsize=6.5)
    axA.text(128, y, codon, ha="left", va="center", fontsize=6.5)
    if extra:
        axA.add_patch(Arc((84.0, y - 2.2), 28, 6.0, theta1=180, theta2=360, color=PAL["ink2"], lw=0.6, ls=(0, (2, 1.5))))
        axA.plot([70.0, 70.0], [y, y - 2.2], color=PAL["ink2"], lw=0.6, ls=(0, (2, 1.5)))
        axA.text(84.0, y - 5.6, "in-frame gt 33 nt into the intron", ha="center", va="top", fontsize=5.8)
        axA.text(128, y - 4.6, "If that donor is used: 11 extra codons and\na new junction codon, with no stop",
                 ha="left", va="center", fontsize=5.8, linespacing=1.05)


junction(22.5, "C", "C + GA = CGA, arginine (human Arg19)", "Other bats", ARGC, False, last_four("outgroup"))
junction(10.0, "T", "T + GA = TGA, stop", "Leaf-nosed bats", STOPC, True, last_four("leaf-nosed"))
axA.text(47, 27.5, "Coding exon 1 (end)", ha="center", va="bottom", fontsize=6)
axA.text(111, 27.5, "Coding exon 2", ha="center", va="bottom", fontsize=6)
fig.text(0.0, 120 / 121, "A", fontsize=9, fontweight="bold", color=INK, ha="left", va="top")

# ---------------- B: codon 19 read from 13 assemblies ----------------
reads = list(csv.DictReader(open(RES / "apoc3_reads.tsv"), delimiter="\t"))
apoa1 = {r["label"]: r for r in csv.DictReader(open(RES / "apoa1.tsv"), delimiter="\t")}
SUB = {"Phyllostomus_hastatus": "Phyllostominae", "Phyllostomus_discolor": "Phyllostominae",
       "Trachops_cirrhosus": "Phyllostominae", "Desmodus_rotundus": "Desmodontinae",
       "Glossophaga_mutica": "Glossophaginae", "Artibeus_lituratus": "Stenodermatinae",
       "Artibeus_jamaicensis": "Stenodermatinae", "Sturnira_hondurensis": "Stenodermatinae",
       "Mormoops_megalophylla": "Mormoopidae", "Pteronotus_mesoamericanus": "Mormoopidae",
       "Myotis_yumanensis": "Vespertilionidae", "Eptesicus_fuscus": "Vespertilionidae",
       "Rousettus_aegyptiacus_Raegyp2": "Pteropodidae"}
axB = mm_axes(fig, 0, 2, 108, 84)
axB.set_xlim(0, 108)
axB.set_ylim(12, 96)
axB.axis("off")
cx = {"base": 55, "donor": 65, "codon": 76.5, "p33": 89, "apoa1": 101.5}
hy = 90.5
for k, t in [("base", "Exon-1\nbase"), ("donor", "Donor"), ("codon", "Codon 19\nspliced"), ("p33", "GT at\n+33 nt"),
             ("apoa1", ital("APOA1"))]:
    axB.text(cx[k], hy, t, ha="center", va="center", fontsize=5.8, linespacing=1.05)
axB.plot([2, 108], [hy - 3.4, hy - 3.4], color=PAL["mid"], lw=0.4)
y = hy - 7.0
rh = 4.6
for grp, title in [("leaf-nosed", "Leaf-nosed bats"), ("outgroup", "Other bats")]:
    axB.text(2, y, title, ha="left", va="center", fontsize=6.5)
    y -= rh
    for r in [r for r in reads if r["group"] == grp]:
        lab = r["label"]
        name = " ".join(lab.split("_")[:2])
        axB.text(4, y, ital(name), ha="left", va="center", fontsize=6.2)
        axB.text(33.5, y, SUB[lab], ha="left", va="center", fontsize=5.6, color=INK)
        if r["first_exon"] == "1":
            axB.text(cx["base"], y, r["split_base"], ha="center", va="center", fontsize=6.2)
            axB.text(cx["donor"], y, r["donor"], ha="center", va="center", fontsize=6.2)
            pill(axB, cx["codon"], y, 8.5, 3.3, r["spliced_codon"], STOPC if r["spliced_codon"] == "TGA" else ARGC)
            axB.text(cx["p33"], y, "yes" if r["plus33_donor"] == "GT" else "no", ha="center", va="center", fontsize=6.2)
        else:
            txt = "first exon not found" + ("; stop at Trp85" if N["trp85"].get(lab) == "*" else "")
            pill(axB, (cx["base"] + cx["p33"]) / 2, y, cx["p33"] - cx["base"] + 8, 3.3, txt, GRAY, fs=5.8)
        a = apoa1[lab]
        axB.text(cx["apoa1"], y, "intact" if a["intact"] == "1" else "broken", ha="center", va="center", fontsize=6.2)
        y -= rh
    y -= 1.0
panel_letter(fig, axB, "B", dx_mm=0, dy_mm=1)

# ---------------- C: TOGA calls in leaf-nosed and mormoopid bats ----------------
calls = [r for r in csv.DictReader(open(RES / "toga_calls.tsv"), delimiter="\t")
         if r["family"] in ("Phyllostomidae", "Mormoopidae")]
c19 = {r["species"] for r in csv.DictReader(open(RES / "codon19.tsv"), delimiter="\t")}
SUBORDER = ["Phyllostominae", "Glossophaginae", "Carolliinae", "Stenodermatinae", ""]
calls.sort(key=lambda r: (r["family"] != "Phyllostomidae", SUBORDER.index(r["subfamily"]), r["species"], r["dir"]))
axC = mm_axes(fig, 112, 2, 59.9, 84)
axC.set_xlim(0, 59.9)
axC.set_ylim(12, 96)
axC.axis("off")
ccx = {"APOC3": 36, "stop": 46, "APOA1": 55}
axC.text(1, hy, "TOGA assembly", ha="left", va="center", fontsize=6.2)
axC.text(ccx["APOC3"], hy, ital("APOC3"), ha="center", va="center", fontsize=5.8)
axC.text(ccx["stop"], hy, "Codon-19\nstop", ha="center", va="center", fontsize=5.8, linespacing=1.05)
axC.text(ccx["APOA1"], hy, ital("APOA1"), ha="center", va="center", fontsize=5.8)
axC.plot([1, 59.9], [hy - 3.4, hy - 3.4], color=PAL["mid"], lw=0.4)
y = hy - 7.0
rh = 4.15
prev = None
n_sp = {}
for r in calls:
    n_sp[r["species"]] = n_sp.get(r["species"], 0) + 1
for r in calls:
    fam = "Leaf-nosed bats" if r["family"] == "Phyllostomidae" else "Mormoopid bats"
    if fam != prev:
        axC.text(1, y, fam, ha="left", va="center", fontsize=6.5)
        y -= rh
        prev = fam
    if n_sp[r["species"]] > 1:  # several assemblies of one species: abbreviate the genus and name the assembly
        g, sp = r["species"].split(" ", 1)
        lab = gene(f"{g[0]}.\\,{sp}") + f" ({r['assembly']})"
    else:
        lab = ital(r["species"])
    axC.text(2.5, y, lab, ha="left", va="center", fontsize=6.0)
    pill(axC, ccx["APOC3"], y, 7.0, 3.0, r["APOC3"], CALL_COL[r["APOC3"]])
    pill(axC, ccx["APOA1"], y, 7.0, 3.0, r["APOA1"], CALL_COL[r["APOA1"]])
    if r["species"] in c19:
        axC.plot([ccx["stop"]], [y], marker="o", ms=3.6, color=STOPC, mec="none")
    else:
        axC.plot([ccx["stop"]], [y], marker="o", ms=3.6, mfc="white", mec=PAL["mid"], mew=0.5)
    y -= rh
panel_letter(fig, axC, "C", dx_mm=0, dy_mm=1)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
print("wrote", out)
