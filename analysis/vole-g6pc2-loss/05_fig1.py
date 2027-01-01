"""Figure 1: G6PC2 calls across mammals, the missing vole gene, and shared lesions in tenrecs and tamarins.

Reads results/*.tsv and numbers.json; writes figures/fig1.{pdf,png} and copies fig1.png to
site/assets/figures/vole-g6pc2-loss/.
"""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
QLEN = N["locus"]["g6pc2_length"]


def rd(name):
    return pd.read_csv(RES / name, sep="\t", keep_default_na=False)


def short(sp):
    g, s = sp.replace("_", " ").split(" ")[:2]
    return f"{g[0]}. {s}"


def it(text):
    """Italic species or genus name (spaces kept) in the figure's font."""
    return r"$\mathcal{" + text.replace(" ", r"\ ") + "}$"


fig = new_figure(height_mm=118)
CLS = [("L", "lost", PAL["magenta"]), ("UL", "uncertain loss", PAL["magenta_light"]),
       ("PI", "partly intact", PAL["blue_light"]), ("I", "intact", PAL["blue"])]

# ------------------------------------------------------------------ A: TOGA species calls by clade
S = rd("toga_species.tsv")
S = S[S.G6PC2.isin(["I", "PI", "UL", "L"])].copy()
S["genus"] = S.species.str.split("_").str[0]


def group(r):
    if r.subfamily == "Arvicolinae":
        return "voles (Arvicolinae)"
    if r.family == "Cricetidae":
        return "other cricetids"
    if r.genus == "Rattus":
        return "rats (" + it("Rattus") + ")"
    if r.family == "Muridae":
        return "other murids"
    if r.subfamily == "Tenrecinae":
        return "tenrecs (Tenrecinae)"
    if r.genus == "Leontopithecus":
        return "lion tamarins"
    if r.genus == "Saguinus":
        return it("Saguinus") + " tamarins"
    if r.family == "Cebidae":
        return "other cebids"
    return "all other mammals"


S["grp"] = S.apply(group, axis=1)
order = ["voles (Arvicolinae)", "other cricetids", "rats (" + it("Rattus") + ")", "other murids",
         "tenrecs (Tenrecinae)", "lion tamarins", it("Saguinus") + " tamarins", "other cebids", "all other mammals"]
ax = mm_axes(fig, 33, 66, 44, 44)
style_axes(ax)
for i, gname in enumerate(order):
    sub = S[S.grp == gname]
    n = len(sub)
    left = 0.0
    for c, _lab, col in CLS:
        k = (sub.G6PC2 == c).sum()
        if k:
            ax.barh(i, k / n, left=left, height=0.7, color=col, edgecolor="none")
            left += k / n
    ax.text(1.03, i, str(n), va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order)
ax.invert_yaxis()
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel(f"Share of species ({gene('G6PC2')} call)")
ax.text(1.03, -1.0, "n", ha="left", va="center", fontsize=6)
ax.legend([Rectangle((0, 0), 1, 1, color=c[2]) for c in CLS], [c[1] for c in CLS], loc="upper center",
          bbox_to_anchor=(0.35, -0.2), ncol=2, columnspacing=0.8)
panel_letter(fig, ax, "A", dx_mm=-31, dy_mm=2)

# ------------------------------------------------------------------ B: genome-wide best G6PC2 alignment
B = rd("g6pc2_best.tsv")
gl = {"vole_new": "vole", "vole_second": "vole, 2nd assembly", "lemming": "lemming", "control": "control",
      "rat": "rat"}
ax = mm_axes(fig, 122, 66, 34, 44)
style_axes(ax)
for i, r in B.iterrows():
    col = PAL["magenta"] if r.g6pc2_where == "G6PC1 locus" else PAL["blue"]
    ax.plot(float(r.g6pc2_identity), i, "o", ms=3.6, color=col, mec="none")
    notes = []
    if int(r.g6pc2_frameshifts):
        notes.append(f"{r.g6pc2_frameshifts} FS")
    if int(r.g6pc2_stops):
        notes.append(f"{r.g6pc2_stops} stop")
    if float(r.g6pc2_qcov) < 0.99:
        notes.append(f"{round(100 * float(r.g6pc2_qcov))}% of query")
    if notes:
        ax.text(1.02, i, ", ".join(notes), va="center", ha="left", fontsize=5.5)
ax.set_yticks(range(len(B)))
ax.set_yticklabels([f"{it(short(s))} ({gl[g]})" for s, g in zip(B.species, B.group)], fontsize=5.5)
ax.invert_yaxis()
ax.set_xlim(0.4, 1.0)
ax.set_xticks([0.4, 0.6, 0.8, 1.0])
ax.set_xlabel("Identity of best human G6PC2 match")
ax.legend([Line2D([], [], ls="", marker="o", ms=3.6, color=PAL["magenta"], mec="none"),
           Line2D([], [], ls="", marker="o", ms=3.6, color=PAL["blue"], mec="none")],
          [f"on the {gene('G6PC1')} locus", f"at the {gene('G6PC2')} locus"], loc="upper center",
          bbox_to_anchor=(0.2, -0.2), ncol=2, columnspacing=0.8)
panel_letter(fig, ax, "B", dx_mm=-42, dy_mm=2)

# ------------------------------------------------------------------ C: syntenic locus alignment spans
Lc = rd("locus.tsv")
Lc = Lc[(Lc["query"] == "G6PC2") & (Lc["rank"].astype(str) == "1")].reset_index(drop=True)
ax = mm_axes(fig, 33, 9, 44, 34)
style_axes(ax)
for i, r in Lc.iterrows():
    ax.add_patch(Rectangle((0, i - 0.32), QLEN, 0.64, facecolor=PAL["faint"], edgecolor=PAL["mid"], lw=0.3))
    voles = r.group in ("vole_new", "vole_second")
    ax.add_patch(Rectangle((int(r.q_start) - 1, i - 0.32), int(r.q_end) - int(r.q_start) + 1, 0.64,
                           facecolor=PAL["magenta"] if voles else PAL["blue"], edgecolor="none"))
    notes = []
    if int(r.frameshifts):
        notes.append(f"{r.frameshifts} FS")
    if int(r.stops):
        notes.append(f"{r.stops} stop")
    if int(r.interval_N):
        notes.append("gaps")   # assembly gaps (N) in the searched interval
    if notes:
        ax.text(QLEN + 6, i, ", ".join(notes), va="center", ha="left", fontsize=5.5)
ax.set_yticks(range(len(Lc)))
ax.set_yticklabels([it(short(s)) for s in Lc.species], fontsize=5.5)
ax.set_ylim(len(Lc) - 0.5, -0.5)
ax.set_xlim(0, QLEN)
ax.set_xticks([1, 100, 200, 300, QLEN])
ax.set_xlabel(f"Human G6PC2 residue aligned between {gene('SPC25')} and {gene('ABCB11')}")
panel_letter(fig, ax, "C", dx_mm=-31, dy_mm=2)

# ------------------------------------------------------------------ D: TOGA lesions in tenrecs and tamarins
Le = rd("toga_lesions.tsv")
Le = Le[(Le["mask"] == "unmasked") & (Le["type"] != "ATG")]
rows = [("Echinops_telfairi", "echTel2", it("E. telfairi")),
        ("Tenrec_ecaudatus", "HLtenEca1A", it("T. ecaudatus") + " (a)"),
        ("Tenrec_ecaudatus", "HLtenEca1B", it("T. ecaudatus") + " (b)"),
        ("Leontopithecus_rosalia", "HLleoRos1", it("L. rosalia")),
        ("Leontopithecus_chrysomelas", "HLleoChr1", it("L. chrysomelas")),
        ("Saguinus_imperator", "HLsagImp1", it("S. imperator")), ("Saguinus_midas", "HLsagMid1", it("S. midas")),
        ("Saguinus_oedipus", "HLsagOed1", it("S. oedipus") + " (UL)")]
ax = mm_axes(fig, 122, 9, 34, 34)
style_axes(ax)
for x in (59, 113, 283):
    ax.axvline(x, color=PAL["mid"], lw=0.4, ls=(0, (2, 2)), zorder=0)
MK = {"STOP": ("v", PAL["magenta"]), "FS_DEL": ("o", PAL["blue_dark"]), "FS_INS": ("o", PAL["blue_dark"]),
      "SSM": ("s", PAL["ink2"]), "SSMA": ("s", PAL["ink2"])}
for i, (sp, asm, lab) in enumerate(rows):
    ax.plot([1, QLEN], [i, i], color=PAL["mid"], lw=0.6, zorder=1)
    sub = Le[(Le.species == sp) & Le.dir.str.endswith("__" + asm)]
    if sub.empty:
        raise SystemExit(f"no lesions for {sp} {asm}")
    for _, m in sub.iterrows():
        mk, col = MK[m.type]
        x = int(m.codon) if int(m.codon) > 0 else None
        if x is None:
            continue   # splice-site mutations reported without a codon
        ax.plot(x, i, mk, ms=3.2, color=col, mec="none", zorder=2)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[2] for r in rows], fontsize=5.5)
ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_xlim(0, QLEN)
ax.set_xticks([59, 113, 283])
ax.set_xlabel(f"{gene('G6PC2')} codon (TOGA lesions)")
ax.legend([Line2D([], [], ls="", marker="v", ms=3.2, color=PAL["magenta"], mec="none"),
           Line2D([], [], ls="", marker="o", ms=3.2, color=PAL["blue_dark"], mec="none"),
           Line2D([], [], ls="", marker="s", ms=3.2, color=PAL["ink2"], mec="none")],
          ["stop", "frameshift", "splice site"], loc="upper left", bbox_to_anchor=(1.0, 1.02), ncol=1)
panel_letter(fig, ax, "D", dx_mm=-29, dy_mm=2)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "vole-g6pc2-loss"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
