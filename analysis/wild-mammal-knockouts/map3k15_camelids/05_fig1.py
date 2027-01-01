"""Figure 1: the MAP3K15 lesions shared by all camelids, TOGA calls across mammals, the direct check in six camelid
assemblies (three from animals TOGA did not use) with the MAP3K5 paralog control, and the human burden associations.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png}.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Rectangle, FancyBboxPatch

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
STOP, FS, KEEP = PAL["magenta"], PAL["blue"], PAL["sage"]


def read(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


shared = read("toga_shared.tsv")
calls = read("toga_calls.tsv")
mp = read("miniprot.tsv")

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: shared lesions on the coding sequence
ax = mm_axes(fig, 4, 55, 96, 43)
ax.set_xlim(0, 96)
ax.set_ylim(0, 43)
ax.axis("off")
L = 1313
x0, w, y0, h = 4.0, 88.0, 12.0, 4.5
u = w / L
ax.add_patch(Rectangle((x0, y0), w, h, fc=PAL["light"], ec=INK, lw=0.5))
ax.text(x0, 40.0, f"Human {gene('MAP3K15')} coding sequence; lesions found in all 11 camelid assemblies",
        ha="left", va="center", fontsize=6)
for tick in (1, 400, 800, 1200, 1313):
    xx = x0 + (tick - 0.5) * u
    ax.plot([xx, xx], [y0, y0 - 1.0], color=INK, lw=0.5)
    ax.text(xx, y0 - 1.6, f"{tick:,}", ha="center", va="top", fontsize=5.5)
ax.text(x0 + w / 2, y0 - 6.0, "Codon", ha="center", va="top", fontsize=6)
aa = {"CAG": "Q", "TGC": "C", "TAC": "Y", "CGA": "R"}
stops = [r for r in shared if r["type"] == "STOP"]
fss = [r for r in shared if r["type"].startswith("FS")]
label_dx = {202: -3.4, 221: 3.4, 918: -2.5, 1096: 4.5}
for r in stops:
    c = int(r["codon"])
    xx = x0 + (c - 0.5) * u
    ax.plot([xx, xx], [y0 - 0.3, y0 + h + 0.3], color=STOP, lw=1.4, solid_capstyle="butt")
    ref = r["change"].split("->")[0]
    lx = xx + label_dx.get(c, 0)
    ax.plot([xx, lx], [y0 + h + 0.4, y0 + h + 3.4], color=INK, lw=0.4)
    ax.text(lx, y0 + h + 3.8, f"{aa[ref]}{c}*", ha="center", va="bottom", fontsize=6)
for r in fss:
    c = int(r["codon"])
    xx = x0 + (c - 0.5) * u
    ax.plot([xx], [y0 - 0.2], marker="^", ms=3.6, color=FS, mec="none", clip_on=False)
    ax.text(xx, y0 - 3.6, r["change"].replace("-", "\u2212"), ha="center", va="top", fontsize=5) if False else None
ax.plot([x0 + 0.6, x0 + 2.4], [31.0] * 2, color=STOP, lw=1.4)
ax.text(x0 + 3.2, 31.0, f"In-frame stop ({N['toga']['shared_stops']})", ha="left", va="center", fontsize=6)
ax.plot([x0 + 26.5], [31.0], marker="^", ms=3.6, color=FS, mec="none")
ax.text(x0 + 27.8, 31.0, f"Frameshift ({N['toga']['shared_frameshifts']})", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-2.0)

# ------------------------------------------------------------------ B: TOGA calls by group
order = ["camelids", "pigs and peccaries", "ruminants", "whales and hippos", "horses, rhinos, and tapirs", "carnivores",
         "bats", "primates", "rodents", "other mammals"]
label = {"camelids": "Camelids", "pigs and peccaries": "Pigs, peccaries", "ruminants": "Ruminants",
         "whales and hippos": "Whales, hippos", "horses, rhinos, and tapirs": "Horses, rhinos, tapirs",
         "carnivores": "Carnivores", "bats": "Bats", "primates": "Primates", "rodents": "Rodents",
         "other mammals": "Other mammals"}
cats = [("Intact", ("I", "PI"), PAL["blue_light"]), ("Uncertain loss", ("UL",), PAL["lavender"]),
        ("Lost", ("L",), STOP), ("Missing or other", ("M", "PM", "PG", "NA"), PAL["mid2"])]
bg = N["toga"]["by_group"]
ax = mm_axes(fig, 130, 60, 28, 31)
style_axes(ax)
for i, g in enumerate(order):
    d = bg[g]
    n = d["n"]
    left = 0.0
    for name, keys, col in cats:
        v = sum(d.get(k, 0) for k in keys) / n
        if v > 0:
            ax.barh(i, v, left=left, height=0.7, color=col, ec="none")
        left += v
    ax.text(1.04, i, f"{d['lost']}/{n}", ha="left", va="center", fontsize=5.5)
ax.text(1.04, -1.0, "Lost", ha="left", va="center", fontsize=5.5)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([label[g] for g in order])
ax.set_ylim(len(order) - 0.5, -0.6)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50", "100"])
ax.set_xlabel("Share of TOGA assemblies (%)")
for k, (name, keys, col) in enumerate(cats):
    xx, yy = -0.95 + (k % 2) * 0.95, -3.1 + (k // 2) * 1.15
    ax.add_patch(Rectangle((xx, yy - 0.35), 0.08, 0.7, fc=col, ec="none", clip_on=False))
    ax.text(xx + 0.12, yy, name, ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-27.0, dy_mm=9.0)

# ------------------------------------------------------------------ C: stops in camelid genomes
spos = N["toga"]["shared_stop_codons"]
foc = {r["label"]: r for r in mp if r["region_gene"] == "MAP3K15" and r["query"] == "hs_MAP3K15"}
par = {r["label"]: r for r in mp if r["region_gene"] == "MAP3K5" and r["query"] == "hs_MAP3K5"}
cam = [r for r in calls if r["order"] == "Tylopoda"]
lesions = read("toga_lesions.tsv")
toga_rows = []  # (label, assemblies, assemblies called lost, assemblies with a stop at each shared stop codon)
for gname in ("Camelus", "Lama", "Vicugna"):
    g = [r for r in cam if r["species"].startswith(gname)]
    dirs = {r["dir"] for r in g}
    n_lost = sum(r["MAP3K15"] == "L" for r in g)
    with_stop = [len({x["dir"] for x in lesions if x["dir"] in dirs and x["type"] == "STOP" and int(x["codon"]) == s})
                 for s in spos]
    toga_rows.append((f"TOGA, {gname} ({len(g)})", len(g), n_lost, with_stop))
gen_rows = [("camdro_mezayen", "Dromedary, Mezayen*"), ("cambac_camelus1", "Bactrian camel, Camelus.1.0*"),
            ("vicpac_mvicpac1", "Alpaca, mVicPac1*"), ("camdro_mcamdro1", "Dromedary, mCamDro1"),
            ("vicpac_vicpac4", "Alpaca, VicPac4"), ("lamgla_dnazoo", "Llama, DNA Zoo"), ("susscr_ss11", "Pig, Sscrofa11.1")]
ax = mm_axes(fig, 38, 5, 50, 40)
c15, c5 = len(spos) + 1.2, len(spos) + 3.2
ax.set_xlim(-0.6, c5 + 0.7)
nrow = len(toga_rows) + len(gen_rows)
ax.set_ylim(nrow + 0.1, -2.4)
ax.axis("off")
cell = dict(boxstyle="round,pad=0,rounding_size=0.1")
for i, (lab, n, n_lost, with_stop) in enumerate(toga_rows):
    for j, s in enumerate(spos):
        if with_stop[j] not in (0, n):
            raise SystemExit(f"{lab}: stop at codon {s} in {with_stop[j]} of {n} assemblies; panel C needs a mixed cell")
        fc = STOP if with_stop[j] == n else KEEP
        ax.add_patch(FancyBboxPatch((j - 0.4, i - 0.38), 0.8, 0.76, fc=fc, ec="none", **cell))
    ax.text(-0.75, i, lab, ha="right", va="center", fontsize=5.5)
    ax.text((c15 + c5) / 2, i, f"{n_lost}/{n} called lost", ha="center", va="center", fontsize=5.5)
for k, (key, lab) in enumerate(gen_rows):
    i = len(toga_rows) + k + 0.3
    r = foc[key]
    for j, s in enumerate(spos):
        c = r[f"codon_{s}"]
        fc = STOP if c in ("TAG", "TGA", "TAA") else KEEP
        ax.add_patch(FancyBboxPatch((j - 0.4, i - 0.38), 0.8, 0.76, fc=fc, ec="none", **cell))
    ax.text(-0.75, i, lab, ha="right", va="center", fontsize=5.5)
    ax.text(c15, i, f"{r['fs']}, {r['st']}", ha="center", va="center", fontsize=5.5)
    ax.text(c5, i, f"{par[key]['fs']}, {par[key]['st']}", ha="center", va="center", fontsize=5.5)
for j, s in enumerate(spos):
    ax.text(j, -0.6, f"{s}", ha="center", va="bottom", fontsize=5.5, rotation=90)
ax.text((len(spos) - 1) / 2, -2.4, "Stop at human codon", ha="center", va="bottom", fontsize=5.5)
ax.text(c15, -0.6, gene("MAP3K15"), ha="center", va="bottom", fontsize=5.5)
ax.text(c5, -0.6, gene("MAP3K5"), ha="center", va="bottom", fontsize=5.5)
ax.text((c15 + c5) / 2, -2.4, "Frameshifts, stops", ha="center", va="bottom", fontsize=5.5)
ax.plot([-7.6, c5 + 0.7], [len(toga_rows) - 0.35] * 2, color=PAL["mid"], lw=0.5, clip_on=False)
panel_letter(fig, ax, "C", dx_mm=-36.0, dy_mm=-1.0)

# ------------------------------------------------------------------ D: identity to MAP3K15 and MAP3K5 at each locus
ax = mm_axes(fig, 106, 12, 22, 30)
style_axes(ax)
keys = [k for k, _ in gen_rows if k != "susscr_ss11"]
for k in keys:
    for gname, q, col, xoff in (("MAP3K15", "hs_MAP3K15", STOP, 0), ("MAP3K15", "hs_MAP3K5", PAL["mid"], 0),
                                ("MAP3K5", "hs_MAP3K5", KEEP, 1), ("MAP3K5", "hs_MAP3K15", PAL["mid"], 1)):
        r = [x for x in mp if x["label"] == k and x["region_gene"] == gname and x["query"] == q][0]
        jit = (keys.index(k) - 2.5) * 0.05
        dx = -0.17 if q.endswith(gname) else 0.17
        ax.plot(xoff + dx + jit, float(r["identity"]), "o", ms=2.6, color=col, mec="none")
ax.set_xticks([0, 1])
ax.set_xticklabels([f"{gene('MAP3K15')}\nlocus", f"{gene('MAP3K5')}\nlocus"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0.4, 1.05)
ax.set_ylabel("Identity to human protein")
ax.plot([-0.5], [1.01], "o", ms=2.6, color=STOP, mec="none")
ax.plot([-0.38], [1.01], "o", ms=2.6, color=KEEP, mec="none")
ax.text(-0.3, 1.01, "Own", ha="left", va="center", fontsize=5.5)
ax.plot([-0.5], [0.955], "o", ms=2.6, color=PAL["mid"], mec="none")
ax.text(-0.3, 0.955, "Paralog", ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-11.0, dy_mm=3.0)

# ------------------------------------------------------------------ E: human burden
B = N["burden"]
rows = [("HbA1c", "m3", B["hba1c_m31"]), ("HbA1c", "m1", B["hba1c_m11"]),
        ("Glucose", "m3", B["glucose_m31"]), ("Glucose", "m1", B["glucose_m11"])]
cmask = {"m3": FS, "m1": PAL["violet"]}
ax = mm_axes(fig, 146, 12, 22, 30)
style_axes(ax)
for i, (trait, mask, d) in enumerate(rows):
    ax.plot([d["lo"], d["hi"]], [i, i], color=cmask[mask], lw=1.0)
    ax.plot([d["beta"]], [i], "o", ms=3.0, color=cmask[mask], mec="none")
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks([0.5, 2.5])
ax.set_yticklabels(["HbA1c", "Glucose"])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(rows) - 0.4, -1.9)
ax.set_xlim(-0.15, 0.02)
ax.set_xticks([-0.15, -0.1, -0.05, 0])
ax.set_xticklabels(["\u22120.15", "\u22120.10", "\u22120.05", "0"])
ax.set_xlabel("Effect in carriers (SD)")
for k, (mask, lab) in enumerate((("m3", "LoF + missense"), ("m1", "LoF only"))):
    yy = -1.45 + k * 0.6
    ax.plot([-0.146, -0.138], [yy, yy], color=cmask[mask], lw=1.0)
    ax.text(-0.134, yy, lab, ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "E", dx_mm=-12.0, dy_mm=3.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
