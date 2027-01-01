"""Figure 1: the NPC1L1 lesions shared by all rhinoceroses, TOGA calls across mammals, the check in further rhinoceros
genomes with tapir, horse, and NPC1 controls, and the human burden associations.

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

fig = new_figure(height_mm=92)

# ------------------------------------------------------------------ A: shared lesions on the coding sequence
ax = mm_axes(fig, 4, 52, 100, 34)
ax.set_xlim(0, 100)
ax.set_ylim(0, 34)
ax.axis("off")
L = 1359
x0, w, y0, h = 4.0, 92.0, 11.0, 4.5
u = w / L
ax.add_patch(Rectangle((x0, y0), w, h, fc=PAL["light"], ec=INK, lw=0.5))
ax.text(x0, 31.5, f"Human {gene('NPC1L1')} coding sequence; lesions found in all 7 rhinoceros assemblies",
        ha="left", va="center", fontsize=6)
for tick in (1, 400, 800, 1200, 1359):
    xx = x0 + (tick - 0.5) * u
    ax.plot([xx, xx], [y0, y0 - 1.0], color=INK, lw=0.5)
    ax.text(xx, y0 - 1.6, f"{tick:,}", ha="center", va="top", fontsize=5.5)
ax.text(x0 + w / 2, y0 - 6.0, "Codon", ha="center", va="top", fontsize=6)
aa = {"CCA": "P", "TGG": "W"}
for r in shared:
    c = int(r["codon"])
    xx = x0 + (c - 0.5) * u
    if r["type"] == "STOP":
        ax.plot([xx, xx], [y0 - 0.3, y0 + h + 0.3], color=STOP, lw=1.4, solid_capstyle="butt")
        ref, alt = r["change"].split("->")
        ha = "right" if c == 731 else "center"
        ax.text(xx + (0.8 if c == 731 else 0), y0 + h + 1.2, f"{aa[ref]}{c}* ({ref}>{alt})", ha=ha, va="bottom",
                fontsize=6)
    else:
        ax.plot([xx], [y0 + h + 0.2], marker="v", ms=3.6, color=FS, mec="none", clip_on=False)
        ax.text(xx - 0.8, y0 + h + 1.2, f"{r['change'].replace('-', chr(0x2212))} at {c}", ha="left",
                va="bottom", fontsize=6)
ax.plot([x0 + 0.6, x0 + 2.4], [25.0] * 2, color=STOP, lw=1.4)
ax.text(x0 + 3.2, 25.0, "In-frame stop", ha="left", va="center", fontsize=6)
ax.plot([x0 + 21.5], [25.0], marker="v", ms=3.6, color=FS, mec="none")
ax.text(x0 + 22.8, 25.0, "Frameshift", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-1.0)

# ------------------------------------------------------------------ B: TOGA calls by group
order = ["rhinoceroses", "horses and tapirs", "other mammals"]
label = {"rhinoceroses": "Rhinoceroses", "horses and tapirs": "Horses, tapirs", "other mammals": "Other mammals"}
cats = [("Intact", ("I", "PI"), PAL["blue_light"]), ("Uncertain loss", ("UL",), PAL["lavender"]),
        ("Lost", ("L",), STOP), ("Missing or other", ("M", "PM", "PG", "NA"), PAL["mid2"])]
bg = N["toga"]["by_group"]
ax = mm_axes(fig, 134, 60, 28, 14)
style_axes(ax)
for i, g in enumerate(order):
    d = bg[g]
    n = d["n"]
    left = 0.0
    for name, keys, col in cats:
        v = sum(d.get(k, 0) for k in keys) / n
        if v > 0:
            ax.barh(i, v, left=left, height=0.65, color=col, ec="none")
        left += v
    ax.text(1.04, i, f"{d['lost']}/{n}", ha="left", va="center", fontsize=5.5)
ax.text(1.04, -0.95, "Lost", ha="left", va="center", fontsize=5.5)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([label[g] for g in order])
ax.set_ylim(len(order) - 0.5, -0.6)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50", "100"])
ax.set_xlabel("Share of TOGA assemblies (%)")
for k, (name, keys, col) in enumerate(cats):
    xx, yy = -0.95 + (k % 2) * 0.95, -2.75 + (k // 2) * 0.8
    ax.add_patch(Rectangle((xx, yy - 0.25), 0.08, 0.5, fc=col, ec="none", clip_on=False))
    ax.text(xx + 0.12, yy, name, ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-27.0, dy_mm=12.0)

# ------------------------------------------------------------------ C: stops in further rhinoceros genomes
spos = N["toga"]["shared_stop_codons"]
foc = {r["label"]: r for r in mp if r["region_gene"] == "NPC1L1" and r["query"] == "hs_NPC1L1"}
par = {r["label"]: r for r in mp if r["region_gene"] == "NPC1" and r["query"] == "hs_NPC1"}
rh = [r for r in calls if r["family"] == "Rhinocerotidae"]
toga_rows = []
for gname in ("Ceratotherium", "Diceros", "Dicerorhinus", "Rhinoceros"):
    g_rows = [r for r in rh if r["species"].split()[0] == gname]
    n = len(g_rows)
    n_lost = sum(r["NPC1L1"] == "L" for r in g_rows)
    n_npc1 = sum(r["NPC1"] in ("I", "PI") for r in g_rows)
    toga_rows.append((f"TOGA, {gene(gname)} ({n})", n, n_lost, n_npc1))
gen_rows = [("cersim_jz2026a", "Southern white rhino, ASM5780239v1"), ("dicbic_vungu", "Eastern black rhino, ASM3055618v1"),
            ("rhiuni_kb14498", "Greater one-horned rhino, ASM1902286v1"),
            ("dicsum_mdicsum1", "Sumatran rhino, mDicSum1.hap1"),
            ("tapter_ddm", "Lowland tapir, ASM5485949v1"), ("tapind_zxf2023", "Malayan tapir, ASM5485964v1"),
            ("equcab_twilight", "Horse, EquCab3.0")]
ax = mm_axes(fig, 52, 4, 46, 40)
c1, c2 = len(spos) + 1.0, len(spos) + 3.0
ax.set_xlim(-0.6, c2 + 0.7)
nrow = len(toga_rows) + len(gen_rows)
ax.set_ylim(nrow + 0.1, -2.4)
ax.axis("off")
cell = dict(boxstyle="round,pad=0,rounding_size=0.1")
for i, (lab, n, n_lost, n_npc1) in enumerate(toga_rows):
    for j, s in enumerate(spos):
        ax.add_patch(FancyBboxPatch((j - 0.4, i - 0.38), 0.8, 0.76, fc=STOP, ec="none", **cell))
    ax.text(-0.75, i, lab, ha="right", va="center", fontsize=5.5)
    ax.text(c1, i, f"{n_lost}/{n} lost", ha="center", va="center", fontsize=5.5)
    ax.text(c2, i, f"{n_npc1}/{n} intact", ha="center", va="center", fontsize=5.5)
for k, (key, lab) in enumerate(gen_rows):
    i = len(toga_rows) + k + 0.3
    r = foc[key]
    for j, s in enumerate(spos):
        c = r[f"codon_{s}"]
        fc = STOP if c in ("TAG", "TGA", "TAA") else KEEP
        ax.add_patch(FancyBboxPatch((j - 0.4, i - 0.38), 0.8, 0.76, fc=fc, ec="none", **cell))
    ax.text(-0.75, i, lab, ha="right", va="center", fontsize=5.5)
    ax.text(c1, i, f"{r['fs']}, {r['st']}", ha="center", va="center", fontsize=5.5)
    ax.text(c2, i, f"{par[key]['fs']}, {par[key]['st']}", ha="center", va="center", fontsize=5.5)
for j, s in enumerate(spos):
    ax.text(j, -0.6, f"{s:,}", ha="center", va="bottom", fontsize=5.5)
ax.text((len(spos) - 1) / 2, -1.6, "Human codon", ha="center", va="bottom", fontsize=5.5)
ax.text(c1, -0.6, gene("NPC1L1"), ha="center", va="bottom", fontsize=5.5)
ax.text(c2, -0.6, gene("NPC1"), ha="center", va="bottom", fontsize=5.5)
ax.text((c1 + c2) / 2, -1.6, "Frameshifts, stops", ha="center", va="bottom", fontsize=5.5)
ax.plot([-5.4, c2 + 0.7], [len(toga_rows) - 0.35] * 2, color=PAL["mid"], lw=0.5, clip_on=False)
ax.plot([-5.4, c2 + 0.7], [len(toga_rows) + 3.85] * 2, color=PAL["mid"], lw=0.3, ls=(0, (2, 2)), clip_on=False)
panel_letter(fig, ax, "C", dx_mm=-49.0, dy_mm=-1.0)

# ------------------------------------------------------------------ D: human burden
B = N["burden"]
rows = [("LDL cholesterol", B["ldl_m31"]), ("Total cholesterol", B["total_cholesterol_m31"]),
        ("Apolipoprotein B", B["apob_m31"])]
ax = mm_axes(fig, 140, 10, 28, 24)
style_axes(ax)
for i, (trait, d) in enumerate(rows):
    ax.plot([d["lo"], d["hi"]], [i, i], color=FS, lw=1.0)
    ax.plot([d["beta"]], [i], "o", ms=3.0, color=FS, mec="none")
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([t for t, _ in rows])
ax.set_ylim(len(rows) - 0.5, -0.6)
ax.set_xlim(-0.2, 0.02)
ax.set_xticks([-0.2, -0.1, 0])
ax.set_xticklabels(["\u22120.2", "\u22120.1", "0"])
ax.set_xlabel("Effect in carriers (SD)")
ax.set_title(f"{gene('NPC1L1')} variant carriers", fontsize=6, loc="left")
panel_letter(fig, ax, "D", dx_mm=-28.0, dy_mm=6.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
