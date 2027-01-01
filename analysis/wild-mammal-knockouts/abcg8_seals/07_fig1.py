"""Figure 1: the shared ABCG8 frameshift of true seals (reads results/ and numbers.json only)."""
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())
SEAL, OUT = PAL["magenta"], PAL["blue"]


def rows(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


win = [r for r in rows("windows.tsv") if r["query"] == "dog"]
fig = new_figure(height_mm=118)

# ---------------------------------------------------------------- A: alignment at the site
axA = mm_axes(fig, 2, 66, 112, 46)
axA.set_xlim(0, 112)
axA.set_ylim(0, 46)
axA.axis("off")
show = [("canlup_query", "Dog (query)"), ("odoros", "Pacific walrus"), ("eumjub", "Steller sea lion"),
        ("calurs", "Northern fur seal"), ("lepwed", "Weddell seal"), ("mirang", "Northern elephant seal"),
        ("neosch", "Hawaiian monk seal"), ("eribar", "Bearded seal"), ("halgry", "Gray seal"),
        ("pushis", "Ringed seal")]
seqs = {r["label"]: r["window_seq"] for r in win}
seqs["canlup_query"] = next(r["window_seq"] for r in rows("query_windows.tsv") if r["query"] == "dog")
S0, SITE, S1 = 24, 38, 57              # segment shown: window positions 25-57; the 4-base gap opens after position 38
x0, dx, top, dy = 33.0, 2.05, 38.5, 3.75
for k in range(S1 - S0):
    pos = S0 + k                       # 0-based window position of an intact sequence
    if (pos // 3) == 14 and pos % 3 == 0:
        axA.add_patch(Rectangle((x0 + k * dx - dx / 2, top - dy * len(show) + dy / 2), 3 * dx, dy * len(show) + 0.3,
                                fc=PAL["faint"], ec="none", zorder=0))
axA.text(x0 + (14 * 3 - S0 + 1) * dx, top + 2.6, "human codon 163", ha="center", va="bottom", fontsize=6)
for i, (lab, name) in enumerate(show):
    y = top - i * dy
    s = seqs[lab]
    if len(s) == 77:
        seg = s[S0:SITE] + "----" + s[SITE:S1 - 4]
        color = SEAL
    else:
        seg = s[S0:S1]
        color = OUT
    axA.text(x0 - 3.0, y, name, ha="right", va="center", fontsize=6.5)
    axA.add_patch(Rectangle((x0 - 2.2, y - 1.1), 1.0, 2.2, fc=color, ec="none"))
    for k, ch in enumerate(seg):
        pos = S0 + k
        in_site = SITE <= pos < SITE + 4
        if in_site and ch != "-":
            axA.add_patch(Rectangle((x0 + k * dx - dx / 2, y - 1.45), dx, 2.9, fc=PAL["blue_light"], ec="none"))
        if ch == "-":
            axA.add_patch(Rectangle((x0 + k * dx - dx / 2, y - 1.45), dx, 2.9, fc=PAL["magenta_light"], ec="none"))
        axA.text(x0 + k * dx, y, ch, ha="center", va="center", fontsize=6)
    if i == 3:
        axA.plot([x0 - 30, x0 + (S1 - S0) * dx], [y - dy / 2, y - dy / 2], color=PAL["mid"], lw=0.4)
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=-2)

# ---------------------------------------------------------------- B: window length in every assembly
axB = mm_axes(fig, 139, 9, 15, 103)
style_axes(axB)
order = ["Monachini", "Miroungini", "Lobodontini", "Erignathini", "Phocini", "Odobenidae", "Otariidae", "Mustelidae",
         "Ursidae"]
fam_label = {"Odobenidae": "walrus", "Otariidae": "eared seals", "Mustelidae": "mustelids", "Ursidae": "bears"}
win_sorted = sorted(win, key=lambda r: (order.index(r["tribe_or_family"]), r["common_name"], r["assembly"]))
dup = {}
for r in win_sorted:
    dup[r["common_name"]] = dup.get(r["common_name"], 0) + 1
logan = {r["species"]: r for r in rows("logan_runs.tsv")}
ys, labels = [], []
y = 0
prev = None
for r in win_sorted:
    if prev is not None and r["tribe_or_family"] != prev:
        y += 0.8
    prev = r["tribe_or_family"]
    L = int(r["window_len"])
    c = SEAL if r["group"] == "true seal" else OUT
    axB.scatter([L], [y], s=11, color=c, zorder=3, lw=0)
    lg = logan.get(r["species"])
    # diamond only when every spanning contig of the species' run carries this assembly's allele
    if lg and int(lg["spanning"]) > 0 and int(lg[r["allele"]]) == int(lg["spanning"]):
        axB.scatter([L + 0.9], [y], s=9, marker="D", facecolor="white", edgecolor=c, lw=0.6, zorder=3)
    name = r["common_name"]
    if dup[name] > 1:
        name += f" ({r['assembly']})"
    if name == "North American river otter":
        name = "River otter"
    labels.append(name)
    ys.append(y)
    y += 1
axB.set_yticks(ys)
axB.set_yticklabels(labels, fontsize=5.5)
axB.set_ylim(y - 0.4, -0.6)
axB.set_xlim(75.5, 82.8)
axB.set_xticks([77, 81])
axB.set_xlabel("Window length (bp)")
axB.tick_params(axis="y", length=0, pad=1.5)
groups = {}
for r, yy in zip(win_sorted, ys):
    groups.setdefault(r["tribe_or_family"], []).append(yy)
for t, yy in groups.items():
    lab = fam_label.get(t, t)
    axB.plot([83.0, 83.0], [min(yy) - 0.3, max(yy) + 0.3], color=PAL["mid"], lw=0.5, clip_on=False)
    axB.text(83.4, (min(yy) + max(yy)) / 2, lab, ha="left", va="center", fontsize=5.5, clip_on=False)
panel_letter(fig, axB, "B", dx_mm=-30, dy_mm=1.0)

# ---------------------------------------------------------------- C: TOGA calls across carnivores
axC = mm_axes(fig, 20, 20, 34, 32)
style_axes(axC)
toga = rows("toga_calls.tsv")
grp = [("true seal", "True seals"), ("eared seal or walrus", "Eared seals,\nwalrus"), ("other carnivore", "Other\ncarnivores")]
cats = [("I", "intact", PAL["blue_light"]), ("PI", "partly intact", PAL["dusty"]), ("UL", "uncertain loss", PAL["magenta"]),
        ("L", "lost", PAL["violet"]), ("other", "missing", PAL["mid2"])]
pref = [r for r in toga if r["preferred"] == "1"]
present = {r["ABCG8"] if r["ABCG8"] in ("I", "PI", "UL", "L") else "other" for r in pref}
cats = [c for c in cats if c[0] in present]
for j, (g, lab) in enumerate(grp):
    rs = [r for r in pref if r["group"] == g]
    left = 0.0
    for code, _, col in cats:
        k = sum((r["ABCG8"] == code) if code != "other" else (r["ABCG8"] not in ("I", "PI", "UL", "L")) for r in rs)
        axC.barh(j, k / len(rs), left=left, color=col, height=0.62, lw=0)
        left += k / len(rs)
    fs = sum(r["codon163_event"] != "-" for r in rs)
    axC.text(1.04, j, f"{fs}/{len(rs)}", ha="left", va="center", fontsize=6)
axC.text(1.04, -0.75, "codon 163\nframeshift", ha="left", va="bottom", fontsize=5.5)
axC.set_yticks(range(len(grp)))
axC.set_yticklabels([g[1] for g in grp], fontsize=6)
axC.invert_yaxis()
axC.set_xlim(0, 1)
axC.set_xticks([0, 0.5, 1])
axC.set_xticklabels(["0", "0.5", "1"])
axC.set_xlabel(f"Share of species ({gene('ABCG8')} call)")
handles = [Rectangle((0, 0), 1, 1, fc=col, ec="none", label=lab) for _, lab, col in cats]
axC.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.32, -0.33), ncol=2, fontsize=5.5,
           handlelength=0.9, columnspacing=0.9, handletextpad=0.35)
panel_letter(fig, axC, "C", dx_mm=-20, dy_mm=2.0)

# ---------------------------------------------------------------- D: liver RNA
axD = mm_axes(fig, 78, 16, 40, 36)
style_axes(axD)
liv = rows("liver_counts.tsv")
names = {"Northern fur seal": "N. fur\nseal", "California sea lion": "Calif.\nsea lion",
         "Spotted seal": "Spotted\nseal", "Ringed seal": "Ringed\nseal", "Weddell seal": "Weddell\nseal"}
w = 0.38
floor = 0.3
for i, r in enumerate(liv):
    reads = int(r["reads"])
    c8 = SEAL if r["group"] == "true seal" else OUT
    v8 = int(r["ABCG8"]) / reads * 1e7
    v11 = int(r["ABCB11"]) / reads * 1e7
    axD.bar(i - w / 2, max(v8, floor), width=w, color=c8 if v8 > 0 else PAL["light"], lw=0, bottom=0)
    axD.bar(i + w / 2, v11, width=w, color=PAL["mid"], lw=0)
    axD.text(i - w / 2, max(v8, floor) * 1.15, f'{int(r["ABCG8"]):,}', ha="center", va="bottom", fontsize=5.5, rotation=90)
    axD.text(i + w / 2, v11 * 1.15, f'{int(r["ABCB11"]):,}', ha="center", va="bottom", fontsize=5.5, rotation=90)
axD.set_yscale("log")
axD.set_ylim(floor, 1e4)
axD.set_yticks([1, 10, 100, 1000])
axD.set_yticklabels(["1", "10", "100", "1,000"])
axD.minorticks_off()
axD.set_ylabel("Reads per 10 million")
axD.set_xticks(range(len(liv)))
axD.set_xticklabels([names[r["common_name"]] for r in liv], fontsize=5.5)
axD.set_xlim(-0.6, len(liv) - 0.4)
g8_handle = (Rectangle((0, 0), 1, 1, fc=OUT, ec="none"), Rectangle((0, 0), 1, 1, fc=SEAL, ec="none"))
b11_handle = Rectangle((0, 0), 1, 1, fc=PAL["mid"], ec="none")
axD.legend([g8_handle, b11_handle], [gene("ABCG8"), gene("ABCB11")], handler_map={tuple: HandlerTuple(ndivide=None, pad=0)},
           loc="upper left", bbox_to_anchor=(0.0, 1.08), ncol=2, fontsize=6, handlelength=1.6, columnspacing=0.8)
panel_letter(fig, axD, "D", dx_mm=-11, dy_mm=2.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
print("wrote fig1")
