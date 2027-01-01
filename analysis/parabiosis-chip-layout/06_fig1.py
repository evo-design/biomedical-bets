"""Figure 1: group-wise array chips in GSE224361 liver, array clock contrasts within and across chips, and agreement with
same-mouse RRBS (array as run and chip-adjusted). Reads results/ and numbers.json only."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, LONG, RES, SHORT, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
LAB = {"OldHet": "old het", "OldIso": "old iso", "OldHetRec": "old het, detached", "OldIsoRec": "old iso, detached",
       "YoungHet": "young het", "YoungIso": "young iso", "YoungHetRec": "young het, detached",
       "YoungIsoRec": "young iso, detached", "ST_OldHet": "old het, 5 weeks", "ST_OldIso": "old iso, 5 weeks",
       "ST_YoungIso": "young iso, 5 weeks"}
CHIPC = {"A": PAL["magenta"], "B": PAL["blue"], "C": PAL["sage"], "D": PAL["peach"]}
fig = new_figure(height_mm=118)


def grid(ax, tab, rows, cols, cmap_hi):
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list("c", ["#ffffff", cmap_hi])
    M = tab.reindex(index=rows, columns=cols).fillna(0).values.astype(float)
    ax.imshow(M, cmap=cm, vmin=0, vmax=max(M.max(), 1) * 1.25, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if M[i, j] > 0:
                ax.text(j, i, f"{int(M[i, j])}", ha="center", va="center", fontsize=6)
    ax.set_xticks(range(len(cols)), cols)
    ax.set_yticks(range(len(rows)), [LAB.get(r, r) for r in rows])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
    ax.grid(which="minor", color=PAL["light"], lw=0.5)
    ax.tick_params(which="minor", length=0)


# ---------------- A: chip layout of the liver arrays ----------------
ct = pd.read_csv(RES / "liver_group_by_chip.tsv", sep="\t", index_col=0)
ax = mm_axes(fig, 27, 62, 40, 44)
grid(ax, ct, LONG + SHORT, list("ABCDEFGH"), PAL["blue"])
ax.axhline(7.5, color=PAL["ink"], lw=0.6)
ax.set_xlabel("array chip")
ax.xaxis.set_label_position("top")
ax.xaxis.tick_top()
panel_letter(fig, ax, "A", dx_mm=-25, dy_mm=7)

# ---------------- B: array age of each liver, colored by chip ----------------
pr = pd.read_csv(RES / "array_predictions.tsv", sep="\t")
ax = mm_axes(fig, 84, 66, 85, 42)
style_axes(ax)
order = ["OldIso", "OldHet", "OldIsoRec", "OldHetRec", "YoungIso", "YoungHet", "YoungIsoRec", "YoungHetRec"]
xs = [0, 1, 2.6, 3.6, 5.2, 6.2, 7.8, 8.8]
rng = np.random.default_rng(1)
for x, g in zip(xs, order):
    d = pr[pr.group == g]
    ax.plot([x - 0.32, x + 0.32], [d.chron_months.iloc[0]] * 2, color=PAL["mid"], lw=1.6, zorder=1, solid_capstyle="butt")
    for _, r in d.iterrows():
        ax.scatter(x + rng.uniform(-0.2, 0.2), r.pred_all, s=10, color=CHIPC[r.chip_label], lw=0, zorder=3)
ax.set_xticks(xs, ["iso" if g.endswith(("Iso", "IsoRec")) else "het" for g in order])
for i, name in enumerate(["old, attached", "old, detached", "young, attached", "young, detached"]):
    ax.text((xs[2 * i] + xs[2 * i + 1]) / 2, -0.1, name, transform=ax.get_xaxis_transform(), ha="center", va="top",
            fontsize=6)
ax.set_ylabel("array age (months)")
ax.set_xlim(-0.6, 9.4)
for c, col in CHIPC.items():
    ax.scatter([], [], s=10, color=col, lw=0, label=f"chip {c}")
ax.plot([], [], color=PAL["mid"], lw=1.6, label="actual age")
ax.legend(loc="upper right", ncol=5, bbox_to_anchor=(1.0, 1.12), columnspacing=0.8)
panel_letter(fig, ax, "B", dx_mm=-10, dy_mm=4)

# ---------------- C: array contrasts in months, three clocks ----------------
A = N["array"]
rows = [("old het − old iso, as run", A["contrasts"]["oldhet_oldiso_asrun"]["values"]),
        ("old het − old iso, chip-adjusted", A["chip_adjusted"]["OldHet-OldIso"]["est"]["values"]),
        ("detached old het − iso, chip A", A["contrasts"]["oldrec_withinA"]["values"]),
        ("young het − young iso, chip-adjusted", A["chip_adjusted"]["YoungHet-YoungIso"]["est"]["values"]),
        ("5-week old het − old iso, mixed chips", A["contrasts"]["short_oldhet_oldiso"]["values"])]
ax = mm_axes(fig, 47, 10, 38, 38)
style_axes(ax)
mk = {"hyper": ("o", PAL["violet"]), "hypo": ("s", PAL["dusty"]), "all": ("D", PAL["ink2"])}
for i, (name, vals) in enumerate(rows):
    y = len(rows) - 1 - i
    for (pol, (m, col)), v in zip(mk.items(), vals):
        ax.scatter(v, y, marker=m, s=9, color=col, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_yticks(range(len(rows)), [r[0] for r in rows][::-1], fontsize=5.5)
ax.set_xlabel("difference in array age (months)")
for pol, (m, col) in mk.items():
    ax.scatter([], [], marker=m, s=9, color=col, lw=0, label={"hyper": "rising CpGs", "hypo": "falling CpGs",
                                                              "all": "all CpGs"}[pol])
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3, columnspacing=0.6, handletextpad=0.2)
panel_letter(fig, ax, "C", dx_mm=-45, dy_mm=6)

# ---------------- D: RRBS lanes ----------------
rr = json.load(open(RES / "rrbs.json"))
lt = pd.DataFrame(rr["lane_crosstab"]).T
ax = mm_axes(fig, 113, 10, 16, 38)
grid(ax, lt, LONG, sorted(lt.columns), PAL["sage"])
ax.set_xlabel("RRBS lane")
ax.set_yticks(range(len(LONG)), [LAB[g] for g in LONG], fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-24, dy_mm=4)

# ---------------- E: gap units, array vs RRBS ----------------
cp = N["compare"]["gap_units"]
ax = mm_axes(fig, 141, 10, 29, 38)
style_axes(ax)
keys = [("OldHet-OldIso", "old\nattached"), ("OldHetRec-OldIsoRec", "old\ndetached"),
        ("YoungHet-YoungIso", "young\nattached")]
rc = {"WL": "o", "YA": "s", "BL": "^", "R3": "v"}
for i, (k, _) in enumerate(keys):
    ax.scatter(i - 0.3, cp[k]["array"], marker="D", s=14, color=PAL["ink"], lw=0, zorder=4)
    ax.scatter(i - 0.14, cp[k]["array_chip_adjusted"], marker="D", s=12, facecolors="none", edgecolors=PAL["ink"],
               lw=0.6, zorder=4)
    for j, (m, v) in enumerate(cp[k]["rrbs"].items()):
        ax.scatter(i + 0.06 + 0.1 * j, v, s=9, marker=rc[m], color=PAL["sage"], lw=0, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xticks(range(len(keys)), [k[1] for k in keys])
ax.set_xlim(-0.55, 2.6)
ax.set_ylabel("het − iso (share of age gap)")
ax.scatter([], [], marker="D", s=14, color=PAL["ink"], lw=0, label="array, as run")
ax.scatter([], [], marker="D", s=12, facecolors="none", edgecolors=PAL["ink"], lw=0.6, label="array, chip-adjusted")
for m, mkr in rc.items():
    if m in cp["OldHet-OldIso"]["rrbs"]:
        ax.scatter([], [], s=9, marker=mkr, color=PAL["sage"], lw=0, label={"WL": "RRBS lifespan", "YA": "RRBS young-age", "BL": "RRBS blood",
                                                       "R3": "RRBS signature"}[m])
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), handletextpad=0.1, fontsize=5)
panel_letter(fig, ax, "E", dx_mm=-11, dy_mm=4)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
dst = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", dst / "fig1.png")
print("wrote fig1")
