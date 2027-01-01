"""Figure 1: the run design of the Aging Fly Cell Atlas and what it does to age estimates. Reads results/ only."""
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402
from common import FIG, RES, SITE  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402

RUNC = {1: PAL["blue_light"], 2: PAL["sage_light"], 3: PAL["lavender"], 4: PAL["peach"]}
rmap = pd.read_csv(RES / "run_map.tsv", sep="\t")
RUN = {(t.tissue, t.sex, int(t.age)): int(t.run) for t in rmap.itertuples()}
focal = pd.read_csv(RES / "age_t_focal.tsv", sep="\t")
rox = pd.read_csv(RES / "rox.tsv", sep="\t")
sc = pd.read_csv(RES / "sex_contrast.tsv", sep="\t")

fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: design grid
ax = mm_axes(fig, 20, 60, 60, 38)
ax.set_xlim(0, 4)
ax.set_ylim(0, 4)
ax.axis("off")
rows = [("head", "male"), ("head", "female"), ("body", "male"), ("body", "female")]
for i, (tis, sex) in enumerate(rows):
    y = 3 - i
    ax.text(-0.08, y + 0.45, f"{sex.capitalize()} {tis}", ha="right", va="center", fontsize=6.5)
    for j, age in enumerate((5, 30, 50, 70)):
        if age == 5:
            fc, lab = PAL["light"], "FCA"
        else:
            run = RUN[(tis, sex, age)]
            fc, lab = RUNC[run], f"Run {run}"
        ax.add_patch(FancyBboxPatch((j + 0.06, y + 0.08), 0.88, 0.74, boxstyle="round,pad=0,rounding_size=0.08",
                                    fc=fc, ec="none"))
        ax.text(j + 0.5, y + 0.45, lab, ha="center", va="center", fontsize=6)
for j, age in enumerate((5, 30, 50, 70)):
    ax.text(j + 0.5, 4.08, f"{age} d", ha="center", va="bottom", fontsize=6.5)
panel_letter(fig, ax, "A", dx_mm=-19, dy_mm=0.5)

# ---------------------------------------------------------------- B: identifiability (head)
ax = mm_axes(fig, 101, 60, 66, 38)
ax.set_xlim(-0.6, 3.1)
ax.set_ylim(-1.15, 2.15)
ax.axis("off")
pos = {}
for i, sex in enumerate(("male", "female")):
    y = 1.35 - i * 1.05
    ax.text(-0.55, y, f"{sex.capitalize()} head", ha="left", va="center", fontsize=6.5)
    for j, age in enumerate((30, 50, 70)):
        x = 0.85 + j * 0.95
        run = RUN[("head", sex, age)]
        ax.add_patch(FancyBboxPatch((x - 0.34, y - 0.27), 0.68, 0.54, boxstyle="round,pad=0,rounding_size=0.08",
                                    fc=RUNC[run], ec="none", zorder=2))
        ax.text(x, y + 0.07, f"{age} d", ha="center", va="center", fontsize=6, zorder=3)
        ax.text(x, y - 0.13, f"run {run}", ha="center", va="center", fontsize=5.5, zorder=3)
        pos[(sex, age)] = (x, y)
for a, b in ((("male", 30), ("female", 30)), (("male", 70), ("female", 50))):
    (x1, y1), (x2, y2) = pos[a], pos[b]
    ax.plot([x1, x2], [y1 - 0.27, y2 + 0.27], color=INK, lw=0.7, zorder=1)
ax.text(1.32, -0.72, "Run-adjusted age effect = [(M70 − F50) − (M30 − F30)] / 20 d", ha="center", va="center",
        fontsize=6)
ax.text(1.32, -1.05, "Unadjusted age effect = within-sex change across runs", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-4, dy_mm=0.5)

# ---------------------------------------------------------------- C: glia age t, two models
ax = style_axes(mm_axes(fig, 13, 11, 36, 36))
d = focal[(focal["tissue"] == "head") & (focal["cell_type"] == "glial cell")]
ax.scatter(d["t_A"], d["t_B"], s=1.2, lw=0, color=PAL["mid"], rasterized=True, zorder=1)
lim = float(np.ceil(max(d["t_A"].abs().max(), d["t_B"].abs().max()) / 5) * 5)
ax.plot([-lim, lim], [-lim, lim], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
for g, dy in (("lncRNA:roX1", -1.6), ("lncRNA:roX2", 1.4)):
    row = d[d["gene"] == g].iloc[0]
    ax.scatter([row["t_A"]], [row["t_B"]], s=10, color=PAL["magenta"], lw=0, zorder=3)
    ax.text(row["t_A"] + 0.8, row["t_B"] + dy, gene(g.split(":")[1]), fontsize=6, va="center")
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ticks = np.arange(-lim + 5 * (lim % 10 == 5), lim + 1, 10)
ax.set_xticks(ticks)
ax.set_yticks(ticks)
ax.set_xlabel("Age t, age + sex")
ax.set_ylabel("Age t, age + sex + run")
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------------------------------------------------------------- D: roX1 age t in every cell type
ax = style_axes(mm_axes(fig, 63, 11, 30, 36))
r1 = rox[rox["gene"] == "lncRNA:roX1"]
for t in r1.itertuples():
    ax.plot([0, 1], [t.t_A, t.t_B], color=PAL["mid"], lw=0.5, zorder=1)
ax.scatter(np.zeros(len(r1)), r1["t_A"], s=7, color=PAL["blue"], lw=0, zorder=2)
ax.scatter(np.ones(len(r1)), r1["t_B"], s=7, color=PAL["magenta"], lw=0, zorder=2)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xlim(-0.35, 1.35)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Age + sex", "+ run"])
ax.set_ylabel(f"{gene('roX1')} age t")
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------------------------------------------------------- E: sex contrast by age, head and body
W = sc.pivot_table(index=["tissue", "cell_type"], columns="age", values="median_abs_t").dropna()
ymax = float(np.ceil(W.values.max() * 2) / 2)
for k, (tis, same, x0) in enumerate((("head", 30, 112), ("body", 70, 143))):
    ax = style_axes(mm_axes(fig, x0, 11, 24, 36))
    w = W.loc[tis]
    for ct, row in w.iterrows():
        ax.plot([30, 50, 70], row[[30, 50, 70]].values, color=PAL["mid"], lw=0.6, marker="o", ms=2,
                mfc=PAL["ink2"], mec="none", zorder=2)
    run = RUN[(tis, "male", same)]
    ax.axvspan(same - 6, same + 6, color=RUNC[run], lw=0, zorder=0)
    ax.set_xlim(22, 78)
    ax.set_ylim(0.5, ymax)
    ax.set_xticks([30, 50, 70])
    ax.set_xlabel(f"Age (d), {tis}")
    if k == 0:
        ax.set_ylabel("Male vs female, median |t|")
        panel_letter(fig, ax, "E", dx_mm=-10)
    else:
        ax.set_yticklabels([])

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
