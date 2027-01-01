#!/usr/bin/env python3
"""Figure 2: tumors of prostate, colon and stomach do not exceed the normal tissue beside them in EDB share or amount,
unlike tumors of organs where tumor-preferred EDB inclusion was reported; EDB RNA amount by organ and in arteries.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import shutil
from common import *

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402

NUM = json.load(open(HERE / "numbers.json"))
s, art = NUM["shares"], NUM["arteries"]
PR = pd.read_csv(RES / "paired_by_type.tsv", sep="\t")
C_T, C_N, C_O, C_G = PAL["blue"], PAL["magenta"], PAL["mid"], PAL["ink2"]
NAME = {"PRAD": "Prostate", "COAD": "Colon", "STAD": "Stomach", "BLCA": "Bladder", "UCEC": "Endometrium",
        "BRCA": "Breast", "LIHC": "Liver", "HNSC": "Head and neck", "KIRP": "Kidney, papillary", "ESCA": "Esophagus",
        "KIRC": "Kidney, clear cell", "LUAD": "Lung, adenocarcinoma", "LUSC": "Lung, squamous", "THCA": "Thyroid",
        "KICH": "Kidney, chromophobe"}
THREE = ["PRAD", "COAD", "STAD"]
DG = s["paired_summary"]["dg_types_tested"]
col = lambda p: C_N if p in THREE else (C_T if p in DG else C_O)

fig = new_figure(66)
PR = PR.sort_values("median_diff", ascending=False).reset_index(drop=True)
y = np.arange(len(PR))

# ------------------------------------------------------------------ (A) paired share difference
ax = mm_axes(fig, 30, 11, 30, 50)
style_axes(ax)
for yi, r in zip(y, PR.itertuples()):
    ax.plot([0, r.median_diff * 100], [yi, yi], color=PAL["light"], lw=1.6, zorder=1, solid_capstyle="butt")
    ax.scatter([r.median_diff * 100], [yi], s=14, color=col(r.project), lw=0, zorder=3)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(y)
ax.set_yticklabels([f"{NAME[p]} ({n})" for p, n in zip(PR.project, PR.n_pairs)])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(PR) - 0.4, -0.6)
ax.set_xlim(-15, 22)
ax.set_xticks([-10, 0, 10, 20])
ax.set_xlabel("Tumor minus adjacent normal,\nEDB share (points)")
panel_letter(fig, ax, "A", dx_mm=-28)

# ------------------------------------------------------------------ (B) paired amount, fold
ax = mm_axes(fig, 66, 11, 28, 50)
style_axes(ax)
fold = 2 ** PR.median_rpm_log2_ratio
for yi, (p, f) in enumerate(zip(PR.project, fold)):
    ax.plot([1, f], [yi, yi], color=PAL["light"], lw=1.6, zorder=1, solid_capstyle="butt")
    ax.scatter([f], [yi], s=14, color=col(p), lw=0, zorder=3)
ax.axvline(1, color=INK, lw=0.5)
ax.set_xscale("log")
ax.set_xlim(0.3, 100)
ax.set_xticks([0.3, 1, 3, 10, 30, 100])
ax.set_xticklabels(["0.3", "1", "3", "10", "30", "100"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_yticks(y)
ax.set_yticklabels([])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(PR) - 0.4, -0.6)
ax.set_xlabel("Tumor / adjacent normal,\nEDB RNA amount (fold)")
panel_letter(fig, ax, "B", dx_mm=-4)

# ------------------------------------------------------------------ (C) EDB RNA amount by group, with arteries
ax = mm_axes(fig, 128, 11, 40, 50)
style_axes(ax)
so, a = s["same_organ"], s["amount"]
items = [("GTEx prostate", a["Prostate"]["rpm"], C_N, True), ("TCGA prostate, adjacent", so["PRAD"]["adjacent_rpm"], C_N, False),
         ("TCGA prostate tumors", so["PRAD"]["tumor_rpm"], C_T, True),
         ("GTEx transverse colon", a["Colon - Transverse"]["rpm"], C_N, True),
         ("TCGA colon, adjacent", so["COAD"]["adjacent_rpm"], C_N, False),
         ("TCGA colon tumors", so["COAD"]["tumor_rpm"], C_T, True),
         ("GTEx stomach", a["Stomach"]["rpm"], C_N, True), ("TCGA stomach, adjacent", so["STAD"]["adjacent_rpm"], C_N, False),
         ("TCGA stomach tumors", so["STAD"]["tumor_rpm"], C_T, True)]
arts = [("Artery - Aorta", "GTEx aorta"), ("Artery - Coronary", "GTEx coronary artery"),
        ("Artery - Tibial", "GTEx tibial artery")]
for t, lab in arts:
    items.append((lab, art[t]["no plaque noted"]["median_rpm"], C_G, True))
yy = np.arange(len(items))
DY = 0.17   # artery rows: no plaque noted just above the row line and plaque noted just below, so neither hides the other
art_labs = {lab for _, lab in arts}
for yi, (lab, v, c, filled) in zip(yy, items):
    ax.scatter([v], [yi - DY if lab in art_labs else yi], s=14, facecolor=c if filled else "white", edgecolor=c,
               lw=0.8, zorder=3)
for k, (t, lab) in enumerate(arts):     # plaque noted: open marker on the same row
    ax.scatter([art[t]["plaque noted"]["median_rpm"]], [len(items) - 3 + k + DY], s=14, facecolor="white",
               edgecolor=C_G, lw=0.8, zorder=3, label="plaque" if k == 0 else None)
ax.scatter([], [], s=14, color=C_G, lw=0, label="no plaque")
h, l = ax.get_legend_handles_labels()
ax.legend(h[::-1], l[::-1], loc="upper right", bbox_to_anchor=(1.02, 0.9), fontsize=6)
for v in (s["lead"]["median_rpm"], s["tumor_types"]["median_of_type_median_rpm"]):
    ax.axvline(v, color=C_G, lw=0.7, ls=(0, (4, 3)), zorder=1)
ax.set_xscale("log")
ax.set_xlim(0.3, 60)
ax.set_xticks([0.3, 1, 3, 10, 30])
ax.set_xticklabels(["0.3", "1", "3", "10", "30"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_yticks(yy)
ax.set_yticklabels([i[0] for i in items])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(items) - 0.4, -0.6)
ax.set_xlabel("EDB inclusion reads per million\njunction reads, median")
panel_letter(fig, ax, "C", dx_mm=-31)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
