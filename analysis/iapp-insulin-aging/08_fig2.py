"""Figure 2: IAPP/INS RNA against age across cohorts and platforms, and the HumanIslets isolation-year and protein checks.

Reads results/gtex_models.tsv, results/islet_bulk_models.tsv, results/atlas_models.tsv, results/humanislets_main.tsv,
and results/humanislets_followup.tsv. Writes figures/fig2.{pdf,png} and copies fig2.png to
site/assets/figures/iapp-insulin-aging/.
"""
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
SITE = A.parents[1] / "site" / "assets" / "figures" / "iapp-insulin-aging"
gt = pd.read_csv(RES / "gtex_models.tsv", sep="\t").rename(columns={"beta_per_decade": "beta"})
ib = pd.read_csv(RES / "islet_bulk_models.tsv", sep="\t")
at = pd.read_csv(RES / "atlas_models.tsv", sep="\t").rename(columns={"beta_per_decade": "beta"})
hm = pd.read_csv(RES / "humanislets_main.tsv", sep="\t").set_index("analysis")
hf = pd.read_csv(RES / "humanislets_followup.tsv", sep="\t").set_index("analysis")
C_SEQ, C_SC, C_ARR = PAL["magenta"], PAL["violet"], PAL["mid"]
RATIO = f"{gene('IAPP')}/{gene('INS')}"


def one(df, **kw):
    r = df
    for k, v in kw.items():
        r = r[r[k] == v]
    if len(r) != 1:
        raise RuntimeError(f"expected one row for {kw}, got {len(r)}")
    return r.iloc[0]


def hi(label, table=hm):
    if label not in table.index:
        raise RuntimeError(f"missing HumanIslets row {label}")
    return table.loc[label]


rows = []  # (label, n, beta, lo, hi, colour, indent)
r = one(gt, model="base", feature="IAPP/INS"); rows.append(("GTEx pancreas", r.n, r.beta, r.ci_lo, r.ci_hi, C_SEQ, 0))
r = one(gt, model="center_year", feature="IAPP/INS"); rows.append(("+ center, batch year", r.n, r.beta, r.ci_lo, r.ci_hi, C_SEQ, 1))
r = one(ib, dataset="GSE152111", feature="IAPP/INS", term="age10", subset="all"); rows.append(("GSE152111 islets", r.n, r.beta, r.ci_lo, r.ci_hi, C_SEQ, 0))
r = one(ib, dataset="GSE152111", feature="IAPP/INS", term="age10", subset="adults"); rows.append(("adults", r.n, r.beta, r.ci_lo, r.ci_hi, C_SEQ, 1))
for lab, key, ind in [("HumanIslets islets", "all RNA", 0), ("2019 isolations", "2019", 1), ("other years", "non-2019", 1)]:
    r = hi(f"SLOPE log2 IAPP/INS per decade, {key}")
    rows.append((lab, r.n, r.estimate, r.lo, r.hi, C_SEQ, ind))
for lab, key, ind in [("Atlas beta cells", "base", 0), ("+ center", "center", 1), ("no type 2 diabetes", "no_t2d", 1)]:
    r = one(at, model=key, feature="IAPP_INS"); rows.append((lab, r.n, r.beta, r.ci_lo, r.ci_hi, C_SC, ind))
for ds in ["GSE50398", "GSE76894"]:
    r = one(ib, dataset=ds, feature="IAPP/INS", term="age10", subset="all")
    # GSE50398 is the SuperSeries; its GPL6244 matrix holds the 89 arrays of SubSeries GSE50397
    rows.append((f"{ {'GSE50398': 'GSE50397'}.get(ds, ds)} islets", r.n, r.beta, r.ci_lo, r.ci_hi, C_ARR, 0))
groups = [("Pancreas RNA-seq", 0, 2), ("Islet RNA-seq", 2, 7), ("Beta-cell single-cell RNA-seq", 7, 10),
          ("Islet microarrays", 10, 12)]

fig = new_figure(height_mm=104)

# A. Forest of slopes per decade.
ax = mm_axes(fig, 26, 10, 62, 88)
style_axes(ax)
ypos, y = [], 0.0
for gname, a, b in groups:
    y -= 0.5
    ax.text(-1.62, y, gname, ha="left", va="center", fontsize=6.5, color=INK, style="italic")
    y -= 1.0
    for i in range(a, b):
        ypos.append(y)
        y -= 1.0
for (lab, n, be, lo, hi_, c, ind), yy in zip(rows, ypos):
    ax.plot([lo, hi_], [yy, yy], color=c, lw=1.0, zorder=2)
    ax.scatter([be], [yy], s=11, color=c, lw=0, zorder=3)
    ax.text(-1.62 + 0.08 * ind, yy, lab, ha="left", va="center", fontsize=6, color=INK)
    ax.text(0.66, yy, f"{int(n)}", ha="right", va="center", fontsize=6, color=INK)
ax.text(0.66, 0.0, "Donors", ha="right", va="center", fontsize=6, color=INK)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_xlim(-1.1, 0.4)
ax.set_xticks([-1.0, -0.5, 0])
ax.set_xticklabels(["−1.0", "−0.5", "0"])
ax.set_ylim(y + 0.3, 0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel(f"Change in {RATIO} per decade (log2)")
panel_letter(fig, ax, "A", dx_mm=-24)

# B. HumanIslets: partial correlations with age by isolation year, IAPP/INS and IAPP against four beta-cell genes.
ax = mm_axes(fig, 128, 62, 40, 36)
style_axes(ax)
sets = [("All", "all RNA donors", "all"), ("2019", "2019", "2019"), ("Other\nyears", "other", "non-2019")]
for k, (lab, mkey, fkey) in enumerate(sets):
    a = hi(f"RNA IAPP/INS vs age, all RNA donors") if mkey == "all RNA donors" else hi(f"YEAR allRNA {mkey}: RNA")
    b = hi(f"iapp_vs_panel vs age, {fkey}", hf)
    for dx, rr, c in [(-0.14, a, C_SEQ), (0.14, b, PAL["sage"])]:
        ax.plot([k + dx, k + dx], [rr.lo, rr.hi], color=c, lw=1.0, zorder=2)
        ax.scatter([k + dx], [rr.estimate], s=11, color=c, lw=0, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s[0] for s in sets], fontsize=6)
ax.set_xlim(-0.5, len(sets) - 0.5)
ax.set_ylim(-0.85, 0.45)
ax.set_ylabel("Partial correlation with age")
ax.scatter([], [], s=11, color=C_SEQ, label=f"{RATIO}")
ax.scatter([], [], s=11, color=PAL["sage"], label=f"{gene('IAPP')}/four beta-cell genes")
ax.legend(loc="upper left", fontsize=6, frameon=False, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-12)

# C. HumanIslets paired RNA and protein (90 donors): age, and the type 2 diabetes check of each assay.
ax = mm_axes(fig, 128, 13, 40, 34)
style_axes(ax)
items = [("Age", hi("PAIRED RNA IAPP/INS vs age"), hi("PAIRED protein IAPP/INS vs age")),
         ("Type 2\ndiabetes", hi("ASSAY T2D vs RNA ratio (paired)"), hi("ASSAY T2D vs protein ratio (paired)"))]
for k, (lab, rr_rna, rr_prot) in enumerate(items):
    for dx, rr, c in [(-0.14, rr_rna, C_SEQ), (0.14, rr_prot, PAL["dusty_dark"])]:
        ax.plot([k + dx, k + dx], [rr.lo, rr.hi], color=c, lw=1.0, zorder=2)
        ax.scatter([k + dx], [rr.estimate], s=11, color=c, lw=0, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_xticks(range(len(items)))
ax.set_xticklabels([s[0] for s in items], fontsize=6)
ax.set_xlim(-0.5, len(items) - 0.5)
ax.set_ylim(-0.6, 0.45)
ax.set_ylabel(f"Partial correlation of {RATIO}")
ax.scatter([], [], s=11, color=C_SEQ, label="RNA")
ax.scatter([], [], s=11, color=PAL["dusty_dark"], label="Protein")
ax.legend(loc="upper right", fontsize=6, frameon=False, handletextpad=0.2, borderaxespad=0.1, ncol=2,
          columnspacing=0.8)
panel_letter(fig, ax, "C", dx_mm=-12)

audit_text(fig)
(A / "figures").mkdir(exist_ok=True)
save(fig, str(A / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig2.png", SITE / "fig2.png")
print("fig2 written")
