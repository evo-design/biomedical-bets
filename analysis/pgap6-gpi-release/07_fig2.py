"""Figure 2: most plasma signals sit in PGAP6, colocalize with PGAP6 more than with MRPL28, and recur in other cohorts.
Reads results/ only; writes figures/fig2.{pdf,png} and the site copy."""
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from scipy.stats import norm  # noqa: E402

from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site/assets/figures/pgap6-gpi-release"
LABEL = {"CNTN1": "Contactin-1", "CNTN3": "Contactin-3", "LYPD3": "LYPD3", "PRSS8": "Prostasin", "NCAM2": "NCAM2",
         "CFC1": "CFC1"}
COMMON_C, RARE_C = PAL["magenta"], PAL["blue"]
LO, HI = 360_000, 390_000
MARK = {"rs3830160": 369_092, "R567W": 374_277, "I310V": 376_432}

fig = new_figure(height_mm=66)

# ---- A: credible sets of the target proteins near PGAP6 ---------------------------------------------------------------
ot = pd.read_csv(RES / "ot_pqtl_sets.tsv", sep="\t")
var = pd.read_csv(RES / "ot_window_variants.tsv.gz", sep="\t")
genes = pd.read_csv(RES / "ot_genes.tsv", sep="\t")
rows = []
for p in ["CNTN1", "CNTN3", "LYPD3", "PRSS8", "NCAM2"]:
    for sig in ["common", "R567W"]:
        s = ot[(ot.protein == p) & (ot.signal == sig)]
        if len(s) == 1:
            rows.append((p, sig, s.credibleSetId.iloc[0]))
ax = mm_axes(fig, 20, 18, 52, 42)
style_axes(ax)
for k, (p, sig, cs) in enumerate(rows):
    v = var[var.credibleSetId == cs].copy()
    v["pos"] = v.variantId.str.split("_").str[1].astype(int)
    y = len(rows) - 1 - k
    ax.axhline(y, color=PAL["faint"], lw=0.5, zorder=0)
    ax.scatter(v.pos / 1e3, np.full(len(v), y), s=4 + 40 * v.posteriorProbability,
               color=COMMON_C if sig == "common" else RARE_C, lw=0, alpha=0.85, zorder=3)
for name, pos in MARK.items():
    ax.axvline(pos / 1e3, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)), zorder=1)
    ha = {"rs3830160": "right", "R567W": "right", "I310V": "left"}[name]
    ax.text(pos / 1e3 + {"center": 0, "right": -0.2, "left": 0.2}[ha], len(rows) - 0.3, name, ha=ha, va="bottom",
            fontsize=5.5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([f"{LABEL[p]}, {'common' if s == 'common' else 'R567W'}" for p, s, _ in rows[::-1]],
                   fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlim(LO / 1e3, HI / 1e3)
ax.set_ylim(-0.6, len(rows) + 0.4)
ax.set_xticklabels([])
panel_letter(fig, ax, "A", dx_mm=-18)
gx = mm_axes(fig, 20, 8, 52, 8)
gx.set_xlim(LO / 1e3, HI / 1e3)
gx.set_ylim(0, 2)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
for _, g in genes[(genes.end > LO) & (genes.start < HI)].iterrows():
    c = PAL["blue_light"] if g.approvedSymbol == "PGAP6" else PAL["mid2"]
    y = 1.2 if g.approvedSymbol == "PGAP6" else 0.5
    gx.add_patch(Rectangle((max(g.start, LO) / 1e3, y - 0.22), (min(g.end, HI) - max(g.start, LO)) / 1e3, 0.44,
                           fc=c, ec="none"))
    gx.text((max(g.start, LO) + min(g.end, HI)) / 2e3, y, gene(g.approvedSymbol), ha="center", va="center",
            fontsize=5.5)
gx.set_xlabel("Chromosome 16 position (kb, GRCh38)")

# ---- B: CLPP with PGAP6 and MRPL28 QTLs ---------------------------------------------------------------------------
cl = pd.read_csv(RES / "ot_clpp.tsv", sep="\t")
order = [("CNTN1", "common"), ("CNTN1", "R567W"), ("CNTN3", "common"), ("LYPD3", "common"), ("LYPD3", "R567W"),
         ("PRSS8", "common"), ("PRSS8", "R567W"), ("NCAM2", "common"), ("NCAM2", "R567W"), ("CFC1", "common")]
ax = mm_axes(fig, 98, 12, 26, 48)
style_axes(ax)
for k, (p, sig) in enumerate(order):
    y = len(order) - 1 - k
    ax.axhline(y, color=PAL["faint"], lw=0.5, zorder=0)
    for g, c, mk, zo in [("PGAP6", PAL["blue"], "o", 4), ("MRPL28", PAL["mid"], "s", 3)]:
        r = cl[(cl.protein == p) & (cl.signal == sig) & (cl.qtl_gene == g)]
        if len(r) != 1:
            raise SystemExit(f"no CLPP for {p} {sig} {g}")
        ax.scatter(r.max_clpp, [y], s=10, color=c, marker=mk, lw=0, zorder=zo, alpha=0.9)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([f"{LABEL[p]}, {'common' if s == 'common' else 'R567W'}" for p, s in order[::-1]], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.03, 0.75)
ax.set_xlabel("Best CLPP with QTL")
ax.scatter([0.46], [3.5], s=10, color=PAL["blue"], marker="o", lw=0)
ax.text(0.5, 3.5, gene("PGAP6"), va="center", fontsize=5.5)
ax.scatter([0.46], [2.5], s=10, color=PAL["mid"], marker="s", lw=0)
ax.text(0.5, 2.5, gene("MRPL28"), va="center", fontsize=5.5)
ax.set_ylim(-0.6, len(order) - 0.4)
panel_letter(fig, ax, "B", dx_mm=-24)

# ---- C: contactin-1 in other cohorts ---------------------------------------------------------------------------------
rep = pd.read_csv(RES / "catalog_replication.tsv", sep="\t")
rep = rep[rep.protein == "CNTN1"].copy()
ps = pd.read_csv(RES / "plasma_scan.tsv", sep="\t")
z = float(ps[ps.protein == "CNTN1"].z_rs2071916.iloc[0])
ukb = -(norm.logsf(abs(z)) + np.log(2)) / np.log(10)
names = {"Pietzner M": "Fenland", "Png G": "Greek isolates", "Katz DH": "Black adults", "Gudjonsson A": "AGES-Reykjavik",
         "Thareja G": "Qatari adults", "Niu L": "Children"}
lab = ["UK Biobank"] + [names[a] for a in rep["FIRST AUTHOR"]]
vals = [ukb] + rep.PVALUE_MLOG.tolist()
ax = mm_axes(fig, 146, 12, 23, 48)
style_axes(ax)
y = np.arange(len(vals))[::-1]
ax.barh(y, vals, height=0.6, color=[PAL["magenta"]] + [PAL["magenta_light"]] * (len(vals) - 1), lw=0, zorder=3)
ax.set_xscale("log")
ax.set_xlim(3, 800)
ax.set_xticks([10, 100])
ax.set_xticklabels(["10", "100"])
ax.set_yticks(y)
ax.set_yticklabels(lab, fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("$-$log$_{10}$ P")
panel_letter(fig, ax, "C", dx_mm=-24)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
