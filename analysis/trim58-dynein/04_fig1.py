"""Step 4: Figure 1 (reads results/ and numbers.json; seconds). Writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle, Circle, Ellipse

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, FIG, RES, SITE, se_from_beta_log10p  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, gene, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

C_MS, C_OL, C_SO = PAL["blue"], PAL["sage"], PAL["magenta"]
C_DYN, C_OTH, C_TRIM = PAL["magenta"], PAL["mid"], PAL["violet"]


def t(name):
    return pd.read_csv(RES / name, sep="\t", dtype={"chr": str})


def ci(beta, log10p):
    se = se_from_beta_log10p(beta, log10p)
    return beta - 1.959964 * se, beta + 1.959964 * se


fig = new_figure(height_mm=122)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 4, 70, 62, 46)
ax.set_xlim(0, 100); ax.set_ylim(0, 74); ax.axis("off")
UP = json.load(open(A / "numbers.json"))["trim58_uniprot"]  # domain boundaries parsed from UniProt Q8NG06
L = float(UP["length"])
x0, x1, yb = 4, 96, 60
sc = lambda aa: x0 + (x1 - x0) * aa / L
ax.add_patch(Rectangle((x0, yb - 1.2), x1 - x0, 2.4, fc=PAL["light"], ec="none"))
for (s, e, lab) in [(*UP["ring"], "RING"), (*UP["bbox"], "B-box"), (*UP["coiled_coil"], "CC"),
                    (*UP["pry_spry"], "PRY-SPRY")]:
    ax.add_patch(FancyBboxPatch((sc(s), yb - 3.2), sc(e) - sc(s), 6.4, boxstyle="round,pad=0,rounding_size=1.2",
                                fc=PAL["violet_light"] if lab != "PRY-SPRY" else PAL["violet_mid"], ec="none"))
    ax.text((sc(s) + sc(e)) / 2, yb + 5.2, lab, ha="center", va="bottom", fontsize=6)
xv = sc(UP["rs1339847_residue"])
ax.plot([xv, xv], [yb - 3.2, yb - 7.5], color=INK, lw=0.6)
ax.plot([xv], [yb - 7.5], marker="v", ms=3.2, color=INK)
ax.text(xv - 2, yb - 7.5, f"V{UP['rs1339847_residue']}I (rs1339847-A)", ha="right", va="center", fontsize=6)
ax.text(x0, yb + 12.5, "TRIM58 (E3 ubiquitin ligase)", ha="left", va="bottom", fontsize=6)
# dynein motor cartoon: two heads, stalks, light chains
cx, cy = 20, 22
for dx in (-5.5, 5.5):
    ax.add_patch(Circle((cx + dx, cy + 6), 5.0, fc=PAL["magenta_light"], ec=C_DYN, lw=0.6))
ax.plot([cx - 3, cx - 1], [cy + 1.5, cy - 7], color=C_DYN, lw=1.0)
ax.plot([cx + 3, cx + 1], [cy + 1.5, cy - 7], color=C_DYN, lw=1.0)
for dy in (-9, -12.5):
    ax.add_patch(Ellipse((cx, cy + dy), 7, 2.8, fc=C_DYN, ec="none"))
ax.text(cx + 6, cy - 11, "dynein-1", ha="left", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((sc(400), yb - 4), (cx + 11, cy + 12), arrowstyle="-|>", mutation_scale=6,
                             color=INK, lw=0.6))
ax.text(60, 40, "binds, ubiquitinates", ha="left", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((cx + 13, cy + 3), (58, cy + 3), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
ax.add_patch(Rectangle((60, cy - 2), 6, 10, fc=PAL["mid2"], ec="none"))
ax.text(69, cy + 3, "degraded", ha="left", va="center", fontsize=6)
ax.text(x0, 1, "A allele: six dynein-1 subunits higher in plasma", ha="left", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=-1)

# ------------------------------------------------------------------ B: six subunits, MS and same-donor assays
ms = t("lead_ms.tsv")
aff = t("lead_affinity.tsv")
order = ms.sort_values("BETA", ascending=True).gene.tolist()
ax = mm_axes(fig, 86, 72, 36, 42)
style_axes(ax)
ypos = {g: i for i, g in enumerate(order)}
for g, b, lo, hi in zip(ms.gene, ms.BETA, ms.lo, ms.hi):
    y = ypos[g] + 0.18
    ax.plot([lo, hi], [y, y], color=C_MS, lw=0.8, zorder=2)
    ax.plot([b], [y], "o", ms=3.4, color=C_MS, zorder=3)
for plat, col, mk, off in [("Olink", C_OL, "s", -0.08), ("SomaLogic", C_SO, "^", -0.3)]:
    a = aff[aff.platform == plat]
    for g, b, se in zip(a.gene, a["BETA.affinity"], a["SE.affinity"]):
        y = ypos[g] + off
        ax.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=col, lw=0.8, zorder=2)
        ax.plot([b], [y], mk, ms=3.0, mfc="white", mec=col, mew=0.8, zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order)
ax.set_ylim(-0.7, len(order) - 0.4)
ax.set_xlim(-0.5, 1.25)
ax.set_xticks([-0.5, 0, 0.5, 1.0])
ax.set_xlabel("Effect per A allele (s.d.)")
h = [ax.plot([], [], "o", color=C_MS, ms=3.4)[0], ax.plot([], [], "s", mfc="white", mec=C_OL, ms=3.0)[0],
     ax.plot([], [], "^", mfc="white", mec=C_SO, ms=3.0)[0]]
ax.legend(h, ["MS", "Olink", "SomaLogic"], loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=3, fontsize=6,
          handletextpad=0.1, columnspacing=0.6, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-17)

# ------------------------------------------------------------------ C: complex screen
scr = t("complex_screen.tsv")
s = scr[scr.background == "platelet"].copy()
s["mlp"] = -np.log10(s.P)
ax = mm_axes(fig, 135, 72, 33, 42)
style_axes(ax)
is_lead = (s.chr == "1") & (s.pos == 247875992)
is_arh = (s.chr == "3") & (s.pos == 56815721)
rng = np.random.default_rng(1)
jit = rng.uniform(-0.06, 0.06, len(s))
xx = np.log2(s.n_targets) + jit
ax.scatter(xx[~is_lead], s.mlp[~is_lead], s=9, color=C_OTH, lw=0, zorder=2)
ax.scatter(xx[is_lead], s.mlp[is_lead], s=16, color=C_DYN, lw=0, zorder=3)
thr = -np.log10(0.05 / s.n_tests.iloc[0])
ax.axhline(thr, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.annotate(gene("TRIM58"), (float(xx[is_lead].iloc[0]), float(s.mlp[is_lead].iloc[0])), xytext=(5, -2),
            textcoords="offset points", fontsize=6, va="center")
ax.annotate(gene("ARHGEF3"), (float(xx[is_arh].iloc[0]), float(s.mlp[is_arh].iloc[0])), xytext=(0, 8),
            textcoords="offset points", fontsize=6, ha="center")
ax.set_xticks([1, 2, 3, 4, 5]); ax.set_xticklabels(["2", "4", "8", "16", "32"])
ax.set_xlim(0.7, 5.4)
ax.set_ylim(0, 11.5)
ax.set_xlabel("Trans targets at the variant")
ax.set_ylabel("Best complex overlap, $-$log$_{10}$ P")
panel_letter(fig, ax, "C", dx_mm=-9)

# ------------------------------------------------------------------ D: TRIM58 site vs ARHGEF3 platelet locus
st = t("site_targets.tsv")
ax = mm_axes(fig, 13, 12, 30, 44)
style_axes(ax)
for i, site in enumerate(["TRIM58", "ARHGEF3"]):
    x = st[st.site == site]
    j = rng.uniform(-0.22, 0.22, len(x))
    ax.scatter(i + j[~x.dynein.values], x.beta_allele[~x.dynein.values], s=9, color=C_OTH, lw=0, zorder=2)
    ax.scatter(i + j[x.dynein.values], x.beta_allele[x.dynein.values], s=11, color=C_DYN, lw=0, zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_xticks([0, 1]); ax.set_xticklabels([gene("TRIM58") + "\nA allele", gene("ARHGEF3") + "\nT allele"])
ax.set_xlim(-0.55, 1.55)
ax.set_ylim(-0.55, 1.2)
ax.set_ylabel("Effect on each trans target (s.d.)")
h = [ax.scatter([], [], s=11, color=C_DYN, lw=0), ax.scatter([], [], s=9, color=C_OTH, lw=0)]
ax.legend(h, ["Dynein-1", "Other"], loc="upper right", fontsize=6, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-10)

# ------------------------------------------------------------------ E: other cohorts
ext = t("external.tsv")
ext = ext[ext.rsid.isin(["rs1339847", "rs4925753", "rs4925749"])].copy()
name = {"Dynein light chain roadblock-type 1 levels": "DYNLRB1", "DYHC1 protein level (protein group normalized intensity)": "DYNC1H1",
        "DYNC1H1 protein levels": "DYNC1H1", "DYNLT3 protein levels": "DYNLT3", "Dynein light chain Tctex-type 3 levels": "DYNLT3",
        "Dynein light chain Tctex-type 1 levels": "DYNLT1", "DCTN1 protein levels": "DCTN1"}
ext["prot"] = ext.trait.map(name)
assert ext.prot.notna().all(), ext.trait.tolist()
ext["coh"] = ext.cohort.str.replace(r" \(.*\)", "", regex=True).str.replace("UK Biobank", "UKB")
ext["lab"] = ext.prot + ", " + ext.coh
ext["is_dctn"] = ext.prot == "DCTN1"
ext = ext.sort_values(["is_dctn", "beta"], ascending=[False, True])
ext = pd.concat([ext[ext.is_dctn], ext[~ext.is_dctn]])
ax = mm_axes(fig, 79, 12, 32, 44)
style_axes(ax)
for i, (b, lp, rs, d) in enumerate(zip(ext.beta, ext.log10p, ext.rsid, ext.is_dctn)):
    lo, hi = ci(b, lp)
    col = C_OTH if d else C_DYN
    ax.plot([lo, hi], [i, i], color=col, lw=0.8)
    ax.plot([b], [i], "o", ms=3.4, mfc=col if rs == "rs1339847" else "white", mec=col, mew=0.8)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks(range(len(ext))); ax.set_yticklabels(ext.lab)
ax.set_ylim(-0.6, len(ext) - 0.4)
ax.set_xlim(-0.25, 1.1)
ax.set_xticks([0, 0.5, 1.0])
ax.set_xlabel("Effect per allele (study units)")
panel_letter(fig, ax, "E", dx_mm=-27)

# ------------------------------------------------------------------ F: the TRIM58-raising haplotype
ser = t("allelic_series.tsv")
ser = ser[ser.on_trim58_haplotype]
rows = []
for g in ["DYNLT3", "DYNC1LI2", "DYNC1I2", "DYNC1H1"]:
    x = ser[(ser["Protein coding gene"] == g)].iloc[0]
    rows.append((f"{g}, G&H", x.BETA, x.LOG10P, C_DYN))
for plat, lab in [("Olink", "TRIM58, G&H Olink"), ("MS", "TRIM58, G&H MS")]:
    x = ser[(ser["Protein coding gene"] == "TRIM58") & (ser.platform == plat)].iloc[0]
    rows.append((lab, x.BETA, x.LOG10P, C_TRIM))
e2 = t("external.tsv")
e2 = e2[e2.rsid == "rs10749636"]
x = e2[e2.trait.str.startswith("Dynein")].iloc[0]
rows.insert(0, ("DYNLRB1, Fenland", x.beta, x.log10p, C_DYN))
x = e2[e2.trait.str.startswith("TRIM58")].iloc[0]
rows.insert(1, ("TRIM58, UKB", x.beta, x.log10p, C_TRIM))
ax = mm_axes(fig, 139, 12, 29, 44)
style_axes(ax)
for i, (lab, b, lp, col) in enumerate(rows):
    lo, hi = ci(b, lp)
    ax.plot([lo, hi], [i, i], color=col, lw=0.8)
    ax.plot([b], [i], "o", ms=3.4, color=col)
ax.axhline(1.5, color=PAL["light"], lw=0.5)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.7, 0.8)
ax.set_xticks([-0.5, 0, 0.5])
ax.set_xlabel("Effect of TRIM58-raising allele")
panel_letter(fig, ax, "F", dx_mm=-26)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1.pdf, figures/fig1.png and the site copy")
