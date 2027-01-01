"""Figure 1: alleles that raise NAPRT raise 1-ribosyl-imidazoleacetate (IAA-R), most strongly in spinal fluid, modestly
lower imidazoleacetate in GCKD plasma and urine, and show no clear effect on the methylated imidazoleacetates; the IAA-R
association profile across the locus follows the NAPRT eQTL profile.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to the site.
"""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

from common import HERE, RESULTS, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
import figstyle as fs  # noqa: E402

PAL = fs.PAL
C_IAAR, C_IAA, C_METH, C_GENE = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["violet"]
N = json.load(open(HERE / "numbers.json"))
lead = pd.read_csv(RESULTS / "lead_table.tsv", sep="\t").set_index("stem")
reg = pd.read_csv(RESULTS / "region_plot.tsv", sep="\t")
genes = pd.read_csv(RESULTS / "genes_region.tsv", sep="\t")
pts = pd.read_csv(RESULTS / "zprofile_points.tsv", sep="\t")
zp = pd.read_csv(RESULTS / "zprofile.tsv", sep="\t")

fig = fs.new_figure(112)

# ------------------------------------------------------------------ (A) schematic of the two reactions
ax = fs.mm_axes(fig, 2, 60, 58, 50)
ax.set_xlim(0, 58)
ax.set_ylim(0, 50)
ax.axis("off")


def box(x, y, w, h, text, dashed=False, fc="white"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=fs.INK, lw=0.5,
                                ls=(0, (2, 1.5)) if dashed else "-"))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6, linespacing=1.15)


def arrow(x0, y0, x1, y1, dashed=False, color=fs.INK):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=color,
                                 ls=(0, (2, 1.5)) if dashed else "-", shrinkA=0, shrinkB=0))


box(0.5, 38, 17, 8, "nicotinate")
box(40, 38, 17.5, 8, "nicotinate\nmononucleotide")
arrow(18, 42, 39.5, 42)
ax.text(28.7, 44.2, f"{fs.gene('NAPRT')}", ha="center", va="bottom", fontsize=6)
ax.text(28.7, 39.8, "PRPP + ATP", ha="center", va="top", fontsize=6)
box(0.5, 16, 17, 8, "imidazole-\nacetate", fc=PAL["blue_light"])
box(40, 16, 17.5, 8, "IAA-ribotide", dashed=True)
arrow(18, 20, 39.5, 20, dashed=True)
ax.text(28.7, 22.2, f"{fs.gene('NAPRT')}?", ha="center", va="bottom", fontsize=6)
ax.text(28.7, 17.8, "PRPP + ATP", ha="center", va="top", fontsize=6)
box(40, 1, 17.5, 8, "IAA-riboside\n(IAA-R)", fc=PAL["magenta_light"])
arrow(48.75, 15.6, 48.75, 9.4)
ax.text(29, 31, "EC 6.3.4.21 (known)", ha="center", va="center", fontsize=6)
ax.text(20, 5, "EC 6.3.4.8,\nno gene", ha="center", va="center", fontsize=6)
fs.panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-2)

# ------------------------------------------------------------------ (B) effect of rs10094377-C across studies
ax = fs.mm_axes(fig, 85, 60, 30, 49)
rows = [("csf_iaar", "Spinal fluid"), ("brain_iaar", "Brain"), ("clsa_iaar", "Plasma, CLSA"),
        ("sing_iaar", "Plasma, Singapore"), ("gckdp_iaar", "Plasma, GCKD"), ("gckdu_iaar", "Urine, GCKD"),
        ("knighteur_iaar", "Plasma, Knight EUR"), ("knightafr_iaar", "Plasma, Knight AFR"),
        (None, ""),
        ("gckdp_iaa", "Plasma, GCKD"), ("gckdu_iaa", "Urine, GCKD"),
        ("brain_iaa", "Brain"), (None, ""),
        ("meth", "Methyl-IAAs (12)")]
y = np.arange(len(rows))[::-1].astype(float)
for (stem, lab), yy in zip(rows, y):
    if stem is None:
        continue
    if stem == "meth":
        m = lead[lead.metabolite.str.startswith("1-methyl")]
        ax.plot(m.z_C, np.full(len(m), yy) + np.linspace(-0.25, 0.25, len(m)), "o", ms=2.2, color=C_METH,
                mec="none")
        continue
    z = lead.loc[stem, "z_C"]
    col = C_IAAR if lead.loc[stem, "metabolite"] == "IAA-R" else C_IAA
    ax.plot([0, z], [yy, yy], color=col, lw=0.8)
    ax.plot([z], [yy], "o", ms=3.2, color=col, mec="none")
ax.axvline(0, color=fs.INK, lw=0.4)
for v in (-1.96, 1.96):
    ax.axvline(v, color=PAL["mid"], lw=0.4, ls=(0, (2, 1.5)))
ax.set_yticks(y[[i for i, r in enumerate(rows) if r[0] is not None]])
ax.set_yticklabels([r[1] for r in rows if r[0] is not None])
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.set_xlim(-6, 26)
ax.set_xticks([0, 10, 20])
ax.set_xlabel("z, rs10094377-C")
ax.text(25.5, y[0] + 0.9, "IAA-R", ha="right", va="center", fontsize=6)
ax.text(25.5, y[[r[0] for r in rows].index("gckdp_iaa")] + 0.9, "imidazoleacetate", ha="right", va="center",
        fontsize=6)
ax.text(25.5, y[[r[0] for r in rows].index("meth")] + 0.9, "controls", ha="right", va="center", fontsize=6)
fs.style_axes(ax)
fs.panel_letter(fig, ax, "B", dx_mm=-29, dy_mm=-1)

# ------------------------------------------------------------------ (C) regional association, spinal-fluid IAA-R
XLO, XHI = 143.50, 143.70
ax = fs.mm_axes(fig, 129, 77, 41, 32)
r = reg[(reg.pos / 1e6).between(XLO, XHI)]
# variants without an LD value (mostly indels, skipped by the LD step) are drawn as open gray circles
r_na = r[r.r2_lead.isna()]
r = r[r.r2_lead.notna()]
r = r.iloc[np.argsort(r.r2_lead.values)]
cmap = fs.matplotlib.colors.LinearSegmentedColormap.from_list(
    "ld", [PAL["light"], PAL["blue_light"], PAL["blue"], PAL["blue_dark"]])
ax.scatter(r_na.pos / 1e6, r_na.mlog10p, s=4, facecolors="none", edgecolors=PAL["mid"], lw=0.35)
sc = ax.scatter(r.pos / 1e6, r.mlog10p, c=r.r2_lead, cmap=cmap, vmin=0, vmax=1, s=3, lw=0)
top = reg.loc[reg.rsid == "rs10094377"].iloc[0]
ax.plot([top.pos / 1e6], [top.mlog10p], "D", ms=3.5, color=C_IAAR, mec="white", mew=0.4)
ax.set_xlim(XLO, XHI)
ax.set_ylim(0, 145)
ax.set_ylabel("−log10 P, spinal-fluid IAA-R")
ax.set_xticks([143.55, 143.6, 143.65])
ax.set_xticklabels([])
fs.style_axes(ax)
fs.panel_letter(fig, ax, "C", dx_mm=-10, dy_mm=-1)
cax = fs.mm_axes(fig, 132, 104, 10, 1.6)
cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
cb.set_ticks([0, 1])
cb.ax.tick_params(labelsize=5.5, length=1.5, pad=1)
cb.outline.set_linewidth(0.4)
cax.text(0.5, -3.2, "r² with lead", transform=cax.transAxes, ha="center", va="top", fontsize=5.5)
# gene track: three lanes, labels placed by hand because the four central genes lie within 35 kb
gx = fs.mm_axes(fig, 129, 61, 41, 15)
gx.set_xlim(XLO, XHI)
gx.set_ylim(0, 3.6)
LANE = {"NAPRT": 2.6, "PYCR3": 2.6, "EEF1D": 1.5, "TIGD5": 0.4}
LAB = {"NAPRT": (143.555, "right"), "PYCR3": (143.622, "left"), "EEF1D": (143.565, "right"),
       "TIGD5": (143.612, "left")}
for g in genes.itertuples():
    if g.end / 1e6 < XLO or g.start / 1e6 > XHI or g.gene not in LANE:
        continue
    yy = LANE[g.gene]
    col = C_GENE if g.gene == "NAPRT" else (PAL["ink2"] if g.gene in ("TIGD5", "PYCR3") else PAL["mid"])
    x0, x1 = max(g.start / 1e6, XLO), min(g.end / 1e6, XHI)
    gx.add_patch(Rectangle((x0, yy - 0.2), x1 - x0, 0.4, fc=col, ec="none"))
    if g.gene in LAB:
        xl, ha = LAB[g.gene]
        if g.gene == "ZNF623":
            gx.text((x0 + x1) / 2, yy + 0.32, fs.gene(g.gene), ha="center", va="bottom", fontsize=5.5)
        else:
            xe = x0 if ha == "right" else x1
            gx.plot([xe, xl], [yy, yy], color=PAL["mid"], lw=0.4)
            gx.text(xl + (-0.002 if ha == "right" else 0.002), yy, fs.gene(g.gene), ha=ha, va="center",
                    fontsize=5.5)
gx.axvline(top.pos / 1e6, color=C_IAAR, lw=0.5, ls=(0, (2, 1.5)))
gx.set_yticks([])
gx.set_xlabel("chr8 position (Mb)")
gx.set_xticks([143.55, 143.6, 143.65])
fs.style_axes(gx)
gx.spines["left"].set_visible(False)

# ------------------------------------------------------------------ (D) z-profile: IAA-R against the NAPRT eQTL
ax = fs.mm_axes(fig, 12, 10, 38, 38)
p = pts.dropna(subset=["z_eqtl_NAPRT"])
ax.scatter(p.z_eqtl_NAPRT, p.z_iaar_csf, s=3, lw=0, color=C_IAAR, alpha=0.8)
ax.axhline(0, color=PAL["mid"], lw=0.4)
ax.axvline(0, color=PAL["mid"], lw=0.4)
ax.set_xlabel(f"z, {fs.gene('NAPRT')} eQTL (blood)")
ax.set_ylabel("z, spinal-fluid IAA-R")
ax.set_xlim(-115, 115)
ax.set_ylim(-28, 28)
fs.style_axes(ax)
fs.panel_letter(fig, ax, "D", dx_mm=-10, dy_mm=-1)

# ------------------------------------------------------------------ (E) the same correlation for every gene
ax = fs.mm_axes(fig, 72, 10, 28, 38)
d = zp[(zp.trait == "csf_iaar") & (zp.n_snps >= 10)].sort_values("r", ascending=False).reset_index(drop=True)
d["label"] = d.gene.replace({"NAPRT1": "NAPRT", "PYCRL": "PYCR3"})
d = d[d.label.str.match(r"^[A-Z0-9]+$")].head(8).reset_index(drop=True)
yy = np.arange(len(d))[::-1]
cols = [C_GENE if g == "NAPRT" else (PAL["ink2"] if g in ("TIGD5", "PYCR3") else PAL["mid"]) for g in d.label]
ax.barh(yy, d.r, color=cols, height=0.7)
ax.set_yticks(yy)
ax.set_yticklabels([fs.gene(g) for g in d.label])
for y_, n_ in zip(yy, d.n_snps):
    ax.text(1.02, y_, f"{n_:,}", va="center", ha="left", fontsize=5.5)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xlabel("r with IAA-R z profile")
fs.style_axes(ax)
fs.panel_letter(fig, ax, "E", dx_mm=-14, dy_mm=-1)

# ------------------------------------------------------------------ (F) per-allele effect in SD units by fluid
ax = fs.mm_axes(fig, 136, 10, 34, 38)
rows_f = [("csf_iaar", "Spinal fluid"), ("brain_iaar", "Brain"), ("clsa_iaar", "Plasma, CLSA"),
          ("gckdp_iaar", "Plasma, GCKD"), ("knighteur_iaar", "Plasma, Knight EUR"), ("sing_iaar", "Plasma, Singapore"),
          ("gckdu_iaar", "Urine, GCKD")]
yy = np.arange(len(rows_f))[::-1]
vals = [lead.loc[s, "std_effect"] for s, _ in rows_f]
ax.barh(yy, vals, color=[C_IAAR if s in ("csf_iaar", "brain_iaar") else PAL["magenta_light"] for s, _ in rows_f],
        height=0.7)
ax.set_yticks(yy)
ax.set_yticklabels([lab for _, lab in rows_f])
ax.set_xlabel("IAA-R per C allele (SD)")
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
fs.style_axes(ax)
fs.panel_letter(fig, ax, "F", dx_mm=-26, dy_mm=-1)

fs.audit_text(fig)
out = HERE / "figures" / "fig1"
fs.save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("fig1 written")
