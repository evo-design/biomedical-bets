"""Figure 1: NT5C P68L lowers orotidine in every fluid measured, leaves orotate, dihydroorotate and the measured
nucleosides unchanged, and shares its association peak with NT5C protein.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to the site.
"""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from common import HERE, RESULTS, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
import figstyle as fs  # noqa: E402

PAL = fs.PAL
C_OTD, C_OTA, C_PROT = PAL["magenta"], PAL["blue"], PAL["violet"]
N = json.load(open(HERE / "numbers.json"))
lead = pd.read_csv(RESULTS / "lead_table.tsv", sep="\t").set_index("stem")
prof = pd.read_csv(RESULTS / "region_profiles.tsv", sep="\t")
genes = pd.read_csv(RESULTS / "genes_region.tsv", sep="\t")
oto = pd.read_csv(RESULTS / "ot_orotidine_window.tsv", sep="\t")

fig = fs.new_figure(116)

# ------------------------------------------------------------------ (A) schematic
ax = fs.mm_axes(fig, 2, 60, 52, 54)
ax.set_xlim(0, 52)
ax.set_ylim(0, 50)
ax.axis("off")


def box(x, y, w, h, text, dashed=False, fc="white"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=fs.INK, lw=0.5,
                                ls=(0, (2, 1.5)) if dashed else "-"))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6, linespacing=1.15)


def arrow(x0, y0, x1, y1, dashed=False):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=fs.INK,
                                 ls=(0, (2, 1.5)) if dashed else "-", shrinkA=0, shrinkB=0))


box(1, 41, 20, 7, "dihydroorotate")
box(1, 27, 20, 7, "orotate", fc=PAL["blue_light"])
box(1, 13, 20, 7, "OMP")
box(1, 0.5, 20, 7, "UMP")
box(31, 13, 20, 7, "orotidine", fc=PAL["magenta_light"])
arrow(11, 40.6, 11, 34.4)
arrow(11, 26.6, 11, 20.4)
arrow(11, 12.6, 11, 7.9)
arrow(21.4, 16.5, 30.6, 16.5, dashed=True)
ax.text(26, 18.2, f"{fs.gene('NT5C')}?", ha="center", va="bottom", fontsize=6)
ax.text(12.6, 23.5, "UMPS", ha="left", va="center", fontsize=6)
ax.text(12.6, 10.2, "UMPS, blocked by allopurinol", ha="left", va="center", fontsize=6)
ax.text(41, 22.5, "lower in P68L carriers", ha="center", va="bottom", fontsize=6)
fs.panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-1)

# ------------------------------------------------------------------ (B) the P68L fingerprint
ax = fs.mm_axes(fig, 86, 60, 30, 54)
groups = [
    ("orotidine", [("clsa_otd", "Plasma, CLSA"), ("knighteur_otd", "Plasma, Knight ADRC"),
                   ("gckdp_otd", "Plasma, GCKD"), ("gckdu_otd", "Urine, GCKD"), ("csf_otd", "Spinal fluid"),
                   ("brain_otd", "Brain")], C_OTD),
    ("orotate", [("clsa_ota", "Plasma, CLSA"), ("knighteur_ota", "Plasma, Knight ADRC"),
                 ("gckdp_ota", "Plasma, GCKD"), ("gckdu_ota", "Urine, GCKD"), ("csf_ota", "Spinal fluid"),
                 ("brain_ota", "Brain")], C_OTA),
    ("dihydroorotate", [("clsa_dho", "Plasma, CLSA"), ("knighteur_dho", "Plasma, Knight ADRC"),
                        ("gckdp_dho", "Plasma, GCKD"), ("gckdu_dho", "Urine, GCKD")], PAL["dusty"]),
    ("nucleosides", [("clsa_urd", "Uridine, CLSA"), ("clsa_dur", "Deoxyuridine, CLSA"),
                     ("clsa_m5u", "5-Methyluridine, CLSA"), ("gckdp_urd", "Uridine, GCKD plasma"),
                     ("gckdp_dur", "Deoxyuridine, GCKD plasma"), ("gckdu_urd", "Uridine, GCKD urine")], PAL["mid"]),
]
y, ticks, labels, heads = 0.0, [], [], []
for gname, rows, col in groups:
    heads.append((y + 0.2, gname))
    y -= 1.0
    for stem, lab in rows:
        z = lead.loc[stem, "z_A"]
        ax.plot([0, z], [y, y], color=col, lw=0.8)
        ax.plot([z], [y], "o", ms=2.6, color=col, mec="none")
        ticks.append(y)
        labels.append(lab)
        y -= 1.0
    y -= 0.4
ax.axvline(0, color=fs.INK, lw=0.4)
for v in (-1.96, 1.96):
    ax.axvline(v, color=PAL["mid"], lw=0.4, ls=(0, (2, 1.5)))
ax.set_yticks(ticks)
ax.set_yticklabels(labels, fontsize=5.5)
ax.tick_params(axis="y", length=1.5, pad=1)
for yy, g in heads:
    ax.text(-44, yy - 0.35, g, ha="left", va="center", fontsize=6)
ax.set_ylim(y + 0.6, 0.6)
ax.set_xlim(-45, 5)
ax.set_xticks([-40, -20, 0])
ax.set_xlabel("z, P68L (A allele)")
fs.style_axes(ax)
fs.panel_letter(fig, ax, "B", dx_mm=-31, dy_mm=-1)

# ------------------------------------------------------------------ (C) orotidine and NT5C protein share a peak
XLO, XHI = 74.85, 75.55
cmap = LinearSegmentedColormap.from_list("ld", [PAL["light"], PAL["blue_light"], PAL["blue"], PAL["blue_dark"]])
ax = fs.mm_axes(fig, 132, 89, 38, 25)
ax2 = fs.mm_axes(fig, 132, 64, 38, 25)
for a, stem, lab in ((ax, "clsa_otd", "orotidine"), (ax2, "olink_nt5c", "NT5C protein")):
    d = prof[prof.stem == stem].copy()
    d = d.iloc[np.argsort(d.r2_P68L.fillna(0).values)]
    a.scatter(d.pos / 1e6, d.mlog10p, c=d.r2_P68L.fillna(0), cmap=cmap, vmin=0, vmax=1, s=2.5, lw=0)
    top = d[d.pos == 75131253]
    a.plot(top.pos / 1e6, top.mlog10p, "D", ms=3, color=PAL["magenta"], mec="white", mew=0.4)
    a.set_xlim(XLO, XHI)
    a.set_ylabel(f"−log10 P\n{lab}", linespacing=1.1)
    fs.style_axes(a)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax2.invert_yaxis()
ax2.set_xticks([74.9, 75.1, 75.3, 75.5])
ax2.set_xlabel("chr17 position (Mb)")
fs.panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=-1)

# ------------------------------------------------------------------ (D) orotidine credible sets on the haplotype
oh = oto[oto.on_haplotype].sort_values("lead_z").reset_index(drop=True)
names = {"Surendran P": "Surendran 2022", "Chen Y": "Chen 2023", "Hysi PG": "Hysi 2022", "Yin X": "Yin 2022",
         "Yang C": "Yang 2025", "Feofanova EV": "Feofanova 2023", "Schlosser P": "Schlosser 2023", "Wang C": "Wang 2024"}
lab = []
for r in oh.itertuples():
    t = r.traitFromSource.lower()
    where = "urine" if "urine" in t else "spinal fluid" if "cerebrospinal" in t else "brain" if "brain" in t else "blood"
    lab.append(f"{names[r.publicationFirstAuthor]}, {where}")
ax = fs.mm_axes(fig, 27, 10, 28, 34)
yy = np.arange(len(oh))[::-1]
ax.barh(yy, oh.lead_z, color=C_OTD, height=0.65)
ax.set_yticks(yy)
ax.set_yticklabels(lab, fontsize=5.5)
ax.axvline(0, color=fs.INK, lw=0.4)
ax.set_xlim(-62, 0)
ax.set_xticks([-60, -40, -20, 0])
ax.set_xlabel("orotidine z, lead variant")
fs.style_axes(ax)
fs.panel_letter(fig, ax, "D", dx_mm=-25, dy_mm=1)

# ------------------------------------------------------------------ (E) NT5C protein on two platforms
prot = [("Olink, UK Biobank", lead.loc["olink_nt5c", "z_A"]),
        ("SomaScan, Fenland", N["ot_nt5c_protein_lead_z_GCST_GCST90248742"]),
        ("SomaScan, INTERVAL", N["ot_nt5c_protein_lead_z_Sun_2018_qts000035_qtd000584_sun_2018_aptamer_plasma_nt5c_12560_9_3__1"]),
        ("SomaScan, Knight ADRC", lead.loc["yang_nt5c", "z_A"]),
        ("SomaScan, spinal fluid", lead.loc["western_nt5c", "z_A"])]
ax = fs.mm_axes(fig, 85, 10, 26, 34)
yy = np.arange(len(prot))[::-1]
ax.barh(yy, [p[1] for p in prot], color=C_PROT, height=0.6)
ax.set_yticks(yy)
ax.set_yticklabels([p[0] for p in prot], fontsize=5.5)
ax.axvline(0, color=fs.INK, lw=0.4)
ax.set_xlim(-80, 0)
ax.set_xticks([-80, -40, 0])
ax.set_xlabel("NT5C protein z")
fs.style_axes(ax)
fs.panel_letter(fig, ax, "E", dx_mm=-30, dy_mm=1)

# ------------------------------------------------------------------ (F) double dissociation with NT5C3A
n3 = pd.read_csv(RESULTS / "nt5c3a.tsv", sep="\t").set_index("stem")
ax = fs.mm_axes(fig, 128, 10, 42, 34)
cols = [("orotidine", "P68L"), ("orotate", "P68L"), ("orotidine", "NT5C3A"), ("orotate", "NT5C3A")]
rng = np.random.default_rng(0)
for k, (mol, loc) in enumerate(cols):
    suf = "_otd" if mol == "orotidine" else "_ota"
    stems = [s for s in ("clsa", "knighteur", "gckdp", "gckdu", "csf", "brain")]
    if loc == "P68L":
        zs = [lead.loc[s + suf, "z_A"] for s in stems]
    else:
        zs = [n3.loc[s + suf, "z_aligned"] for s in stems]
    x = k + (k >= 2) * 0.5 + np.linspace(-0.18, 0.18, len(zs))
    ax.plot(x, zs, "o", ms=2.8, mec="none", color=C_OTD if mol == "orotidine" else C_OTA)
ax.axhline(0, color=fs.INK, lw=0.4)
ax.set_xticks([0, 1, 2.5, 3.5])
ax.set_xticklabels(["orotidine", "orotate", "orotidine", "orotate"], fontsize=5.5)
ax.text(-0.4, 8, f"{fs.gene('NT5C')} P68L-A", ha="left", va="center", fontsize=6)
ax.text(3.95, 8, f"{fs.gene('NT5C3A')} rs4316067-G", ha="right", va="center", fontsize=6)
ax.set_ylim(-44, 10)
ax.set_yticks([-40, -30, -20, -10, 0])
ax.set_xlim(-0.5, 4.0)
ax.set_ylabel("z")
fs.style_axes(ax)
fs.panel_letter(fig, ax, "F", dx_mm=-10, dy_mm=1)

fs.audit_text(fig)
out = HERE / "figures" / "fig1"
out.parent.mkdir(exist_ok=True)
fs.save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("fig1 written")
