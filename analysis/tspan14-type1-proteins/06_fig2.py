"""Figure 2: disease alleles, blood TSPAN14, and the clearance-receptor control. The protein-raising allele raises
TSPAN14 mRNA in blood; the Alzheimer's and Crohn's risk alleles raise the targets; Open Targets colocalizes the targets
with both diseases; targets not shared with the ASGR1 and MRC1 hotspots are all type I. Reads results/ and
numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402
from common import GENE, LEAD_RS, read_tsv  # noqa: E402

N = json.loads((HERE / "numbers.json").read_text())
fig = new_figure(height_mm=62)

# ---------------------------------------------------------------- A: blood eQTLs at rs10748526-C
E = read_tsv("eqtlgen.tsv")
e = E[(E.SNP == LEAD_RS) & ~E.GeneSymbol.str.startswith("RP11-")].copy()   # protein-coding genes only
e["GeneSymbol"] = e.GeneSymbol.replace({"FAM213A": "PRXL2A"})                # eQTLGen uses the former symbol
e = e.sort_values("Zscore")
ax = mm_axes(fig, 14, 12, 24, 42)
style_axes(ax)
yy = np.arange(len(e))
ax.barh(yy, e.Zscore, height=0.6, color=[PAL["magenta"] if g == GENE else PAL["mid"] for g in e.GeneSymbol], lw=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(yy)
ax.set_yticklabels([gene(g) for g in e.GeneSymbol], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Blood eQTL z\n(rs10748526-C)", linespacing=1.0)
panel_letter(fig, ax, "A", dx_mm=-12)

# ---------------------------------------------------------------- B: targets at the disease risk alleles
D = read_tsv("direction.tsv")
cls = read_tsv("window_targets.tsv").set_index("target")["class"]
ax = mm_axes(fig, 52, 12, 34, 42)
style_axes(ax)
rng = np.random.default_rng(1)
for j, col in enumerate(("lead_z", "ad_z", "cd_z")):
    x = j + rng.uniform(-0.18, 0.18, len(D))
    c = [PAL["magenta"] if cls[t] == "single-pass type I" else PAL["ink2"] for t in D.target]
    ax.scatter(x, D[col], s=5, color=c, lw=0, alpha=0.9)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["lead\n(C)", "Alzheimer's\nrisk (T)", "Crohn's\nrisk (C)"], fontsize=5.5, linespacing=1.0)
ax.set_xlim(-0.5, 2.5)
ax.set_ylabel("Target protein z (UKB-PPP)")
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------------------------------------------------------- C: disease colocalization per target
C = read_tsv("disease_coloc.tsv")
C["disease"] = np.where(C.o_traitFromSource.str.contains("(?i)alzheimer"), "AD",
                        np.where(C.o_traitFromSource.isin(["Crohn's disease", "Inflammatory bowel disease"]), "IBD", ""))
C = C[C.disease != ""]
mx = C.groupby(["gene", "disease"]).h4.max().unstack().fillna(0.0)
mx = mx.loc[mx.max(axis=1).sort_values().index]
ax = mm_axes(fig, 104, 12, 24, 42)
style_axes(ax)
yy = np.arange(len(mx))
ax.barh(yy + 0.18, mx.get("AD", 0.0), height=0.36, color=PAL["violet"], lw=0, label="Alzheimer's")
ax.barh(yy - 0.18, mx.get("IBD", 0.0), height=0.36, color=PAL["blue"], lw=0, label="Crohn's or IBD")
ax.axvline(0.8, color=INK, lw=0.5, ls=":")
ax.set_yticks(yy)
ax.set_yticklabels(mx.index, fontsize=5)
ax.tick_params(axis="y", length=0, pad=1)
ax.set_ylim(-0.7, len(mx) - 0.3)
ax.set_xlim(0, 1)
ax.set_xlabel("Colocalization (H4)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=5.5, ncol=1, borderaxespad=0.1)
panel_letter(fig, ax, "C", dx_mm=-12)

# ---------------------------------------------------------------- D: clearance-receptor control
O = read_tsv("overlap.tsv").iloc[0]
vals = [(f"{gene('ASGR1')}\nhotspot", O.ASGR1_topo_share, PAL["mid"]),
        (f"{gene('MRC1')}\nhotspot", O.MRC1_topo_share, PAL["mid"]),
        ("shared", (N["topology"]["typeI"]["k"] - O.unshared_topo) / O.shared_either, PAL["magenta_light"]),
        ("not\nshared", O.unshared_topo / O.n_unshared, PAL["magenta"])]
ax = mm_axes(fig, 140, 12, 30, 42)
style_axes(ax)
for j, (lab, v, c) in enumerate(vals):
    ax.bar(j, v, width=0.65, color=c, lw=0)
ax.set_xticks(range(len(vals)))
ax.set_xticklabels([v[0] for v in vals], fontsize=5, linespacing=1.0, rotation=0)
ax.set_ylim(0, 1.05)
ax.set_ylabel("Share single-pass type I")
ax.plot([1.65, 3.35], [-0.135, -0.135], color=INK, lw=0.5, transform=ax.get_xaxis_transform(), clip_on=False)
ax.text(2.5, -0.15, f"{gene(GENE)} targets", ha="center", va="top", fontsize=5.5, transform=ax.get_xaxis_transform())
panel_letter(fig, ax, "D", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "tspan14-type1-proteins"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
