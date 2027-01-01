#!/usr/bin/env python3
"""Figure 2 for dll3-opcs: outside cohorts, depth control, glioma datasets, and EGFR in the same OPCs.
Reads results/ only; writes figures/fig2.{pdf,png} and site/assets/figures/dll3-opcs/fig2.png."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "dll3-opcs" / "fig2.png"
C_OPC, C_NEU, C_OTH = PAL["magenta"], PAL["blue"], PAL["mid"]
Z = 1.959963984540054


def wilson(k, n):
    k, n = np.asarray(k, float), np.asarray(n, float)
    p = k / n
    den = 1 + Z * Z / n
    c = (p + Z * Z / (2 * n)) / den
    h = Z * np.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / den
    return c - h, c + h


num = json.load(open(RES / "numbers_cxg.json"))
gc = pd.read_csv(RES / "garcia_celltypes.tsv", sep="\t")
yc = pd.read_csv(RES / "yang_celltypes.tsv", sep="\t")
gdec = pd.read_csv(RES / "garcia_deciles.tsv", sep="\t")
ydec = pd.read_csv(RES / "yang_deciles.tsv", sep="\t")
gl = pd.read_csv(RES / "cxg_glioma.tsv", sep="\t")
gd = pd.read_csv(RES / "garcia_donors.tsv", sep="\t")
ysm = pd.read_csv(RES / "yang_samples.tsv", sep="\t")
pooled = pd.read_csv(RES / "cxg_opc_pooled.tsv", sep="\t", index_col=0)

fig = new_figure(height_mm=104)
YLAB = f"Nuclei with {gene('DLL3')} RNA (%)"


def celltype_panel(ax, df, order, labels):
    d = df.set_index("ctype").loc[order]
    lo, hi = wilson(d["pos"], d["n"])
    p = 100 * d["pos"] / d["n"]
    xs = np.arange(len(order))
    ax.bar(xs, p, color=[C_OPC if o == "OPC" else (C_NEU if o == "neuron" else C_OTH) for o in order], width=0.7, lw=0)
    ax.errorbar(xs, p, yerr=[p - 100 * lo, 100 * hi - p], fmt="none", ecolor=PAL["ink"], elinewidth=0.6, capsize=0)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_ylabel(YLAB)
    ax.set_xlim(-0.6, len(order) - 0.4)


LABS = ["OPCs", "oligodendrocytes", "astrocytes", "neurons", "microglia"]

# ------------------------------------------------------------------ A: Garcia 2022, cell types
axA = mm_axes(fig, 13, 64, 30, 34)
style_axes(axA)
celltype_panel(axA, gc, ["OPC", "oligodendrocyte", "astrocyte", "neuron", "microglia"], LABS)
axA.set_ylim(0, 8)
panel_letter(fig, axA, "A", dx_mm=-11)

# ------------------------------------------------------------------ B: Yang 2022, cell types (cluster typing)
axB = mm_axes(fig, 57, 64, 30, 34)
style_axes(axB)
celltype_panel(axB, yc[yc.typing == "T_cluster"], ["OPC", "oligo", "astro", "neuron", "microglia"], LABS)
axB.set_ylim(0, 3.5)
panel_letter(fig, axB, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: depth deciles, one subpanel per cohort
for k, (dec, nm, x0) in enumerate([(gdec, "Garcia", 103), (ydec, "Yang", 139)]):
    ax = mm_axes(fig, x0, 64, 29, 34)
    style_axes(ax)
    for grp, c, lab in [("OPC", C_OPC, "OPCs"), ("other parenchyma", PAL["ink2"], "other cells")]:
        d = dec[dec.group == grp].sort_values("decile")
        p = 100 * d.pos / d.n
        ax.plot(d.decile, p, marker="o", ms=2.6, color=c, lw=0.7, label=lab)
    ax.set_xticks([1, 5, 10])
    ax.set_xlim(0.5, 10.5)
    ax.set_xlabel("Total-count decile")
    ax.text(0.04, 0.97, nm, transform=ax.transAxes, ha="left", va="top")
    if k == 0:
        ax.set_ylabel(YLAB)
        ax.set_ylim(0, 16)
        panel_letter(fig, ax, "C", dx_mm=-11)
    else:
        ax.set_ylim(0, 5)
        ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), handlelength=1.2)

# ------------------------------------------------------------------ D: glioma datasets, malignant vs OPC-labeled vs other cells
axD = mm_axes(fig, 13, 12, 24, 30)
style_axes(axD)
gnames = {"56c4912d-2bae-4b64-98f2-af8a84389208": "GBmap", "774c18c5-efa1-4dc5-9e5e-2c824bab2e34": "Darmanis"}
ds = sorted(num["glioma"], key=lambda d: -num["glioma"][d]["malignant_n"])
missing = set(ds) - set(gnames)
if missing:
    raise SystemExit(f"no short name for glioma datasets: {missing}")
xs = np.arange(len(ds))
w = 0.27
for j, (cls, c, lab) in enumerate([("malignant", C_NEU, "malignant"), ("OPC", C_OPC, "OPC-labeled"),
                                   ("other", C_OTH, "other cells")]):
    v = [float(gl.loc[(gl.dataset_id == d) & (gl.cls == cls), "cp10k_DLL3"].iloc[0]) for d in ds]
    axD.bar(xs + (j - 1) * w, v, width=w, color=c, lw=0, label=lab)
axD.axhline(num["opc_cp10k"], color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
axD.set_xticks(xs)
axD.set_xticklabels([gnames[d] for d in ds])
axD.set_ylabel(f"{gene('DLL3')} RNA (CP10K)")
axD.set_xlim(-0.6, len(ds) - 0.4)
axD.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.22), ncol=1, handlelength=0.9)
panel_letter(fig, axD, "D", dx_mm=-11)

# ------------------------------------------------------------------ E, F: DLL3, EGFR, PDGFRA in the same adult OPCs
o = pooled.loc["adult_brain_OPC"]
gn = ["DLL3", "EGFR", "PDGFRA"]
gcol = [C_OPC, PAL["violet"], PAL["mid"]]
axE = mm_axes(fig, 60, 12, 30, 30)
style_axes(axE)
axE.barh(np.arange(3)[::-1], [100 * o[f"frac_{g}"] for g in gn], color=gcol, height=0.55, lw=0)
axE.set_yticks(np.arange(3)[::-1])
axE.set_yticklabels([gene(g) for g in gn])
axE.tick_params(axis="y", length=0)
axE.set_xlim(0, 100)
axE.set_xlabel("Adult OPCs with RNA (%)")
panel_letter(fig, axE, "E", dx_mm=-12)

axF = mm_axes(fig, 104, 12, 26, 30)
style_axes(axF)
axF.barh(np.arange(3)[::-1], [o[f"cp10k_{g}"] for g in gn], color=gcol, height=0.55, lw=0)
axF.set_yticks(np.arange(3)[::-1])
axF.set_yticklabels([gene(g) for g in gn])
axF.tick_params(axis="y", length=0)
axF.set_xlim(0, 4)
axF.set_xlabel("Pooled CP10K in adult OPCs")
panel_letter(fig, axF, "F", dx_mm=-12)

# ------------------------------------------------------------------ G: per donor (Garcia) and per sample (Yang)
axG = mm_axes(fig, 148, 12, 21, 30)
style_axes(axG)
rng = np.random.default_rng(1)
ysm50 = ysm[ysm.n >= 50]
for i, v in enumerate([100 * gd.frac, 100 * ysm50.frac]):
    axG.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=7, color=C_OPC, lw=0, alpha=0.85)
    axG.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color=PAL["ink"], lw=0.8)
axG.set_xticks([0, 1])
axG.set_xticklabels(["Garcia", "Yang"])
axG.set_xlim(-0.6, 1.6)
axG.set_ylim(0, 26)
axG.set_ylabel(f"OPCs with {gene('DLL3')} RNA (%)")
panel_letter(fig, axG, "G", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(f"{OUT}.png", SITE)
print("wrote", OUT)
