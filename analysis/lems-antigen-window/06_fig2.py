"""Figure 2. The RNA parity holds in cell lines, CACNA1A does not cover DLL3-low tumours, its protein is rarely detected,
and the brain window depends on the region compared.

Reads results/ and numbers.json only. Writes figures/fig2.{pdf,png} and copies fig2.png to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter, NullFormatter

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from paths import REPO  # noqa: E402

SLUG = "lems-antigen-window"
HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
FLOOR = 0.1
fmt = FuncFormatter(lambda v, _: f"{v:g}")


def logfmt(ax, axes="xy"):
    for a in ([ax.xaxis] if "x" in axes else []) + ([ax.yaxis] if "y" in axes else []):
        a.set_major_formatter(fmt)
        a.set_minor_formatter(NullFormatter())


L = pd.read_csv(RES / "lines.tsv", sep="\t", index_col=0)
T = pd.read_csv(RES / "tumours.tsv", sep="\t", index_col=0)
P = pd.read_csv(RES / "proteomics.tsv", sep="\t").set_index("gene")
X = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t", index_col=0)

fig = new_figure(height_mm=62)
y0, h = 13, 44

# A. Cell lines: CACNA1A against DLL3 (TPM)
ax = mm_axes(fig, 11, y0, 34, h)
style_axes(ax)
ax.plot([FLOOR, 2000], [FLOOR, 2000], ls="--", lw=0.5, color=PAL["ink2"], zorder=1)
ax.scatter(L["DLL3"].clip(lower=FLOOR), L["CACNA1A"].clip(lower=FLOOR), s=9, color=PAL["magenta"],
           edgecolor="white", linewidth=0.3, zorder=3)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.07, 1000)
ax.set_ylim(0.07, 1000)
logfmt(ax)
ax.set_xlabel(f"{gene('DLL3')} (TPM)")
ax.set_ylabel(f"{gene('CACNA1A')} (TPM)")
ax.text(0.1, 700, "SCLC cell lines", fontsize=6, color=INK, va="top")
panel_letter(fig, ax, "A", dx_mm=-9)

# B. Tumours: CACNA1A by DLL3 level
ax = mm_axes(fig, 60, y0, 30, h)
style_axes(ax)
bins = pd.cut(T["DLL3"], [-np.inf, 1, 10, np.inf], right=False, labels=["< 1", "1 to 10", "≥ 10"])
rng = np.random.default_rng(1)
for i, lab in enumerate(["< 1", "1 to 10", "≥ 10"]):
    v = T.loc[bins == lab, "CACNA1A"].clip(lower=FLOOR).to_numpy()
    jx = i + rng.uniform(-0.22, 0.22, size=len(v))
    ax.scatter(jx, v, s=8, color=PAL["magenta"] if i else PAL["mid"], edgecolor="white", linewidth=0.3, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [np.median(T.loc[bins == lab, "CACNA1A"])] * 2, color=INK, lw=0.8, zorder=4)
ax.axhline(5, ls="--", lw=0.5, color=PAL["ink2"], zorder=1)
ax.set_yscale("log")
ax.set_ylim(0.07, 200)
logfmt(ax, "y")
ax.set_xticks(range(3))
ax.set_xticklabels(["< 1", "1 to 10", "≥ 10"])
ax.set_xlim(-0.6, 2.6)
ax.set_xlabel(f"{gene('DLL3')} in tumor (FPKM)")
ax.set_ylabel(f"{gene('CACNA1A')} (FPKM)")
panel_letter(fig, ax, "B", dx_mm=-9)

# C. CCLE proteomics: SCLC lines in which each protein was quantified
ax = mm_axes(fig, 101, y0, 21, h)
style_axes(ax)
order = ["CACNA1A", "DLL3", "SEZ6", "CACNA2D1", "NCAM1"]
nl = int(P.loc["CACNA1A", "sclc_lines"])
vals = [int(P.loc[g, "sclc_quantified"]) for g in order]
cols = [PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"], PAL["mid"]]
ax.bar(range(len(order)), vals, width=0.7, color=cols, zorder=2)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=90, fontstyle="italic")
ax.set_ylim(0, nl)
ax.set_yticks(range(0, nl + 1, 2))
ax.set_ylabel(f"SCLC lines with protein (of {nl})")
panel_letter(fig, ax, "C", dx_mm=-9)

# D. Brain window by region: CACNA1A's tissue/tumour ratio over DLL3's in the same region
ax = mm_axes(fig, 150, y0, 20, h)
style_axes(ax)
br = X[X.index.str.startswith("Brain")]["window_tumour"].sort_values()
names = [t.replace("Brain_", "").replace("_basal_ganglia", "").replace("_", " ").replace("BA24", "").replace("BA9", "")
         .replace("cervical c-1", "").replace("cingulate cortex", "cingulate").strip() for t in br.index]
names = [n[0].upper() + n[1:].lower() for n in names]
ax.scatter(br.to_numpy(), range(len(br)), s=10, color=PAL["violet_mid"], edgecolor="white", linewidth=0.3, zorder=3)
ax.axvline(1, ls="--", lw=0.5, color=PAL["ink2"], zorder=1)
ax.set_xscale("log")
ax.set_xlim(0.5, 200)
ax.set_xticks([1, 10, 100])
logfmt(ax, "x")
ax.set_yticks(range(len(br)))
ax.set_yticklabels(names, fontsize=5.5)
ax.set_ylim(-0.6, len(br) - 0.4)
ax.set_xlabel("Ratio to DLL3's")
panel_letter(fig, ax, "D", dx_mm=-24)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
