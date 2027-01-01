"""Step 8: Figure 2, ATP9A and ITFG1 outside tumors (reads results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

from common import A, FIG, SITE, read_tsv

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((A / "numbers.json").read_text())
fig = new_figure(62)
BOT, H = 10.0, 44.0
NAMES = {"CCRCC": "Kidney", "COAD": "Colon", "HNSCC": "Head and neck", "LSCC": "Lung (LSCC)", "LUAD": "Lung (LUAD)",
         "PDAC": "Pancreas"}

# ------------------------------------------------------------------ A: protein coupling, tumors and adjacent normals
ax = mm_axes(fig, 22, BOT, 40, H)
style_axes(ax)
cp = read_tsv("protein_coupling.tsv")
rows = []
for kind in ["Normal", "Tumor"]:
    sub = cp[cp.tissue == kind]
    for c in sorted(sub.cohort.unique()):
        a = sub[(sub.cohort == c) & (sub.partner == "ATP9A")].rho_3_components
        b = sub[(sub.cohort == c) & (sub.partner == "ATP9B")].rho_3_components
        lab = (NAMES[c] + " adj.") if kind == "Normal" else c
        rows.append((lab, float(a.iloc[0]) if len(a) else np.nan, float(b.iloc[0]) if len(b) else np.nan, kind))
y = np.r_[np.arange(sum(r[3] == "Tumor" for r in rows)) + sum(r[3] == "Normal" for r in rows) + 0.8,
          np.arange(sum(r[3] == "Normal" for r in rows))]
rows = [r for r in rows if r[3] == "Tumor"] + [r for r in rows if r[3] == "Normal"]
ax.axvline(0, color=PAL["mid"], lw=0.5)
for yy, (lab, a, b, kind) in zip(y, rows):
    filled = kind == "Tumor"
    if np.isfinite(b):
        ax.plot([b, a], [yy, yy], color=PAL["light"], lw=0.8, zorder=1)
        ax.scatter(b, yy, s=12, color=PAL["violet_mid"] if filled else "white", edgecolor=PAL["violet_mid"], lw=0.7,
                   zorder=3)
    ax.scatter(a, yy, s=12, color=PAL["magenta"] if filled else "white", edgecolor=PAL["magenta"], lw=0.7, zorder=3)
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], fontsize=5.5)
ax.set_xlim(-0.3, 1.0)
ax.set_xlabel("Protein partial correlation with ITFG1")
ax.scatter([], [], s=12, color=PAL["magenta"], label="ATP9A")
ax.scatter([], [], s=12, color=PAL["violet_mid"], label="ATP9B")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-20)

# ------------------------------------------------------------------ B: eGTEx, ATP9A RNA and ITFG1 protein
ax = mm_axes(fig, 84, BOT, 36, H)
style_axes(ax)
E = N["egtex"]
tissues = ["Colon", "Liver", "Lung", "Thyroid"]
vals = [E[t]["rho"] for t in tissues]
ax.axvline(0, color=PAL["mid"], lw=0.5)
ax.axvline(N["cptac"]["forward_median"], color=PAL["magenta"], lw=0.7, ls=(0, (2, 2)))
ax.text(N["cptac"]["forward_median"] - 0.015, 5.6, "tumors", ha="right", va="bottom", fontsize=5.5)
ax.scatter(vals, np.arange(4) + 1.5, s=12, color=PAL["dusty"], zorder=3)
p = E["pooled"]
z = np.arctanh(p["rho"])
lo, hi = np.tanh(z - 1.96 * p["se"]), np.tanh(z + 1.96 * p["se"])
ax.plot([lo, hi], [0, 0], color=PAL["dusty_dark"], lw=1.0)
ax.scatter([p["rho"]], [0], s=16, marker="D", color=PAL["dusty_dark"], zorder=3)
ax.set_yticks([0] + list(np.arange(4) + 1.5))
ax.set_yticklabels(["Pooled"] + [f"{t} ({E[t]['n']})" for t in tissues], fontsize=5.5)
ax.set_ylim(-0.8, 6.4)
ax.set_xlim(-0.3, 0.6)
ax.set_xlabel(f"Partial correlation of {gene('ATP9A')} RNA\nwith ITFG1 protein")
panel_letter(fig, ax, "B", dx_mm=-17)

# ------------------------------------------------------------------ C: how well proteins follow their own RNA (eGTEx)
ax = mm_axes(fig, 136, BOT, 32, H)
style_axes(ax)
cal = read_tsv("egtex_own_rna_calibration.tsv").set_index("tissue").loc[tissues]
x = np.arange(4)
w = 0.36
ax.bar(x - w / 2, cal.median_own_rna_rho, w, color=PAL["mid"], lw=0, label="All proteins (median)")
ax.bar(x + w / 2, cal.own_rna_rho_ITFG1, w, color=PAL["magenta"], lw=0, label="ITFG1")
ax.axhline(0, color=PAL["ink"], lw=0.5)
ax.set_xticks(x)
ax.set_xticklabels(tissues, fontsize=5.5)
ax.set_ylim(-0.05, 0.3)
ax.set_ylabel("Protein correlation with own RNA")
ax.legend(loc="upper left", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
