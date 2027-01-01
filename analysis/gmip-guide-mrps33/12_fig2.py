"""Figure 2: seed-explained profiles across the K562 genome-wide screen."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

R = A / "results"
N = json.loads((A / "numbers.json").read_text())
C = json.loads((R / "scope_summary.json").read_text())
H = pd.read_csv(R / "scope_proximal_hits.tsv", sep="\t")
SEED, FREE = PAL["magenta"], PAL["blue"]
fig = new_figure(height_mm=62)

# ---------------------------------------------------------------- A: proximal against distal hit rate
ax = mm_axes(fig, 14, 12, 30, 44)
style_axes(ax)
strata = [("11–12", C["stratum_11-12"]), ("13–16", C["stratum_13-16"])]
w = 0.36
for i, (lab, s) in enumerate(strata):
    ax.bar(i - w / 2, 100 * s["proximal_rate"], width=w, color=SEED, lw=0)
    ax.bar(i + w / 2, 100 * s["distal_rate"], width=w, color=PAL["mid"], lw=0)
ax.set_xticks(range(len(strata)))
ax.set_xticklabels([s[0] for s in strata])
ax.set_xlabel("Seed length (nt)")
ax.set_ylabel("Matches that explain the profile (%)")
ax.set_xlim(-0.6, len(strata) - 0.4)
ax.set_ylim(0, 10)
ax.legend(handles=[Line2D([], [], marker="s", ls="", color=SEED, ms=4, label="near the TSS"),
                   Line2D([], [], marker="s", ls="", color=PAL["mid"], ms=4, label="1–3 kb away")],
          loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "A", dx_mm=-12, dy_mm=2)

# ---------------------------------------------------------------- B: target expression against profile resemblance
ax = mm_axes(fig, 62, 12, 48, 44)
style_axes(ax)
# one point per perturbation (its best-matching off-target); "published" if any of its off-targets is in the table
anypub = H.groupby("pair").in_published_table.any()
h = H.sort_values(["r_P_X", "pair"], ascending=[False, True]).drop_duplicates("pair").copy()
inpub = h.pair.map(anypub).astype(bool).values
x = h.target_control_expr.clip(lower=1e-4)
ax.axvspan(1e-4 / 1.6, 0.1, color=PAL["faint"], lw=0, zorder=0)
ax.scatter(x[~inpub], h.r_P_X[~inpub], s=6, color=SEED, lw=0, zorder=2, label="not in published candidates")
ax.scatter(x[inpub], h.r_P_X[inpub], s=6, color=FREE, lw=0, zorder=3, label="in published candidates")
g = h[h.target == "GMIP"].iloc[0]
ax.scatter([g.target_control_expr], [g.r_P_X], s=22, facecolor="none", edgecolor=INK, lw=0.7, zorder=4)
ax.annotate(gene("GMIP") + r" → " + gene("MRPS33"), xy=(g.target_control_expr, g.r_P_X), xytext=(1.5e-3, 0.93),
            fontsize=6, ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color=INK, lw=0.5, shrinkA=1, shrinkB=3))
ax.set_xscale("log")
ax.set_xlim(1e-4 / 1.6, 60)
ax.set_ylim(0.0, 1.0)
ax.set_xlabel("Target RNA in control cells (UMI per cell)")
ax.set_ylabel("r with off-target knockdown")
ax.legend(loc="lower left", fontsize=6, handletextpad=0.1, borderaxespad=0.1, markerscale=1.3)
panel_letter(fig, ax, "B", dx_mm=-12, dy_mm=2)

# ---------------------------------------------------------------- C: mitoribosome off-targets
ax = mm_axes(fig, 140, 12, 28, 44)
style_axes(ax)
mito = H[H.x_symbol.str.match(r"^(MRP[SL]\d|DAP3$|PTCD3$|AURKAIP1$|CHCHD1$)")].copy()
mito = mito.sort_values(["z_X_in_P", "pair"]).reset_index(drop=True)
yy = np.arange(len(mito))[::-1]
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
for y, r in zip(yy, mito.itertuples()):
    c = SEED if r.target == "GMIP" else (FREE if r.x_symbol.startswith("MRPS") else PAL["violet_mid"])
    ax.plot([0, r.z_X_in_P], [y, y], color=c, lw=0.8)
    ax.scatter([r.z_X_in_P], [y], s=9, color=c, lw=0, zorder=3)
ax.set_yticks(yy)
ax.set_yticklabels([gene(r.target) + r" → " + gene(r.x_symbol) for r in mito.itertuples()], fontsize=5.5)
ax.set_ylim(-0.7, len(mito) - 0.3)
ax.set_xlim(-1.3, 0.1)
ax.set_xlabel("Off-target mRNA (z)")
panel_letter(fig, ax, "C", dx_mm=-26, dy_mm=2)

audit_text(fig)
save(fig, str(A / "figures" / "fig2"))
site_dir = A.parents[1] / "site" / "assets" / "figures" / "gmip-guide-mrps33"
site_dir.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig2.png", site_dir / "fig2.png")
print("fig2 written")
