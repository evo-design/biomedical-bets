"""Step 4: Figure 1 (reads results/ and numbers.json only)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, FIG, GENOTYPES, RES, SITE  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((A / "numbers.json").read_text())


def t(name):
    return pd.read_csv(RES / name, sep="\t")


fig = new_figure(112)
TOP, BOT, H = 64.0, 9.0, 40.0

# ------------------------------------------------------------------ A: CCLE scatter
ax = mm_axes(fig, 12, TOP, 38, H)
style_axes(ax)
cp = t("ccle_pair.tsv")
ax.scatter(cp.TMTC3, cp.MANBAL, s=5, lw=0, color=PAL["blue"], alpha=0.75)
b = np.polyfit(cp.TMTC3, cp.MANBAL, 1)
xx = np.array([cp.TMTC3.min(), cp.TMTC3.max()])
ax.plot(xx, b[0] * xx + b[1], color=PAL["ink2"], lw=0.6)
ax.set_xlabel("TMTC3 protein (log2, relative)")
ax.set_ylabel("MANBAL protein (log2, relative)")
ax.text(0.04, 0.96, f"r = {N['coabundance']['CCLE_cell_lines']['r']:.2f}\n{N['coabundance']['CCLE_cell_lines']['n_pairs']} samples",
        transform=ax.transAxes, va="top", ha="left", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: CCLE partner distribution
ax = mm_axes(fig, 62, TOP, 36, H)
style_axes(ax)
pr = t("ccle_partners.tsv")
x_lo = min(-0.6, np.floor(pr.r.min() / 0.025) * 0.025)     # the bins cover every protein
ax.hist(pr.r, bins=np.arange(x_lo, 0.9001, 0.025), color=PAL["mid2"], lw=0)
ax.set_yscale("log")
for g_, col in [("TMTC3", PAL["magenta"]), (N["ccle_partners"]["second"], PAL["ink2"])]:
    v = float(pr.loc[pr.gene == g_, "r"].iloc[0])
    ax.axvline(v, color=col, lw=0.8, ymax=0.55)
ax.text(float(pr.r.iloc[0]), 0.57, "TMTC3", ha="center", va="bottom", fontsize=6, transform=ax.get_xaxis_transform())
ax.text(float(pr.r.iloc[1]) - 0.03, 0.47, N["ccle_partners"]["second"], ha="right", va="bottom", fontsize=6,
        transform=ax.get_xaxis_transform())
ax.set_xlim(x_lo - 0.025, 0.95)
ax.set_ylim(0.7, 4e3)
ax.set_xlabel("Correlation with MANBAL (r)")
ax.set_ylabel("Proteins")
panel_letter(fig, ax, "B", dx_mm=-9)

# ------------------------------------------------------------------ C: TMTC3 rank among MANBAL partners, all datasets
ax = mm_axes(fig, 117, TOP, 52, H)
style_axes(ax)
c = t("coabundance_ranks.tsv")
c = c[c.tmtc3_rank.notna()].copy()
groups = [("cell_lines", "Cell\nlines"), ("cptac_tumor", "CPTAC\ntumors"), ("other_tumor", "Other\ntumors"),
          (("cptac_adjacent", "other_adjacent"), "Adjacent\ntissue")]
rng = np.random.default_rng(7)
short = {"CPTAC BRCA": "Breast", "CPTAC COAD": "Colon", "CPTAC PDAC": "Pancreas", "Stewart 2019 lung squamous": "Lung sq.",
         "Johansson 2019 breast": "Breast", "Liu 2021 esophageal squamous": "Esophageal", "CPTAC HNSCC": "Head, neck",
         "Liu 2021 esophageal adjacent": "Esophageal"}
for k, (gkey, lab) in enumerate(groups):
    sub = c[c.group.isin(gkey if isinstance(gkey, tuple) else (gkey,))].sort_values("dataset")
    adj = k == 3
    for _, x in sub.iterrows():
        jitter = rng.uniform(-0.18, 0.18)
        failed = x.get("control_pass") is False or (isinstance(x.get("control_pass"), str) and x.control_pass == "False")
        face = "white" if failed else (PAL["mid"] if adj else PAL["blue"])
        edge = PAL["ink2"] if adj else PAL["blue"]
        y = x.pct
        ax.scatter(k + jitter, y, s=12, facecolor=face, edgecolor=edge, lw=0.6, zorder=3)
        if x.dataset in short and (y > 0.2 or x.dataset.startswith("Liu")):
            ax.text(k + jitter + 0.13, y, short[x.dataset], fontsize=5, va="center", ha="left")
ax.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yscale("log")
ax.set_ylim(150, 0.005)
ax.set_yticks([0.01, 0.1, 1, 10, 100])
ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
ax.set_xticks(range(4))
ax.set_xticklabels([g[1] for g in groups])
ax.set_xlim(-0.45, 3.95)
ax.set_ylabel("Rank of TMTC3 (top %)")
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: MANBAL detection per genotype
ax = mm_axes(fig, 12, BOT, 44, H)
style_axes(ax)
P = N["pulldown"]["MANBAL"]
x = np.arange(len(GENOTYPES))
f_sig = [P[g]["signal"] / P[g]["runs"] for g in GENOTYPES]
f_c2 = [P[g]["count_ge2"] / P[g]["runs"] for g in GENOTYPES]
ax.bar(x - 0.2, f_sig, 0.38, color=PAL["blue_light"], lw=0, label="Any signal")
ax.bar(x + 0.2, f_c2, 0.38, color=PAL["blue"], lw=0, label="Two or more measurements")
for i, g in enumerate(GENOTYPES):
    ax.text(i - 0.2, f_sig[i] + 0.03, f"{P[g]['signal']}/{P[g]['runs']}", ha="center", va="bottom", fontsize=5)
ax.set_xticks(x)
lab = {"wt": "Parental", "TMTC2": f"{gene('TMTC2')}", "TMTC3": f"{gene('TMTC3')}", "TMTC2_3": f"{gene('TMTC2')}/3",
       "TMTC1_4": f"{gene('TMTC1')}-4"}
ax.set_xticklabels([lab[g] for g in GENOTYPES], rotation=30, ha="right", rotation_mode="anchor")
ax.set_ylim(0, 1.12)
ax.set_yticks([0, 0.5, 1])
ax.set_ylabel("Share of runs with MANBAL")
ax.legend(loc="center right", bbox_to_anchor=(1.03, 0.62), fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-10)

# ------------------------------------------------------------------ E: loss among robustly detected proteins
ax = mm_axes(fig, 68, BOT + 4, 36, H - 4)
style_axes(ax)
prot = t("pulldown_proteins.tsv")
rb = prot[prot.robust]
ax.hist(rb.loss_any_signal, bins=np.arange(-0.3, 0.8001, 0.025), color=PAL["mid2"], lw=0)
ax.set_yscale("log")
m = float(rb.loc[rb.gene == "MANBAL", "loss_any_signal"].iloc[0])
ax.axvline(m, color=PAL["magenta"], lw=0.8, ymax=0.5)
ax.text(m, 30, "MANBAL", ha="center", va="bottom", fontsize=6)
ax.set_ylim(0.7, 1500)
ax.set_xlim(-0.3, 0.82)
ax.set_xlabel("Drop in detection, intact minus deficient")
ax.set_ylabel("Proteins")
panel_letter(fig, ax, "E", dx_mm=-9)

# ------------------------------------------------------------------ F: detection by clone, top proteins by loss
ax = mm_axes(fig, 128, BOT + 4, 30, H - 4)
top = prot.head(8)
M = top[[f"frac_{g}" for g in GENOTYPES]].to_numpy()
cmap = __import__("matplotlib").colors.LinearSegmentedColormap.from_list("b", ["#ffffff", PAL["blue_dark"]])
im = ax.imshow(M, cmap=cmap, vmin=0, vmax=1, aspect="auto")
ax.set_yticks(range(len(top)))
ax.set_yticklabels(top.gene)
ax.set_xticks(range(5))
ax.set_xticklabels([lab[g] for g in GENOTYPES], rotation=30, ha="right", rotation_mode="anchor")
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(length=0)
i = list(top.gene).index("MANBAL")
ax.add_patch(__import__("matplotlib").patches.Rectangle((-0.5, i - 0.5), 5, 1, fill=False, ec=PAL["magenta"], lw=0.9))
cax = mm_axes(fig, 161, BOT + 14, 2.2, H - 16)
cb = fig.colorbar(im, cax=cax, ticks=[0, 0.5, 1])
cb.outline.set_linewidth(0.4)
cb.ax.tick_params(length=1.5, width=0.4)
cb.set_label("Share of runs detected", fontsize=6)
panel_letter(fig, ax, "F", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
