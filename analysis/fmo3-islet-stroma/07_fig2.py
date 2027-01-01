"""Figure 2 from results/ and numbers.json (no network, no randomness)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "fmo3-islet-stroma"
N = json.load(open(A / "numbers.json"))
STEL, BETA = PAL["magenta"], PAL["blue"]


def fig2():
    fig = new_figure(66)
    # A: where the FMO3 counts are, by cell type
    ax = mm_axes(fig, 22, 12, 40, 38)
    style_axes(ax)
    cell = pd.read_csv(R / "celltypes.tsv", sep="\t")
    tc = pd.read_csv(R / "tosti_clusters.tsv", sep="\t", index_col=0)
    shares = []
    for ds in ["islet48", "hpap"]:
        t = cell[cell.dataset == ds].set_index("cell_type")["FMO3_share"]
        shares.append(dict(stellate=t.get("stellate", 0), delta=t.get("delta", 0), beta=t.get("beta", 0),
                           other=1 - t.get("stellate", 0) - t.get("delta", 0) - t.get("beta", 0)))
    acinar = tc.loc[[i for i in tc.index if i.startswith("Acinar")], "FMO3_share"].sum()
    shares.append(dict(stellate=tc.loc["Activated Stellate", "FMO3_share"], delta=tc.loc["Delta", "FMO3_share"],
                       beta=tc.loc["Beta", "FMO3_share"], acinar=acinar,
                       other=1 - tc.loc["Activated Stellate", "FMO3_share"] - tc.loc["Delta", "FMO3_share"]
                       - tc.loc["Beta", "FMO3_share"] - acinar))
    cols = {"stellate": STEL, "delta": PAL["violet_mid"], "beta": BETA, "acinar": PAL["wheat"], "other": PAL["light"]}
    names = {"stellate": "Stellate", "delta": "Delta", "beta": "Beta", "acinar": "Acinar", "other": "Other"}
    ylab = ["Islets,\n48 donors", "Islets,\nHPAP", "Whole\npancreas"]
    for i, s in enumerate(shares):
        left = 0
        for k in ["stellate", "delta", "beta", "acinar", "other"]:
            w = 100 * s.get(k, 0)
            if w <= 0:
                continue
            ax.barh([2 - i], [w], left=left, color=cols[k], height=0.62, lw=0, label=names[k] if i == 2 or k == "delta" else None)
            left += w
    h, l = ax.get_legend_handles_labels()
    seen = {}
    for hh, ll in zip(h, l):
        seen.setdefault(ll, hh)
    ax.legend([seen[k] for k in ["Stellate", "Delta", "Beta", "Acinar", "Other"]], ["Stellate", "Delta", "Beta", "Acinar", "Other"],
              loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=3, fontsize=6, columnspacing=0.8)
    ax.set_yticks([2, 1, 0])
    ax.set_yticklabels(ylab)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.5, 2.5)
    ax.set_xlabel("Share of " + gene("FMO3") + " counts (%)")
    panel_letter(fig, ax, "A", dx_mm=-20, dy_mm=10)

    # B: laser-captured islets, insulin-negative minus insulin-positive islets within donors
    ax = mm_axes(fig, 80, 12, 34, 38)
    style_axes(ax)
    ld = pd.read_csv(R / "lcm_donors.tsv", sep="\t")
    feats = [("beta", "Beta-cell\ngenes", BETA), ("FMO3", gene("FMO3"), STEL), ("stroma", "Stromal\ngenes", PAL["sage"])]
    for i, (k, lab, c) in enumerate(feats):
        x = i + np.linspace(-0.18, 0.18, len(ld))
        ax.scatter(x, ld[k], s=7, color=c, lw=0, zorder=2)
        ax.plot([i - 0.28, i + 0.28], [ld[k].mean()] * 2, color=INK, lw=0.8, zorder=3)
    ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
    ax.set_xticks(range(3))
    ax.set_xticklabels([f[1] for f in feats])
    ax.set_xlim(-0.6, 2.6)
    ax.set_ylabel("Insulin-negative minus\ninsulin-positive islets (log2)")
    panel_letter(fig, ax, "B", dx_mm=-15, dy_mm=10)

    # C: FMO3 protein co-variation in tumor-adjacent pancreas
    ax = mm_axes(fig, 140, 12, 28, 44)
    style_axes(ax)
    ca = pd.read_csv(R / "cptac_associations.tsv", sep="\t")
    ca = ca[ca.group == "Normal"].set_index("feature")["rank_partial"]
    rows = [("panel:fibroblast", "Fibroblast panel", PAL["sage"]), ("panel:mural", "Mural panel", PAL["sage"]),
            ("panel:acinar", "Acinar panel", PAL["wheat"]), ("panel:other_endocrine", "Alpha, delta, PP", PAL["violet_mid"]),
            ("PCSK1", "PCSK1", BETA), ("INS", "Insulin", BETA), ("IAPP", "IAPP", BETA)]
    y = np.arange(len(rows))[::-1]
    ax.barh(y, [ca[k] for k, _, _ in rows], color=[c for _, _, c in rows], height=0.66, lw=0)
    ax.axvline(0, color=INK, lw=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels([n for _, n, _ in rows])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-0.2, 0.5)
    ax.set_xticks([-0.2, 0, 0.2, 0.4])
    ax.set_xticklabels(["\u22120.2", "0", "0.2", "0.4"])
    ax.set_xlabel("Partial rank correlation\nwith FMO3 protein")
    panel_letter(fig, ax, "C", dx_mm=-24, dy_mm=4)

    audit_text(fig)
    save(fig, str(F / "fig2"))


fig2()
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(F / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
