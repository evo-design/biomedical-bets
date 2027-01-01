"""Figure 2: outside evidence favors the deposited matrix's visit labels (reads results/ and numbers.json)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
loco = pd.read_csv(RES / "signature_loco.tsv", sep="\t")
r4 = pd.read_csv(RES / "signature_r4ra.tsv", sep="\t")
gs = pd.read_csv(RES / "signature_gse198520.tsv", sep="\t")
null = pd.read_csv(RES / "histology_null.tsv", sep="\t").rho
SW, CT, GR = PAL["magenta"], PAL["blue"], PAL["mid"]
rng = np.random.default_rng(0)


def jitter(n, w=0.28):
    return rng.uniform(-w, w, n)


def strip(ax, groups, ylab):
    """Dot strips of scores per group; filled when the score is positive (correct orientation)."""
    for i, (lab, v, col) in enumerate(groups):
        v = np.asarray(v)
        x = i + jitter(len(v))
        pos = v > 0
        ax.scatter(x[pos], v[pos], s=6, c=col, lw=0, zorder=3)
        ax.scatter(x[~pos], v[~pos], s=6, facecolors="white", edgecolors=col, lw=0.6, zorder=3)
    ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
    ax.set_xticks(range(len(groups)))
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylabel(ylab)


fig = new_figure(height_mm=56)

# ---------------- A: leave one cohort out ----------------
ax = mm_axes(fig, 12, 11, 36, 40)
style_axes(ax)
order = ["Rituximab", "Tocilizumab", "Methotrexate", "Abatacept", "Infliximab"]
strip(ax, [(c, loco.score[loco.cohort == c], CT) for c in order], "Signature score, second\nminus first biopsy")
ax.set_xticklabels(["RTX", "TCZ", "MTX", "ABA", "IFX"])
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------- B: R4RA ----------------
ax = mm_axes(fig, 58, 11, 22, 40)
style_axes(ax)
strip(ax, [("Responder", r4.score[r4.response == "Responder"], CT),
           ("Non.Responder", r4.score[r4.response == "Non.Responder"], CT)], "")
ax.set_xticklabels(["resp.", "non-\nresp."])
panel_letter(fig, ax, "B", dx_mm=-7)

# ---------------- C: GSE198520 under the deposited labels ----------------
ax = mm_axes(fig, 92, 11, 36, 40)
style_axes(ax)
grp = []
for status, lab in [("Responder", "good"), ("Non-Responder", "non")]:
    for tab in ["deposited", "ncbi"]:
        s = gs[(gs.table == tab) & (gs.status == status)].score
        grp.append((f"{lab} {tab}", s if tab == "deposited" else -s, SW))
strip(ax, grp, "Score, deposited orientation")
ax.set_xticklabels(["dep.", "NCBI", "dep.", "NCBI"])
for x, lab in [(0.5, "good responders"), (2.5, "non-responders")]:
    ax.text(x, -0.13, lab, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------- D: histology ----------------
ax = mm_axes(fig, 138, 11, 30, 40)
style_axes(ax)
ax.hist(null, bins=np.arange(0.2, 0.62, 0.01), color=GR, lw=0)
h = N["histology"]
ax.axvline(h["rho_deposited"], color=SW, lw=0.9)
ax.axvline(h["rho_exchanged"], color=CT, lw=0.9, ls=(0, (2, 1)))
ax.set_xlim(0.25, 0.6)
ax.set_xticks([0.3, 0.4, 0.5, 0.6])
ax.set_xlabel("Spearman, immune genes\nvs histology score")
ax.set_ylabel("Random label exchanges")
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig2.png")
print("wrote", out)
