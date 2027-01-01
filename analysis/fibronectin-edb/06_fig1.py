#!/usr/bin/env python3
"""Figure 1: healthy prostate, colon and stomach include the EDB exon at a higher share than most tumor types, in
post-mortem and surgical tissue, in two alignments, and regardless of how the donor died.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import shutil
from matplotlib.patches import Rectangle, Arc
from common import *

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402

NUM = json.load(open(HERE / "numbers.json"))
s, g4 = NUM["shares"], NUM["gtex_portal"]
LEADM = s["lead"]["median_share"] * 100
T = pd.read_csv(RES / "tcga_primary_by_type.tsv", sep="\t")
T = T[T.n_inf >= MIN_N]
G = pd.read_csv(RES / "gtex_by_tissue.tsv", sep="\t")
G = G[G.n_inf >= MIN_N]
PM = pd.read_csv(RES / "postmortem_strata.tsv", sep="\t")
C_T, C_N, C_O, C_G = PAL["blue"], PAL["magenta"], PAL["mid"], PAL["ink2"]

fig = new_figure(112)

# ------------------------------------------------------------------ (A) schematic
ax = mm_axes(fig, 3, 66, 40, 38)
ax.set_xlim(0, 40); ax.set_ylim(0, 38); ax.axis("off")
ax.plot([1, 39], [19, 19], color=INK, lw=0.6, zorder=1)
for x0, w, lab, fc in [(3, 8, "24", PAL["light"]), (16, 8, "EDB", PAL["magenta_light"]), (29, 8, "26", PAL["light"])]:
    ax.add_patch(Rectangle((x0, 16.5), w, 5, fc=fc, ec=INK, lw=0.6, zorder=2))
    ax.text(x0 + w / 2, 19, lab, ha="center", va="center", fontsize=6)
for a, b in [(11, 16), (24, 29)]:
    ax.add_patch(Arc(((a + b) / 2, 21.5), b - a, 9, theta1=0, theta2=180, color=C_N, lw=1.0))
ax.add_patch(Arc((20, 16.5), 18, 14, theta1=180, theta2=360, color=C_G, lw=1.0))
ax.text(20, 29, "inclusion junctions", ha="center", va="bottom", fontsize=6)
ax.text(20, 7.5, "skip junction", ha="center", va="top", fontsize=6)
ax.text(20, 36.5, f"{gene('FN1')} exons 24 to 26", ha="center", va="top", fontsize=6)
ax.text(20, 1.5, "EDB share = inclusion / (inclusion + skip)", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1.5)

# ------------------------------------------------------------------ (B) group medians
ax = mm_axes(fig, 72, 66, 46, 38)
style_axes(ax)
rng = np.random.default_rng(3)
ty = 1 + rng.uniform(-0.22, 0.22, len(T))
gy = rng.uniform(-0.22, 0.22, len(G))
org = G.tissue.isin(list(ORGANS)).values
gy[org] = [0.0, 0.17, -0.17][:org.sum()]
ax.scatter(T.median_share * 100, ty, s=9, color=C_T, lw=0, zorder=3)
ax.scatter(G.median_share[~org] * 100, gy[~org], s=9, color=C_O, lw=0, zorder=3)
ax.scatter(G.median_share[org] * 100, gy[org], s=13, color=C_N, lw=0, zorder=4)
ax.axvline(LEADM, color=C_G, lw=0.7, ls=(0, (4, 3)), zorder=1)
ax.annotate("prostate, colon,\nstomach", (34, -0.24), xytext=(44, -0.62), fontsize=6, ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=1, shrinkB=1))
i = list(G.tissue).index("Liver")
ax.annotate("liver", (G.median_share.iloc[i] * 100, gy[i] - 0.03), xytext=(6, -0.62), fontsize=6, ha="center",
            va="center", arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=1, shrinkB=1))
ax.set_yticks([0, 1])
ax.set_yticklabels([f"GTEx tissues ({len(G)})", f"TCGA tumor\ntypes ({len(T)})"])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.85, 1.4)
ax.set_xlim(-1, 70)
ax.set_xticks([0, 20, 40, 60])
ax.set_xlabel("EDB share, group median (%)")
panel_letter(fig, ax, "B", dx_mm=-27)

# ------------------------------------------------------------------ (C) same organ, five sources
CX, CW = 149, 21
ax = mm_axes(fig, CX, 12, CW, 92)
style_axes(ax)
rows = []   # header string, or (label, median, lo, hi, color, filled)
hpa = s["hpa"]
for t, hk, head, tum in [("Prostate", "prostate", "Prostate", [("PRAD", "TCGA tumors")]),
                         ("Colon - Transverse", "colon", "Colon", [("COAD", "TCGA colon tumors"),
                                                                    ("READ", "TCGA rectal tumors")]),
                         ("Stomach", "stomach", "Stomach", [("STAD", "TCGA tumors")])]:
    rows.append(head)
    gg = s["gtex"][t]
    rows.append(("GTEx (recount3)", gg["median_share"], gg["ci_lo"], gg["ci_hi"], C_N, True))
    rows.append(("GTEx (consortium)", g4[t]["median_portal"], *g4[t]["ci_portal"], C_N, False))
    a = s["same_organ"][tum[0][0]]
    rows.append(("TCGA adjacent normal", a["adjacent_median"], *a["adjacent_ci"], C_N, False))
    h = hpa[hk]
    rows.append((f"HPA (n = {int(h['n_inf'])})", h["median_share"], h["ci_lo"], h["ci_hi"], C_N, False))
    for p, lab in tum:
        x = s["same_organ"][p]
        rows.append((lab, x["tumor_median"], *x["tumor_ci"], C_T, True))
n = len(rows)
labels, ys = [], []
W, H = fig.get_size_inches() / MM
for k, r in enumerate(rows):
    y = n - 1 - k
    if isinstance(r, str):
        ax.text(-0.02, y - 0.1, r, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7)
        continue
    lab, m, lo, hi, col, filled = r
    ax.plot([lo * 100, hi * 100], [y, y], color=col, lw=0.8, zorder=2)
    ax.scatter([m * 100], [y], s=14, facecolor=col if filled else "white", edgecolor=col, lw=0.8, zorder=3)
    labels.append(lab); ys.append(y)
ax.set_yticks(ys)
ax.set_yticklabels(labels)
ax.tick_params(axis="y", length=0)
ax.axvline(LEADM, color=C_G, lw=0.7, ls=(0, (4, 3)), zorder=1)
ax.set_xlim(0, 50)
ax.set_xticks([0, 20, 40])
ax.set_ylim(-0.7, n - 0.3)
ax.set_xlabel("EDB share (%)")
panel_letter(fig, ax, "C", dx_mm=-27)

# ------------------------------------------------------------------ (D) post-mortem strata
ax = mm_axes(fig, 16, 12, 102, 36)
style_axes(ax)
x0, ticks, tl = 0, [], []
order = ["ventilator (Hardy 0)", "fast death (Hardy 1-2)", "slow death (Hardy 3-4)", "ischemic Q1", "ischemic Q2",
         "ischemic Q3", "ischemic Q4"]
short = ["0", "1-2", "3-4", "Q1", "Q2", "Q3", "Q4"]
for t, name in ORGANS.items():
    d = PM[PM.tissue == t].set_index("stratum")
    xs = []
    for k, st in enumerate(order):
        x = x0 + k + (0.6 if k >= 3 else 0)
        r = d.loc[st]
        ax.plot([x, x], [r.ci_lo * 100, r.ci_hi * 100], color=C_N, lw=0.8, zorder=2)
        ax.scatter([x], [r.median_share * 100], s=14, color=C_N, lw=0, zorder=3)
        ticks.append(x); tl.append(short[k]); xs.append(x)
    ax.text((xs[0] + xs[-1]) / 2, 49, name, ha="center", va="bottom", fontsize=6)
    ax.text((xs[0] + xs[2]) / 2, 2.5, "Hardy scale", ha="center", va="bottom", fontsize=6)
    ax.text((xs[3] + xs[6]) / 2, 2.5, "ischemic time", ha="center", va="bottom", fontsize=6)
    x0 = xs[-1] + 2.2
ax.axhline(LEADM, color=C_G, lw=0.7, ls=(0, (4, 3)), zorder=1)
ax.set_xticks(ticks)
ax.set_xticklabels(tl)
ax.set_xlim(-0.8, x0 - 1.4)
ax.set_ylim(0, 50)
ax.set_yticks([0, 10, 20, 30, 40, 50])
ax.set_ylabel("EDB share, GTEx (%)")
panel_letter(fig, ax, "D", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
