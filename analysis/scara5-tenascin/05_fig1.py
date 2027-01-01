"""Figure 1: alleles that lower plasma SCARA5 raise tenascin-C, tenascin-N, and matrilin-2."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, LEADS, RES, SITE, V  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

loc = pd.read_csv(RES / "locus.tsv", sep="\t")
al = pd.read_csv(RES / "allelic_series.tsv", sep="\t")
ra = pd.read_csv(RES / "ratios.tsv", sep="\t")
rep = pd.read_csv(RES / "replication.tsv", sep="\t")
cat = pd.read_csv(RES / "catalog_rows.tsv", sep="\t")
genes = pd.read_csv(RES / "genes.tsv", sep="\t")
C_REC, C_TNC, C_MATN2, C_TNN, C_OTHER, C_CSF = PAL["blue"], PAL["magenta"], PAL["violet"], PAL["sage"], PAL["mid"], PAL["dusty"]
fig = new_figure(height_mm=112)

# A: SCARA5 (below the axis) and TNC (above) association across the window, with genes
ax = mm_axes(fig, 13, 72, 96, 34)
style_axes(ax)
x = loc.base_pair_location / 1e6
lt = -np.log10(loc.p_value_tnc.clip(lower=1e-300))
ls = -np.log10(loc.p_value_scara5.clip(lower=1e-300))
ax.scatter(x, lt, s=2.2, color=C_TNC, lw=0)
ax.scatter(x, -ls, s=2.2, color=C_REC, lw=0)
ax.axhline(0, color=PAL["ink2"], lw=0.4)
for rs in LEADS:
    ax.axvline(V[rs][1] / 1e6, color=PAL["ink2"], lw=0.35, ls=(0, (2, 1.5)), zorder=0)
ax.set_xlim(27.55, 28.10)
ax.set_ylim(-330, 330)
ax.set_yticks([-300, -150, 0, 150, 300])
ax.set_yticklabels(["300", "150", "0", "150", "300"])
ax.set_ylabel("−log$_{10}$ P")
ax.text(27.56, 300, "TNC", fontsize=6, va="center")
ax.text(27.56, -300, "SCARA5", fontsize=6, va="center")
ax.set_xticklabels([])
panel_letter(fig, ax, "A", dx_mm=-11)
gx = mm_axes(fig, 13, 60, 96, 10)
gx.set_xlim(27.55, 28.10)
gx.set_ylim(-1.5, 1.2)
for s_ in ("top", "right", "left"):
    gx.spines[s_].set_visible(False)
gx.set_yticks([])
for i, g in enumerate(genes.itertuples()):
    a, b = max(g.start / 1e6, 27.55), min(g.end / 1e6, 28.10)
    yy = 0.45 if i % 2 == 0 else -0.35
    gx.plot([a, b], [yy, yy], color=C_REC if g.external_name == "SCARA5" else PAL["ink2"], lw=2.2 if g.external_name == "SCARA5" else 1.4,
            solid_capstyle="butt")
    gx.text((a + b) / 2, yy + (0.5 if yy > 0 else -0.55), gene(g.external_name), fontsize=5.5, ha="center", va="center")
gx.set_xlabel("Chromosome 8 position (Mb, GRCh38)")

# B: ligand change against SCARA5 change at the four leads (SCARA5-lowering alleles)
ax = mm_axes(fig, 128, 60, 40, 46)
style_axes(ax)
mk = {"rs2685412": "o", "rs1996775": "s", "rs11783561": "^", "rs77422482": "D"}
for lig, col in [("TNC", C_TNC), ("MATN2", C_MATN2), ("TNN", C_TNN)]:
    r = ra[ra.ligand == lig]
    xx = np.linspace(-0.3, 0, 10)
    ax.plot(xx, r.ivw.iloc[0] * xx, color=col, lw=0.6, ls=(0, (3, 1.5)), zorder=1)
    for rs in LEADS:
        g = al[al.lead == rs].set_index("protein")
        ax.errorbar(g.loc["SCARA5", "beta"], g.loc[lig, "beta"], xerr=1.96 * g.loc["SCARA5", "se"],
                    yerr=1.96 * g.loc[lig, "se"], fmt=mk[rs], ms=3.2, color=col, mec="white", mew=0.3, elinewidth=0.5,
                    capsize=0, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.4)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_xlim(-0.31, 0.01)
ax.set_ylim(-0.02, 0.42)
ax.set_xlabel("SCARA5 change per allele (SD)")
ax.set_ylabel("Matrix protein change per allele (SD)")
h = [Line2D([], [], color=c, marker="o", ls="", ms=3, mec="white", mew=0.3, label=l)
     for l, c in [("TNC", C_TNC), ("MATN2", C_MATN2), ("TNN", C_TNN)]]
h += [Line2D([], [], color=PAL["ink2"], marker=mk[rs], ls="", ms=3, label=rs) for rs in LEADS]
ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.6, 1.02), fontsize=5.5, ncol=2, borderaxespad=0.1,
          handletextpad=0.1, columnspacing=0.6)
panel_letter(fig, ax, "B", dx_mm=-11)

# C: rs2685412-G on the nine Olink proteins of the window
ax = mm_axes(fig, 13, 10, 36, 34)
style_axes(ax)
order = ["SCARA5", "TNC", "MATN2", "TNN", "VWF", "TNXB", "TNR", "CLU", "PRELP"]
col = {"SCARA5": C_REC, "TNC": C_TNC, "MATN2": C_MATN2, "TNN": C_TNN}
g = al[al.lead == "rs2685412"].set_index("protein")
for i, p in enumerate(order):
    ax.barh(len(order) - 1 - i, g.loc[p, "z"], height=0.6, color=col.get(p, C_OTHER), lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(range(len(order))[::-1])
ax.set_yticklabels(order)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-50, 55)
ax.set_xlabel("z, rs2685412-G")
panel_letter(fig, ax, "C", dx_mm=-11)

# D: plasma TNC per TNC-raising allele on three platforms (95% CI; cataloged rows: SE from the reported p)
ax = mm_axes(fig, 84, 10, 30, 34)
style_axes(ax)
items = []
u = al[(al.lead == "rs2685412") & (al.protein == "TNC")].iloc[0]
items.append(("UK Biobank, Olink", u.beta, u.se))
for c, nm in [("Qatar", "Qatar, SomaScan"), ("Niu", "Children, mass spec.")]:
    r = rep[(rep.cohort == c) & (rep.variant == "rs2685412")].iloc[0]
    items.append((nm, r.beta, r.se))
for acc, rs, nm, sign in [("GCST90249798", "rs2685412", "Fenland, SomaScan", -1),
                          ("GCST90088611", "rs2685417", "Iceland, SomaScan*", 1)]:
    r = cat[(cat.acc == acc) & (cat.variant == rs)].iloc[0]
    b = sign * r.beta
    items.append((nm, b, abs(b) / norm.isf(r.p / 2)))
yv = np.arange(len(items))[::-1]
for yi, (nm, b, se) in zip(yv, items):
    ax.plot([b - 1.96 * se, b + 1.96 * se], [yi, yi], color=C_TNC, lw=0.8)
    ax.scatter([b], [yi], s=10, color=C_TNC, lw=0.3, edgecolor="white", zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(yv)
ax.set_yticklabels([i[0] for i in items])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.05, 0.5)
ax.set_ylim(-0.6, len(items) - 0.4)
ax.set_xlabel("TNC change per allele (SD)")
panel_letter(fig, ax, "D", dx_mm=-34)

# E: plasma and cerebrospinal fluid at rs1996775-C (z)
ax = mm_axes(fig, 136, 10, 32, 34)
style_axes(ax)
prots = ["SCARA5", "TNC", "TNN", "MATN2"]
sets = [("plasma", "Plasma, UK Biobank", "o", None), ("CSF 2024", "CSF, SomaScan", "s", C_CSF),
        ("CSF 2026", "CSF, Olink", "^", C_CSF)]
off = {"plasma": 0.22, "CSF 2024": 0, "CSF 2026": -0.22}
for key, lab, m, c in sets:
    for i, p in enumerate(prots):
        if key == "plasma":
            z = al[(al.lead == "rs1996775") & (al.protein == p)].z
        else:
            z = rep[(rep.cohort == key) & (rep.protein == p) & (rep.variant == "rs1996775")].z
        if len(z) == 0:
            continue
        yi = len(prots) - 1 - i + off[key]
        cc = col[p] if key == "plasma" else c
        ax.plot([0, z.iloc[0]], [yi, yi], color=PAL["light"], lw=1.2, solid_capstyle="butt", zorder=1)
        ax.scatter([z.iloc[0]], [yi], s=10, marker=m, color=cc, lw=0.3, edgecolor="white", zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(range(len(prots))[::-1])
ax.set_yticklabels(prots)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-15, 20)
ax.set_xlabel("z, rs1996775-C")
h = [Line2D([], [], color=PAL["ink2"], marker=m, ls="", ms=3, label=lab) for _, lab, m, _ in sets]
ax.set_ylim(-2.1, 3.6)
ax.legend(handles=h, loc="lower right", fontsize=5.5, borderaxespad=0.1, handletextpad=0.2)
panel_letter(fig, ax, "E", dx_mm=-13)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("figure 1 written")
