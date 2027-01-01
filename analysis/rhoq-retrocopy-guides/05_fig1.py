"""Figure 1: RHOQ guides that can cut the three processed copies deplete cells; guides that cannot, barely do."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
OUT = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "rhoq-retrocopy-guides"
COPYCOL = {0: PAL["mid"], 1: PAL["lavender"], 2: PAL["blue"], 3: PAL["magenta"]}

S = pd.read_csv(RES / "guide_scores.tsv", sep="\t")
C = pd.read_csv(RES / "guide_copy_summary.tsv", sep="\t")
cons = C.drop_duplicates(["library", "construct"]).set_index("construct").construct_copies_cut
S["copies"] = S.guide.map(cons).astype(int)
cop = pd.read_csv(RES / "copies.tsv", sep="\t")
sites = pd.read_csv(RES / "guide_sites.tsv", sep="\t", dtype={"any_mm_pos": str, "pam_mm_pos": str})
PM = {lib: pd.read_csv(RES / f"guide_per_model_{lib}.tsv", sep="\t", index_col=0) for lib in ("Avana", "KY", "Humagne")}
dep = pd.read_csv(RES / "depmap_rhoq_by_model.tsv", sep="\t", index_col=0)
d2 = pd.read_csv(RES / "demeter2_rhoq.tsv", sep="\t", index_col=0)
ml = pd.read_csv(RES / "mouse_lines.tsv", sep="\t")

fig = new_figure(height_mm=122)
W = 171.9

# ---------------------------------------------------------------- A: genomes
ax = mm_axes(fig, 4, 68, 74, 48)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-2.5, dy_mm=-1.5)
rows = [("Human", "human"), ("Bonobo", "bonobo"), ("Orangutan", "orangutan"), ("Mouse", "mouse")]
ys = [86, 62, 40, 18]
for (lab, sp), y in zip(rows, ys):
    ax.text(0, y, lab, ha="left", va="center", fontsize=7)
    # parent gene: five exons joined by a line
    x0 = 22
    ax.plot([x0, x0 + 20], [y, y], color=INK, lw=0.6)
    for i, w in enumerate((2.0, 1.2, 1.4, 1.2, 4.2)):
        xs = x0 + [0, 3.5, 7.5, 11.5, 15.8][i]
        ax.add_patch(Rectangle((xs, y - 2.4), w, 4.8, color=PAL["blue"], lw=0))
    ax.text(x0 + 10, y - 7.5, gene("RHOQ") if sp != "mouse" else gene("Rhoq"), ha="center", va="center", fontsize=6)
    cps = cop[(cop.species == sp) & ~cop.spliced].sort_values(["chrom_name", "start"])
    if sp == "human":
        labels = []
        for _, r in cps.iterrows():
            hp = r.host_mane_position if isinstance(r.host_mane_position, str) else ""   # host gene from 01_copies.py
            labels.append(f"{r.chrom} {r.start / 1e6:.2f} Mb" + (" (in " + gene(hp.split()[0]) + ")" if hp else ""))
        order = np.argsort([0 if "chr2 130" in l else 1 if "chr2 131" in l else 2 for l in labels])
        labels = [labels[i] for i in order]
    for j in range(len(cps)):
        xs = 52 + j * 11
        ax.add_patch(Rectangle((xs, y - 2.4), 7, 4.8, color=PAL["magenta"], lw=0))
    if sp == "human":
        for j, l in enumerate(labels):
            ax.text(52 + j * 11 + 3.5, y + 5.5 + (j % 2) * 0, "", fontsize=5)
        ax.text(52, y - 7.5, "; ".join(l.replace(" Mb", "") for l in labels[:2]) + " Mb;", ha="left", va="center", fontsize=5.5)
        ax.text(52, y - 13, labels[2], ha="left", va="center", fontsize=5.5)
    if len(cps) == 0:
        ax.text(52, y, "no processed copy", ha="left", va="center", fontsize=6)
ax.text(32, 99, "Parent gene", ha="center", va="center", fontsize=6)
ax.text(70, 99, "Processed copies", ha="center", va="center", fontsize=6)

# ---------------------------------------------------------------- B: guide depletion
ax = mm_axes(fig, 116, 70, 52, 46)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-34)
# labels from DepMap's perfect-match site count (n_alignments) and, for single-site guides, whether the guide
# construct can cut any copy ("listed unique") or none ("unique")
cut_of = C.groupby("construct").construct_copies_cut.max()
lab_of = {}
for r in S.itertuples():
    n = int(r.n_alignments)
    lab_of[r.guide] = f"{r.library}, " + (f"{n} sites" if n > 1 else "listed unique" if cut_of[r.guide] > 0 else "unique")
order = ["ACCGTCTTCGACCACTACGC", "TGCCAACGACGCCTTCCCGG", "GCTGATGCTCAAGTGCGTGG", "GGTAAGATAAAGGCCTCAGA",
         "GCGTAGTGGTCGAAGACGG", "TGCAGTCAGCGTCACCGTG", "CGGTCATTGGGTAAGATAA", "GAGGCTTACCTGCGTAGTGGTCG",
         "TCAGGAAGACTATGACCGTCTGA"]
ypos = {g: i + (1 if i >= 4 else 0) + (1 if i >= 7 else 0) for i, g in enumerate(order)}
for g in order:
    r = S[S.guide == g].iloc[0]
    v = PM[r.library].loc[g].dropna()
    y = -ypos[g]
    ax.plot([v.quantile(0.25), v.quantile(0.75)], [y, y], color=COPYCOL[r.copies], lw=1.6, solid_capstyle="butt", alpha=0.55)
    ax.scatter([r.global_scaled], [y], s=16, color=COPYCOL[r.copies], edgecolor=INK, linewidth=0.3, zorder=3)
ax.set_yticks([-ypos[g] for g in order])
ax.set_yticklabels([lab_of[g].strip() for g in order])
ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.axvline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.set_xlim(-0.25, 1.75)
ax.set_ylim(-11.6, 0.6)
ax.set_xlabel("Depletion (0 = nonessential, 1 = essential)")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
for k, lab in ((0, "cuts no copy"), (1, "1 copy"), (2, "2 copies"), (3, "3 copies")):
    ax.scatter([], [], s=14, color=COPYCOL[k], edgecolor=INK, linewidth=0.3, label=lab)
ax.legend(loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)

# ---------------------------------------------------------------- C: mismatch map
ax = mm_axes(fig, 25, 9, 50, 44)
panel_letter(fig, ax, "C", dx_mm=-21)
guides_c = [("GCGTAGTGGTCGAAGACGG", "KY 1"), ("TGCAGTCAGCGTCACCGTG", "KY 2"), ("ACCGTCTTCGACCACTACGC", "Avana")]
locs = [("copy_chr2_130.21Mb", "chr2 130.21"), ("copy_chr2_131.46Mb", "chr2 131.46"), ("copy_chr14", "chr14")]
row = 0
yt, yl = [], []
for g, gl in guides_c:
    L = len(g)
    for lc, ll in locs:
        r = sites[(sites.guide == g) & (sites.locus == lc)].iloc[0]
        mm = [int(x) for x in str(r.any_mm_pos).split(",") if x not in ("", "nan")]
        off = 20 - L  # right-align so that the PAM columns line up
        for p in range(1, L + 1):
            col = PAL["magenta"] if p in mm else PAL["light"]
            ax.add_patch(Rectangle((off + p - 1 + 0.08, -row - 0.42), 0.84, 0.84, color=col, lw=0))
        pam = str(r.any_pam)
        ok = pam[1:] == "GG"
        for k, b in enumerate(pam):
            ax.add_patch(Rectangle((20.6 + k + 0.08, -row - 0.42), 0.84, 0.84, color=PAL["blue"] if ok else PAL["wheat"], lw=0))
            ax.text(20.6 + k + 0.5, -row, b, ha="center", va="center", fontsize=4.5)
        yt.append(-row)
        yl.append(f"{gl} · {ll}")
        row += 1
    row += 0.5
ax.set_xlim(-0.2, 24)
ax.set_ylim(-row + 0.2, 0.8)
ax.set_yticks(yt)
ax.set_yticklabels(yl, fontsize=5.5)
ax.set_xticks([0.5, 9.5, 19.5, 22.1])
ax.set_xticklabels(["1", "10", "20", "PAM"])
ax.tick_params(axis="both", length=0)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_xlabel("Guide position (PAM-distal to PAM-proximal)")

# ---------------------------------------------------------------- D: same models
ax = mm_axes(fig, 88, 13, 30, 40)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-8)
A, K = PM["Avana"], PM["KY"]
both = sorted(A.columns.intersection(K.columns))
x = A.loc["ACCGTCTTCGACCACTACGC", both]
y = K.loc["GCGTAGTGGTCGAAGACGG", both]
ok = x.notna() & y.notna()
ax.scatter(x[ok].clip(-0.8, 2.9), y[ok].clip(-0.8, 2.9), s=3, color=PAL["magenta"], alpha=0.6, lw=0)
ax.plot([-1, 3], [-1, 3], color=PAL["mid"], lw=0.5, ls="--")
ax.set_xlim(-0.8, 2.9)
ax.set_ylim(-0.8, 2.9)
ax.set_xticks([0, 1, 2])
ax.set_yticks([0, 1, 2])
ax.set_aspect("equal", adjustable="box")
ax.set_xlabel("Avana unique guide")
ax.set_ylabel("KY listed-unique guide 1")

# ---------------------------------------------------------------- E: methods and species
ax = mm_axes(fig, 132, 13, 37, 40)
style_axes(ax)
panel_letter(fig, ax, "E", dx_mm=-9)
sets = [("CRISPR,\nDepMap", -dep.gene_effect.dropna().values, PAL["magenta"]),
        ("RNAi,\nDEMETER2", d2.scaled.dropna().values, PAL["blue"]),
        ("CRISPR,\nmouse", ml.Rhoq.values, PAL["sage"])]
rng = np.random.default_rng(1)
for i, (lab, v, col) in enumerate(sets):
    xs = i + rng.uniform(-0.28, 0.28, len(v)) if len(v) > 20 else i + np.linspace(-0.15, 0.15, len(v))
    ax.scatter(xs, np.clip(v, -1.2, 2.4), s=2 if len(v) > 20 else 6, color=col, alpha=0.35 if len(v) > 20 else 0.9, lw=0)
    ax.plot([i - 0.35, i + 0.35], [np.median(v)] * 2, color=INK, lw=0.8)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.axhline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s[0] for s in sets], fontsize=5.5)
ax.set_ylim(-1.25, 2.45)
ax.set_ylabel(f"{gene('RHOQ')} depletion")
ax.tick_params(axis="x", length=0)

audit_text(fig)
OUT.mkdir(exist_ok=True)
save(fig, str(OUT / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(OUT / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
