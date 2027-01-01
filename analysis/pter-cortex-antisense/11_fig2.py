#!/usr/bin/env python3
"""Figure 2: inside GTEx the cortical PTER excess follows C1QL3 splicing; strand-aware single-nucleus counts place the
antisense RNA in neurons and leave little PTER in glia; cortical PTER protein is low.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import shutil

from common import *  # noqa: F401,F403

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F401,F403

NUM = json.load(open(HERE / "numbers.json"))
S = pd.read_csv(RES / "recount3_samples.tsv", sep="\t")
P = pd.read_csv(RES / "recount3_paired.tsv", sep="\t").set_index("feature")
T = pd.read_csv(RES / "tenx_umis.tsv", sep="\t")
SC = pd.read_csv(RES / "seaad_class.tsv", sep="\t").set_index("Class")
SS = pd.read_csv(RES / "seaad_subclass.tsv", sep="\t").set_index("Subclass")
PDB = pd.read_csv(RES / "proteomicsdb.tsv", sep="\t")
C_C1, C_PT, C_O = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(112)

# ------------------------------------------------------------------ (A) paired donors, cortex vs caudate
ax = mm_axes(fig, 30, 70, 40, 34)
style_axes(ax)
rows = [("PTER", f"{gene('PTER')} TPM"), ("C1QL3_J", f"{gene('C1QL3')} junction"), ("PTER_J", f"{gene('PTER')} junctions")]
for i, (k, lab) in enumerate(rows):
    a, s, b = P.loc[k, "larger"], P.loc[k, "same"], P.loc[k, "smaller"]
    y = len(rows) - 1 - i
    ax.barh(y, a, color=PAL["violet_mid"], height=0.62, lw=0)
    ax.barh(y, s, left=a, color=PAL["light"], height=0.62, lw=0)
    ax.barh(y, b, left=a + s, color=PAL["sage"], height=0.62, lw=0)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([lab for _, lab in rows][::-1])
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, P.loc["PTER", "donors"])
ax.set_xlabel(f"Donors ({int(P.loc['PTER', 'donors'])})")
ax.set_ylim(-0.6, 3.3)
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(color=PAL["violet_mid"], label="cortex higher"), Patch(color=PAL["light"], label="equal"),
                   Patch(color=PAL["sage"], label="caudate higher")], loc="upper center", ncol=3, fontsize=6,
          bbox_to_anchor=(0.42, 1.16), handlelength=0.8, columnspacing=0.8)
panel_letter(fig, ax, "A", dx_mm=-27)

# ------------------------------------------------------------------ (B, C) cortex samples
ctx = S[S.SMTSD == "Brain - Cortex"]
for j, (k, lab, col, letter) in enumerate([("C1QL3_J", f"{gene('C1QL3')} junction reads + 1", C_C1, "B"),
                                           ("PTER_J", f"{gene('PTER')} junction reads + 1", C_PT, "C")]):
    ax = mm_axes(fig, 88 + j * 45, 70, 34, 34)
    style_axes(ax)
    ax.scatter(ctx[k] + 1, ctx.PTER, s=4, color=col, lw=0, alpha=0.7, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(lab)
    ax.set_ylabel(f"{gene('PTER')} TPM" if j == 0 else "")
    ax.set_ylim(0.3, 200)  # lowest cortex PTER TPM is 0.35
    ax.set_xlim(0.8, 300)
    ax.set_xticks([1, 10, 100])
    ax.set_xticklabels(["1", "10", "100"])
    ax.set_yticks([1, 10, 100])
    ax.set_yticklabels(["1", "10", "100"])
    panel_letter(fig, ax, letter, dx_mm=-9 if j == 0 else -6)

# ------------------------------------------------------------------ (D) 10x: strand of UMIs over the shared exons
ax = mm_axes(fig, 14, 12, 40, 38)
style_axes(ax)
cls = [("neuron", "Neurons"), ("oligodendrocyte", "Oligo-\ndendro-\ncytes"), ("astrocyte", "Astro-\ncytes"),
       ("microglia", "Micro-\nglia"), ("OPC", "OPCs")]
w = T[T.window == "W"]
for i, (c, lab) in enumerate(cls):
    mn = int(w[(w.cell_class == c) & (w.strand == "-")].umis.sum())
    pl = int(w[(w.cell_class == c) & (w.strand == "+")].umis.sum())
    ax.bar(i - 0.19, mn, width=0.38, color=C_C1, lw=0)
    ax.bar(i + 0.19, pl, width=0.38, color=C_PT, lw=0)
ax.set_xticks(range(len(cls)))
ax.set_xticklabels([lab for _, lab in cls], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.set_ylabel("UMIs over the shared exons")
ax.legend(handles=[Patch(color=C_C1, label=f"{gene('C1QL3')} direction"), Patch(color=C_PT, label=f"{gene('PTER')} direction")],
          loc="upper right", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ (E) SEA-AD: sense PTER per nucleus by cell group
ax = mm_axes(fig, 84, 12, 30, 38)
style_axes(ax)
groups = [(SS.loc["VLMC & Perivascular"], "VLMC, perivascular", C_PT), (SS.loc["Immune"], "Microglia, immune", C_PT),
          (SS.loc["Astrocyte"], "Astrocytes", C_PT), (SS.loc["Endothelial"], "Endothelial", C_PT),
          (SS.loc["Oligodendrocyte"], "Oligodendrocytes", C_PT), (SS.loc["OPC"], "OPCs", C_PT),
          (SC.loc["Neuronal: Glutamatergic"], "Excitatory neurons", C_C1),
          (SC.loc["Neuronal: GABAergic"], "Inhibitory neurons", C_C1)]
for i, (r, lab, col) in enumerate(groups):
    ax.barh(len(groups) - 1 - i, r.PTER_per_nucleus_vs_all, color=col, height=0.62, lw=0)
ax.axvline(1, color=PAL["ink2"], lw=0.5, ls=(0, (3, 3)))
ax.set_yticks(range(len(groups)))
ax.set_yticklabels([lab for _, lab, _ in groups][::-1])
ax.tick_params(axis="y", length=0)
ax.set_xlabel(f"{gene('PTER')} UMIs per nucleus\n(relative to all nuclei)")
panel_letter(fig, ax, "E", dx_mm=-30)

# ------------------------------------------------------------------ (F) ProteomicsDB
ax = mm_axes(fig, 132, 12, 36, 38)
style_axes(ax)
hi = {"kidney": "kidney", "cerebral cortex": "cerebral cortex"}
other = PDB[~PDB.tissue.isin(hi)]
ax.scatter(other["rank"], other.log10_normalized_intensity, s=6, color=C_O, lw=0, zorder=3)
for t, lab in hi.items():
    r = PDB[PDB.tissue == t].iloc[0]
    ax.scatter([r["rank"]], [r.log10_normalized_intensity], s=12, color=C_C1 if t != "kidney" else C_PT, lw=0, zorder=4)
    ax.annotate(lab, (r["rank"], r.log10_normalized_intensity),
                xytext=(r["rank"] + (8 if t == "kidney" else -12), r.log10_normalized_intensity + (0.05 if t == "kidney" else -0.45)),
                fontsize=6, ha="left" if t == "kidney" else "center", va="center",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=1, shrinkB=1.5))
ax.set_xlabel(f"Tissue rank ({len(PDB)})")
ax.set_ylabel("PTER protein (log10 intensity)")
ax.set_ylim(3.2, 6.3)
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
