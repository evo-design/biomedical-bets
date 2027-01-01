#!/usr/bin/env python3
"""Figure 2 for tespa1-autoimmunity: fine-mapping favors R282C for the non-thyroid autoimmune and atopic signals and
conditioning favors it over the 13 closely linked variants, the thyroid signal follows a linked variant, and the
lymphoma signal cannot be resolved.
(A) marginal association of R282C, its 13 linked variants, and one rarer credible-set variant for four endpoints, with
the gene map; (B) SuSiE posterior of R282C in four credible sets; (C) two-variant conditional analysis for three
endpoints, with the partner's residual z signed relative to R282C; (D) the conditional analysis summarized for the 15
endpoints of Fig. 1B. Conditioning uses FinnGen's in-sample r2 (02_conditional.py).
Reads results/ and numbers.json; writes figures/fig2.{pdf,png} and copies the PNG to the site."""
import json
import math
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "tespa1-autoimmunity" / "fig2.png"
MINUS = "\u2212"
LEAD = "12:54963054:G:A"
Z = 1.96

C = {"AUTOIMMUNE_NONTHYROID": PAL["magenta"], "L12_ATOPIC": PAL["blue"], "E4_HYTHY_AI_STRICT": PAL["mid"],
     "C3_NONHODGKIN_EXALLC": PAL["violet"], "AUTOIMMUNE": PAL["ink2"]}
pairs = pd.read_csv(RES / "conditional_pairs.tsv", sep="\t")
pairs = pairs[pairs.ld == "finngen"]
calls = pd.read_csv(RES / "conditional_calls.tsv", sep="\t")
calls = calls[(calls.ld == "finngen") & (calls.r2_shift == 0)].set_index("endpoint")
EXTRA = N["conditional (02_conditional.py)"]["cs_extra"]

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: marginal association across the haplotype
axA = mm_axes(fig, 13, 64, 92, 34)
axG = mm_axes(fig, 13, 55, 92, 7)
LO, HI = 54.88, 56.42
names = {"AUTOIMMUNE_NONTHYROID": "Non-thyroid autoimmune", "L12_ATOPIC": "Atopic dermatitis",
         "E4_HYTHY_AI_STRICT": "Autoimmune hypothyroidism", "C3_NONHODGKIN_EXALLC": "Non-Hodgkin lymphoma"}
for ep in names:
    d = pairs[pairs.endpoint == ep].sort_values("pos")
    e = d[d.partner.isin(EXTRA)]
    d = d[~d.partner.isin(EXTRA)]
    xs = [54963054 / 1e6] + list(d.pos / 1e6)
    zs = [abs(d.z_lead.iloc[0])] + list(d.z_partner.abs())
    axA.plot(xs, zs, color=C[ep], lw=0.6, zorder=2)
    axA.scatter(xs[1:], zs[1:], s=8, color=C[ep], lw=0, zorder=3)
    axA.scatter(xs[:1], zs[:1], s=26, marker="D", color=C[ep], edgecolor="white", lw=0.4, zorder=4)
    axA.scatter(e.pos / 1e6, e.z_partner.abs(), s=10, color="white", edgecolor=C[ep], lw=0.7, zorder=3)
for i, ep in enumerate(names):
    x0, y = (54.95 if i % 2 == 0 else 55.62), (2.1 if i < 2 else 1.1)
    if i in (1, 2):
        x0, y = (55.62, 2.1) if i == 2 else (54.95, 1.1)
    axA.plot([x0, x0 + 0.08], [y, y], color=C[ep], lw=0.8)
    axA.scatter([x0 + 0.04], [y], s=8, color=C[ep], lw=0)
    axA.text(x0 + 0.1, y, names[ep], fontsize=6, va="center")
axA.annotate("R282C", (54.963, abs(pairs[pairs.endpoint == "L12_ATOPIC"].z_lead.iloc[0])), xytext=(55.03, 8.4),
             fontsize=6, va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=3))
axA.set_xlim(LO, HI)
axA.set_ylim(0, 9.1)
axA.set_xticks([])
axA.set_ylabel("Marginal |z|")
style_axes(axA)
axA.spines["bottom"].set_visible(False)
# gene map (protein-coding genes; selected labels) and partner positions
genes = pd.read_csv(RES / "genes_locus.tsv", sep="\t")
genes = genes[(genes.end >= LO * 1e6) & (genes.start <= HI * 1e6)]
for g in genes.itertuples():
    axG.add_patch(Rectangle((g.start / 1e6, 0.45), max((g.end - g.start) / 1e6, 0.004), 0.3, color=PAL["mid"], lw=0))
for gname, dx in (("TESPA1", 0.0), ("CD63", 0.0), ("RPS26", -0.02), ("SMARCC2", 0.01), ("IL23A", 0.04)):
    g = genes[genes.gene == gname].iloc[0]
    axG.text((g.start + g.end) / 2e6 + dx, 0.0, gene(gname), fontsize=6, ha="center", va="center")
orc = genes[genes.gene.str.startswith("OR")]
axG.text((orc.start.min() + orc.end.max()) / 2e6, 0.0, "olfactory receptor cluster", fontsize=6, ha="center", va="center")
part = pairs[pairs.endpoint == "AUTOIMMUNE"].drop_duplicates("partner")
p13 = part[~part.partner.isin(EXTRA)]
pex = part[part.partner.isin(EXTRA)]
axG.scatter(p13.pos / 1e6, [1.05] * len(p13), marker="|", s=14, color=INK, lw=0.6)
axG.scatter(pex.pos / 1e6, [1.05] * len(pex), marker="|", s=14, color=PAL["mid"], lw=0.6)
axG.scatter([54963054 / 1e6], [1.05], marker="|", s=14, color=INK, lw=1.2)
axG.set_xlim(LO, HI)
axG.set_ylim(-0.4, 1.35)
axG.axis("off")
axG.text(HI, -0.95, "chr12 (GRCh38): 54.9 to 56.4 Mb", fontsize=6, ha="right", va="center")
panel_letter(fig, axA, "A", dx_mm=-12, dy_mm=0)

# ------------------------------------------------------------------ B: SuSiE posterior of R282C
cs = pd.read_csv(RES / "susie_cs.tsv", sep="\t").set_index("endpoint")
rowsB = [("L12_ATOPIC", "Atopic dermatitis", PAL["blue"]), ("ALLERG_RHINITIS", "Allergic rhinitis", PAL["blue"]),
         ("AUTOIMMUNE_NONTHYROID", "Autoimmune, non-thyroid", PAL["magenta"]), ("AUTOIMMUNE", "Autoimmune, all", PAL["ink2"])]
axB = mm_axes(fig, 141, 64, 29, 34)
for i, (ep, lab, col) in enumerate(rowsB):
    axB.barh(i - 0.17, cs.loc[ep, "alpha_r282c"], height=0.32, color=col, lw=0)
    axB.barh(i + 0.17, cs.loc[ep, "alpha_next"], height=0.32, color=PAL["mid2"], lw=0)
axB.set_yticks(range(len(rowsB)))
axB.set_yticklabels([r[1] for r in rowsB])
axB.set_ylim(len(rowsB) - 0.5, -0.5)
axB.set_xlim(0, 1)
axB.set_xticks([0, 0.5, 1])
axB.set_xticklabels(["0", "0.5", "1"])
axB.set_xlabel("Posterior probability\nin the credible set")
axB.tick_params(axis="y", length=0)
style_axes(axB)
axB.spines["left"].set_visible(False)
panel_letter(fig, axB, "B", dx_mm=-32, dy_mm=0)

# ------------------------------------------------------------------ C: conditional z for three endpoints
axC = mm_axes(fig, 15, 11, 40, 34)
YLO = -2.5
axC.add_patch(Rectangle((Z, -Z), 5.0 - Z, 2 * Z, color=PAL["faint"], lw=0, zorder=0))
axC.axvline(Z, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axC.axhline(Z, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axC.axhline(-Z, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axC.axhline(0, color=PAL["light"], lw=0.5, zorder=1)
for ep, filled in (("E4_HYTHY_AI_STRICT", True), ("AUTOIMMUNE", False), ("AUTOIMMUNE_NONTHYROID", True)):
    d = pairs[pairs.endpoint == ep]
    y = d.z_partner_given_lead * d.z_lead.apply(lambda v: 1.0 if v > 0 else -1.0)
    axC.scatter(d.z_lead_given_partner.abs(), y, s=12, color=C[ep] if filled else "white",
                edgecolor=C[ep], lw=0.8, zorder=3)
axC.text(4.9, -1.75, "R282C preferred", fontsize=6, ha="right", va="center")
axC.set_xlim(0, 5.0)
axC.set_ylim(YLO, 3.5)
axC.set_xticks([0, 1, 2, 3, 4, 5])
axC.set_yticks([-2, -1, 0, 1, 2, 3])
axC.set_yticklabels([f"{MINUS}2", f"{MINUS}1", "0", "1", "2", "3"])
axC.set_xlabel("|z| of R282C given partner")
axC.set_ylabel("z of partner given R282C\n(sign: same direction as R282C)")
style_axes(axC)
for i, (ep, lab, filled) in enumerate((("AUTOIMMUNE_NONTHYROID", "Non-thyroid", True), ("AUTOIMMUNE", "All autoimmune", False),
                                       ("E4_HYTHY_AI_STRICT", "Hypothyroidism", True))):
    y = 3.3 - i * 0.36
    axC.scatter([2.75], [y], s=12, color=C[ep] if filled else "white", edgecolor=C[ep], lw=0.8)
    axC.text(2.92, y, lab, fontsize=6, va="center")
panel_letter(fig, axC, "C", dx_mm=-12, dy_mm=1)

# ------------------------------------------------------------------ D: summary over 15 endpoints
rowsD = [("AUTOIMMUNE_NONTHYROID", "Autoimmune, non-thyroid", PAL["magenta"]),
         ("AUTOIMMUNE", "Autoimmune, all", PAL["ink2"]),
         ("D3_SARCOIDOSIS", "Sarcoidosis", PAL["magenta"]), ("T1D", "Type 1 diabetes", PAL["magenta"]),
         ("K11_COELIAC", "Celiac disease", PAL["magenta"]), ("L12_PSORIASIS", "Psoriasis", PAL["magenta"]),
         ("M13_RHEUMA", "Rheumatoid arthritis", PAL["magenta"]), ("K11_IBD_STRICT", "Inflammatory bowel disease", PAL["magenta"]),
         ("E4_HYTHY_AI_STRICT", "Autoimmune hypothyroidism", PAL["mid"]),
         ("L12_ATOPIC", "Atopic dermatitis", PAL["blue"]), ("ALLERG_RHINITIS", "Allergic rhinitis", PAL["blue"]),
         ("J10_ASTHMA_EXMORE", "Asthma", PAL["blue"]), ("ASTHMA_CHILD_EXMORE", "Childhood asthma", PAL["blue"]),
         ("C3_NONHODGKIN_EXALLC", "Non-Hodgkin lymphoma", PAL["violet"]),
         ("CD2_NONFOLLICULAR_LYMPHOMA_EXALLC", "Non-follicular lymphoma", PAL["violet"])]
CALL = {"PASS": "R282C", "PARTNER_PREFERRED": "partner", "INCONCLUSIVE": "unresolved"}
axD = mm_axes(fig, 105, 11, 42, 36)
for i, (ep, lab, col) in enumerate(rowsD):
    a = calls.loc[ep, "min_abs_z_lead_given_partner"]
    b = calls.loc[ep, "max_abs_z_partner_given_lead"]
    axD.plot([min(a, b), max(a, b)], [i, i], color=PAL["light"], lw=1.2, zorder=1, solid_capstyle="butt")
    axD.scatter([a], [i], s=12, color=col, edgecolor=col, lw=0.8, zorder=3)
    same = bool(calls.loc[ep, "strongest_same_direction"])
    axD.scatter([b], [i], s=12 if same else 13, marker="o" if same else "s", color="white", edgecolor=col, lw=0.8,
                zorder=3)
    axD.text(5.15, i, CALL[calls.loc[ep, "call"]], fontsize=6, va="center", ha="left")
axD.axvline(Z, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=0)
axD.set_yticks(range(len(rowsD)))
axD.set_yticklabels([r[1] for r in rowsD])
axD.set_ylim(len(rowsD) - 0.5, -2.4)
axD.set_xlim(0, 5)
axD.set_xticks([0, 1, 2, 3, 4, 5])
axD.set_xlabel("Conditional |z|")
axD.tick_params(axis="y", length=0)
style_axes(axD)
axD.spines["left"].set_visible(False)
axD.scatter([0.25], [-1.95], s=12, color=PAL["ink2"], lw=0)
axD.text(0.42, -1.95, "R282C, weakest", fontsize=6, va="center")
axD.scatter([2.85], [-1.95], s=12, color="white", edgecolor=PAL["ink2"], lw=0.8)
axD.text(3.02, -1.95, "partner, strongest", fontsize=6, va="center")
axD.scatter([2.85], [-1.0], s=13, marker="s", color="white", edgecolor=PAL["ink2"], lw=0.8)
axD.text(3.02, -1.0, "partner, opposite direction", fontsize=6, va="center")
panel_letter(fig, axD, "D", dx_mm=-35, dy_mm=1)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(f"{OUT}.png", SITE)
print("wrote", OUT, "and", SITE)
