"""Figure 2: what a c.781+1 substitution may do, population records at the donor, and the cautions."""
import csv
import json
import re
import shutil

import numpy as np
from scipy import stats

from common import HERE, RES, FIG, SITE
from figstyle import new_figure, mm_axes, style_axes, panel_letter, save, audit_text, PAL, INK, gene

N = json.load(open(HERE / "numbers.json"))


def tsv(name):
    with open(RES / name) as f:
        return list(csv.DictReader(f, delimiter="\t"))


fig = new_figure(height_mm=98)

# ---------- A: model predictions at the named sites ----------
sm = tsv("splice_models.tsv")
ax = mm_axes(fig, 13, 58, 50, 34)
style_axes(ax)
groups = [("EBF3 c.781", "MANE donor (c.781)", "MANE\ndonor"), ("EBF3 c.781", "upstream donor (c.754)", "upstream\ndonor"),
          ("EBF3 c.781", "exon 8 acceptor", "exon 8\nacceptor"), ("WT1", "+KTS donor", f"{gene('WT1')}\n+KTS"),
          ("WT1", "-KTS donor", f"{gene('WT1')}\n\u2212KTS")]
rng = np.random.default_rng(2)
for k, (pre, site, lab) in enumerate(groups):
    rr = [r for r in sm if r["variant"].startswith(pre) and r["site"] == site]
    sa = [float(r["spliceai_delta"]) for r in rr]
    pg = [float(r["pangolin_brain_delta"]) for r in rr]
    ax.scatter(k - 0.15 + rng.uniform(-0.06, 0.06, len(sa)), sa, s=9, marker="o", color=PAL["blue"], lw=0,
               label="SpliceAI" if k == 0 else None, zorder=3)
    ax.scatter(k + 0.15 + rng.uniform(-0.06, 0.06, len(pg)), pg, s=9, marker="s", color=PAL["magenta"], lw=0,
               label="Pangolin (brain)" if k == 0 else None, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5)
ax.axvline(2.5, color=PAL["mid"], lw=0.5, ls=":")
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[2] for g in groups], fontsize=5.5)
ax.set_ylim(-1, 0.15)
ax.set_xlim(-0.5, len(groups) - 0.5)
ax.set_ylabel("Predicted change in site score")
ax.legend(loc="center", bbox_to_anchor=(0.42, 0.3), fontsize=5.5, handletextpad=0.2, borderaxespad=0.1)
ax.text(1.0, 0.11, "c.781+1/+2 substitutions", ha="center", va="center", fontsize=5.5)
ax.text(3.5, 0.11, "Frasier variants", ha="center", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------- B: canonical splice alleles at the 32 MANE splice sites ----------
sites = [r for r in tsv("splice_site_alleles.tsv") if not r["site"].startswith("short")]
ax = mm_axes(fig, 78, 58, 90, 34)
style_axes(ax)
x = np.arange(len(sites))
w = 0.28
for off, key, c, lab in [(-w, "gnomad_exome", PAL["blue"], "gnomAD exomes"),
                         (0, "gnomad_genome", PAL["sage"], "gnomAD genomes"),
                         (w, "aou", PAL["peach"], "All of Us genomes")]:
    ax.bar(x + off, [int(r[key]) for r in sites], width=w, color=c, lw=0, label=lab)
k8 = [i for i, r in enumerate(sites) if r["site"] == "donor_exon8"][0]
ax.axvspan(k8 - 0.5, k8 + 0.5, color=PAL["magenta_light"], zorder=0, lw=0)
ax.text(k8 + 0.8, 26, "exon 8\nMANE donor", ha="left", va="top", fontsize=5.5)
ticks = [i for i, r in enumerate(sites) if r["site"].startswith("donor")]
ax.set_xticks(ticks)
ax.set_xticklabels([re.sub(r"\D", "", sites[i]["site"]) for i in ticks], fontsize=5.5)
ax.set_xlim(-0.8, len(sites) - 0.2)
ax.set_xlabel("Splice donor (tick) and acceptor sites, by exon")
ax.set_ylabel("Alleles at \u00b11,2 positions")
ax.legend(loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------- C: c.781+1G>T frequency by cohort ----------
c = N["c781p1GT"]
rows = [("UK Biobank exomes\n(European, gnomAD)", c["ukb_ac"], c["ukb_an"], PAL["blue"]),
        ("Other gnomAD exomes\n(European)", c["nonukb_ac"], c["nonukb_an"], PAL["mid"]),
        ("All of Us\n(European)", c["aou_eur_ac"], c["aou_eur_an"], PAL["mid"]),
        ("All of Us\n(African)", c["aou_afr_ac"], c["aou_afr_an"], PAL["mid"])]
ax = mm_axes(fig, 37, 10, 32, 36)
style_axes(ax)
for k, (lab, ac, an, col) in enumerate(rows):
    lo = stats.chi2.ppf(0.025, 2 * ac) / 2 if ac else 0.0
    hi = stats.chi2.ppf(0.975, 2 * ac + 2) / 2
    y = len(rows) - 1 - k
    ax.hlines(y, 1e5 * lo / an, 1e5 * hi / an, color=col, lw=1.0)
    ax.scatter([1e5 * ac / an], [y], s=12, color=col, zorder=3, lw=0)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.5)
ax.set_xlabel("Alleles per 100,000")
ax.set_xlim(0, 7)
ax.set_ylim(-0.5, len(rows) - 0.5)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "C", dx_mm=-31)

# ---------- D: AlphaFold confidence along EBF3 ----------
pl = tsv("alphafold_plddt.tsv")
ax = mm_axes(fig, 85, 10, 36, 36)
style_axes(ax)
res = np.array([int(r["residue"]) for r in pl])
val = np.array([float(r["plddt"]) for r in pl])
ax.axvspan(251.5, 260.5, color=PAL["magenta_light"], lw=0, zorder=0)
ax.plot(res, val, color=PAL["blue"], lw=0.6)
ax.axhline(70, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_xlim(180, 340)
ax.set_ylim(20, 100)
ax.set_xlabel("EBF3 residue")
ax.set_ylabel("AlphaFold pLDDT")
ax.text(263, 26, "252-260", ha="left", va="bottom", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------- E: Genebass pLoF burden ----------
gb = tsv("genebass_burden.tsv")
order = ["Hereditary ataxia (G11)", "Fluid intelligence score", "Epilepsy (G40)", "Epilepsy (custom)",
         "Infantile cerebral palsy (G80)", "Specific developmental disorders of speech and language (F80)",
         "Specific developmental disorders of scholastic skills (F81)"]
short = {"Specific developmental disorders of speech and language (F80)": "Speech, language (F80)",
         "Specific developmental disorders of scholastic skills (F81)": "Scholastic skills (F81)",
         "Infantile cerebral palsy (G80)": "Cerebral palsy (G80)", "Fluid intelligence score": "Fluid intelligence*"}
byl = {r["label"]: r for r in gb}
ax = mm_axes(fig, 143, 10, 23, 36)
style_axes(ax)
for k, lab in enumerate(order):
    r = byl[lab]
    p = float(r["p_burden"]) if r["p_burden"] not in ("None", "") else float(r["p_skato"])
    y = len(order) - 1 - k
    ax.barh(y, -np.log10(p), color=PAL["violet_mid"] if k else PAL["violet"], height=0.6, lw=0)
ax.axvline(-np.log10(N["genebass_burden"]["bonferroni"]), color=PAL["ink2"], lw=0.5, ls="--")
ax.set_yticks(range(len(order)))
ax.set_yticklabels([short.get(l, l) for l in order][::-1], fontsize=5.5)
ax.set_xlabel("\u2212log$_{10}$ P, pLoF burden")
ax.set_xlim(0, 5.2)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "E", dx_mm=-26)

audit_text(fig)
save(fig, str(FIG / "fig2"))
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
