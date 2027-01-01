"""Figure 1: three signals at the CPZ locus set plasma SOD3, the locus is specific to SOD3, the lead effect replicates
in plasma, and the variant effects on SOD3 track those on CPZ. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402
from common import read_tsv  # noqa: E402

N = json.loads((HERE / "numbers.json").read_text())
SIGCOL = {"S1": PAL["magenta"], "S2": PAL["blue"], "S3": PAL["violet"], "": PAL["mid2"]}
fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: schematic of SOD3 tail processing
ax = mm_axes(fig, 4, 60, 54, 46)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")
res = list("AREHSE") + list("RKKRRR") + list("ESECKAA")   # mature residues 204-222
x0, dx = 4, 5.0
for i, aa in enumerate(res):
    num = 204 + i
    basic = aa in "RK" and 210 <= num <= 215
    tail = num >= 210
    fc = PAL["magenta_light"] if basic else (PAL["light"] if tail else PAL["blue_light"])
    ax.add_patch(__import__("matplotlib").patches.FancyBboxPatch(
        (x0 + i * dx, 62), dx * 0.86, 9, boxstyle="round,pad=0,rounding_size=1.0", fc=fc, ec="none"))
    ax.text(x0 + i * dx + dx * 0.43, 66.5, aa, ha="center", va="center", fontsize=5.5)
ax.text(x0 + 5 * dx + dx * 0.43, 75, "209", ha="center", va="bottom", fontsize=5)
ax.text(x0 + 18 * dx + dx * 0.43, 75, "222", ha="center", va="bottom", fontsize=5)
# furin cut within the polybasic stretch, then trimming back to Glu209
# the exact furin cut is not fixed; it falls within the polybasic stretch (residues 210-215)
xa, xb = x0 + 6 * dx, x0 + 11 * dx + dx * 0.86
ax.plot([xa, xa, xb, xb], [80, 82, 82, 80], color=INK, lw=0.6, solid_capstyle="butt")
ax.text((xa + xb) / 2, 84, "furin cuts within", ha="center", va="bottom", fontsize=6)
ax.annotate("", xy=(x0 + 6 * dx, 57), xytext=(x0 + 12 * dx, 57),
            arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK, mutation_scale=5))
ax.text(x0 + 9 * dx, 53, "carboxypeptidase\n(unidentified; CPZ?)", ha="center", va="top", fontsize=6, linespacing=1.0)
xe = x0 + 18 * dx + dx * 0.86
ax.plot([xa, xa, xe, xe], [93, 95, 95, 93], color=INK, lw=0.6, solid_capstyle="butt")
ax.text((xa + xe) / 2, 97, "heparin-binding tail", ha="center", va="bottom", fontsize=6)
# two fates
ax.text(2, 20, "tail kept: SOD3 bound to\nheparan sulfate in tissue", ha="left", va="center", fontsize=6, linespacing=1.0)
ax.text(54, 20, "tail removed: SOD3\ncirculates in plasma", ha="left", va="center", fontsize=6, linespacing=1.0)
for xx, c in ((0, PAL["light"]), (52, PAL["blue_light"])):
    ax.add_patch(__import__("matplotlib").patches.Rectangle((xx, 9), 46, 22, fc="none", ec=c, lw=0.8))
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=1.5)

# ---------------------------------------------------------------- B: regional association plot
reg = read_tsv("region_sod3.tsv")
reg["signal"] = reg.signal.fillna("")
reg = reg.sort_values(["pip", "pos"])
genes = read_tsv("genes.tsv")
ax = mm_axes(fig, 72, 70, 56, 36)
style_axes(ax)
for s in ("", "S2", "S1", "S3"):
    d = reg[reg.signal == s]
    ax.scatter(d.pos / 1e6, d.mlog10p, s=3 if s == "" else 6, c=SIGCOL[s], lw=0, zorder=2 if s == "" else 3,
               label={"": "other variants", "S1": "signal 1", "S2": "signal 2", "S3": "signal 3"}[s])
ax.set_xlim(8.40, 8.70)
ax.set_ylabel("Plasma SOD3, −log$_{10}$ P")
ax.set_xticks([8.40, 8.45, 8.50, 8.55, 8.60, 8.65, 8.70])
ax.set_xticklabels([])
hs, ls = ax.get_legend_handles_labels()
order = [ls.index(x) for x in ("signal 1", "signal 2", "signal 3", "other variants")]
ax.legend([hs[i] for i in order], [ls[i] for i in order], loc="upper left", fontsize=5.5, handletextpad=0.1,
          borderaxespad=0.1, markerscale=1.2)
gx = mm_axes(fig, 72, 61, 56, 8)
gx.set_xlim(8.40, 8.70)
gx.set_ylim(0, 1)
for sp in ("top", "right", "left"):
    gx.spines[sp].set_visible(False)
gx.set_yticks([])
for _, g in genes.iterrows():
    a, b = max(g.start, 8.40e6) / 1e6, min(g.end, 8.70e6) / 1e6
    gx.add_patch(__import__("matplotlib").patches.Rectangle((a, 0.55), b - a, 0.3,
                                                            fc=PAL["magenta"] if g.symbol == "CPZ" else
                                                            (PAL["mid"] if g.symbol in ("ACOX3", "GPR78") else PAL["ink2"]),
                                                            ec="none"))
    xt = {"ACOX3": a + 0.002, "TRMT44": b + 0.003, "GPR78": a - 0.003, "CPZ": b + 0.003}[g.symbol]
    ha = {"ACOX3": "left", "TRMT44": "left", "GPR78": "right", "CPZ": "left"}[g.symbol]
    gx.text(xt, 0.05, gene(g.symbol), ha=ha, va="bottom", fontsize=5.5)
gx.set_xticks([8.40, 8.45, 8.50, 8.55, 8.60, 8.65, 8.70])
gx.set_xlabel("Chromosome 4 position (Mb)")
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------------------------------------------------------- C: specificity among independent trans loci
nul = read_tsv("null_loci_counts.tsv")
ax = mm_axes(fig, 141, 70, 28, 36)
style_axes(ax)
bins = np.arange(0.5, 41.5, 1)
v = nul.n_proteins.clip(upper=40)
ax.hist(v, bins=bins, color=PAL["mid"], lw=0)
top = (v == 1).sum()
ax.scatter([1], [top * 1.04], marker="v", s=14, color=PAL["magenta"], lw=0, zorder=3)
ax.annotate("CPZ locus\n(SOD3 only)", xy=(1.6, top * 1.05), xytext=(9, top * 0.8),
            fontsize=6, ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.5, color=INK))
ax.set_ylim(0, top * 1.12)
ax.set_xlim(0, 41)
ax.set_xticks([1, 10, 20, 30, 40])
ax.set_xticklabels(["1", "10", "20", "30", "≥40"])
ax.set_xlabel("Proteins within 250 kb")
ax.set_ylabel("Independent trans loci")
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: rs3796735-T on SOD3 across cohorts and fluids
L = read_tsv("lookups.tsv")
L = L[L.snp == "rs3796735"].set_index("accession")
rows = [("GCST90470706", "UKB-PPP plasma, Olink"), ("GCST90453144", "Children plasma, MS"),
        ("GCST90162499", "Qatari plasma, SomaScan"), ("GCST90426436", "CSF, SomaScan 1"),
        ("GCST90427400", "CSF, SomaScan 2"), ("GCST90945048", "CSF, Olink")]
ax = mm_axes(fig, 30, 10, 26, 40)
style_axes(ax)
for i, (acc, lab) in enumerate(rows):
    x = L.loc[acc]
    y = len(rows) - 1 - i
    c = PAL["magenta"] if i < 3 else PAL["mid"]
    ax.plot([x.beta - 1.96 * x.se, x.beta + 1.96 * x.se], [y, y], color=c, lw=0.9, solid_capstyle="butt")
    ax.scatter([x.beta], [y], s=10, color=c, zorder=3, lw=0)
ax.axvline(0, color=INK, lw=0.4)
ax.axvline(N["ukbppp"]["lead_beta"], color=PAL["magenta"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([lab for _, lab in rows][::-1])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.27, 0.1)
ax.set_xticks([-0.2, -0.1, 0, 0.1])
ax.set_xlabel("SOD3 per rs3796735-T (SD)")
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "D", dx_mm=-27)

# ---------------------------------------------------------------- E: SOD3 vs plasma CPZ z across signal-1 window
c1 = read_tsv("coloc_s1_variants.tsv")
ax = mm_axes(fig, 77, 10, 34, 40)
style_axes(ax)
ax.scatter(c1.z_cpz, c1.z_sod3, s=4, c=PAL["mid2"], lw=0, alpha=0.9)
lead = c1[c1.rsid == "rs3796735"].iloc[0]
ax.scatter([lead.z_cpz], [lead.z_sod3], s=10, color=PAL["magenta"], lw=0, zorder=3)
ax.annotate("rs3796735", xy=(lead.z_cpz, lead.z_sod3), xytext=(lead.z_cpz + 1.0, lead.z_sod3 + 3.5), fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK))
ax.axhline(0, color=PAL["mid"], lw=0.4)
ax.axvline(0, color=PAL["mid"], lw=0.4)
ax.set_xlabel("Plasma CPZ z (INTERVAL, SomaScan)")
ax.set_ylabel("Plasma SOD3 z (UKB-PPP, Olink)")
panel_letter(fig, ax, "E", dx_mm=-10)

# ---------------------------------------------------------------- F: GTEx CPZ eQTL leads and plasma SOD3
G = read_tsv("gtex_cpz_leads.tsv").dropna(subset=["sod3_z_cpz_raising"]).sort_values("sod3_z_cpz_raising")
ax = mm_axes(fig, 142, 10, 27, 40)
style_axes(ax)
yy = np.arange(len(G))
cols = [PAL["magenta"] if z > 0 else PAL["mid"] for z in G.sod3_z_cpz_raising]
ax.barh(yy, G.sod3_z_cpz_raising, color=cols, height=0.7, lw=0)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks(yy)
ax.set_yticklabels([t.replace("_", " ").replace("Cells Cultured fibroblasts", "Fibroblasts")
                    .replace("Skin Not Sun Exposed Suprapubic", "Skin, unexposed")
                    .replace("Skin Sun Exposed Lower leg", "Skin, exposed")
                    .replace("Adipose Subcutaneous", "Adipose").replace("Nerve Tibial", "Tibial nerve")
                    .replace("Artery Tibial", "Tibial artery").replace("Esophagus Muscularis", "Esophagus muscle")
                    .replace("Esophagus Mucosa", "Esophagus mucosa").replace("Colon Sigmoid", "Sigmoid colon")
                    .replace("Colon Transverse", "Transverse colon") for t in G.tissue], fontsize=5.5)
ax.set_xlabel("SOD3 z, CPZ-raising allele")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "F", dx_mm=-24)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "cpz-sod3-tail"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
