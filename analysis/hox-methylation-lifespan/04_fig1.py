"""Figure 1: HOXL enrichment among lifespan-associated CpGs across model specifications. Reads results/ only."""
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, RES, SITE  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text  # noqa: E402

M = pd.read_csv(RES / "models.tsv", sep="\t")
nl = pd.read_csv(RES / "nulls.tsv", sep="\t")
sp = pd.read_csv(RES / "species_shares.tsv", sep="\t")
sh = pd.read_csv(RES / "share_spearman.tsv", sep="\t")
AN = pd.read_csv(RES / "analyses.tsv", sep="\t")


def OR(a, x, mod):
    return float(M[(M["analysis"] == a) & (M["predictors"] == x) & (M["model"] == mod)]["OR"].iloc[0])


def lor(v):
    return np.log2(max(v, 0.1))


TICKS = [0.125, 0.25, 0.5, 1, 2, 4, 8]
TLAB = ["1/8", "1/4", "1/2", "1", "2", "4", "8"]

fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: pan-tissue specifications
rows = [("Least squares", "OLS", "mls_mass"),
        ("Least squares + tissue shares", "OLS", "mls_mass_tissue8"),
        ("Phylogenetic, fitted \u03bb", "PGLS_lambda", "mls_mass"),
        ("Phylogenetic, Brownian", "PGLS_BM", "mls_mass"),
        ("Phylogenetic, trait \u03bb", "GLS_trait", "mls_mass"),
        ("Phylogenetic \u03bb + tissue shares", "PGLS_lambda", "mls_mass_tissue8")]
ax = style_axes(mm_axes(fig, 44, 66, 34, 36))
for i, (lab, mod, x) in enumerate(rows):
    y = len(rows) - 1 - i
    v = OR("pan", x, mod)
    ax.plot([0, lor(v)], [y, y], color=PAL["mid"], lw=0.6, zorder=1)
    ax.scatter(lor(v), y, s=16, color=PAL["blue"] if mod == "OLS" and x == "mls_mass" else PAL["ink2"], lw=0, zorder=2)
    ax.text(-3.25, y, lab, ha="right", va="center", fontsize=6)
    # lifespan without body mass
    if x == "mls_mass" and mod in ("OLS", "PGLS_lambda", "PGLS_BM", "GLS_trait"):
        ax.scatter(lor(OR("pan", "mls", mod)), y, s=14, facecolor="none", edgecolor=PAL["ink2"], lw=0.6, zorder=2)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xlim(-3.2, 3.2)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks(np.log2(TICKS))
ax.set_xticklabels(TLAB)
ax.set_xlabel("HOXL odds ratio, top 500 CpGs")
ax.scatter([], [], s=16, color=PAL["ink2"], lw=0, label="Lifespan + mass")
ax.scatter([], [], s=14, facecolor="none", edgecolor=PAL["ink2"], lw=0.6, label="Lifespan only")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=5.5, handletextpad=0.2, columnspacing=0.8)
panel_letter(fig, ax, "A", dx_mm=-42, dy_mm=4.5)

# ---------------------------------------------------------------- B: lifespan by blood share
sp["grp"] = np.where(sp["share_Blood"] == 0, 0, np.where(sp["share_Blood"] == 1, 2, 1))
ax = style_axes(mm_axes(fig, 92, 66, 30, 36))
rng = np.random.default_rng(7)
for gi, d in sp.groupby("grp"):
    xs = gi + rng.uniform(-0.28, 0.28, len(d))
    ax.scatter(xs, np.log10(d["mls_years"]), s=3, color=[PAL["mid"], PAL["lavender"], PAL["violet"]][gi], lw=0, zorder=2)
    med = np.log10(d["mls_years"].median())
    ax.plot([gi - 0.36, gi + 0.36], [med, med], color=INK, lw=0.9, zorder=3)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["None", "Some", "All"])
ax.set_xlabel("Blood share of sampled tissues")
ax.set_yticks(np.log10([1, 3, 10, 30, 100]))
ax.set_yticklabels(["1", "3", "10", "30", "100"])
ax.set_ylabel("Maximum lifespan (years)")
rho = float(sh[(sh["analysis"] == "pan") & (sh["tissue"] == "Blood")]["rho"].iloc[0])
ax.text(0.5, 1.03, f"Spearman \u03c1 = {rho:.2f}", transform=ax.transAxes, ha="center", va="bottom", fontsize=6)
ax.set_xlim(-0.55, 2.55)
panel_letter(fig, ax, "B", dx_mm=-10, dy_mm=4.5)

# ---------------------------------------------------------------- C: tree-simulated null traits (pan)
d = nl[nl["analysis"] == "pan"]
bins = np.arange(-3.5, 3.6, 0.5)
for k, (col, mod, lab, y0) in enumerate((("OR_OLS", "OLS", "Least squares", 87), ("OR_PGLS", "PGLS_lambda", "Phylogenetic", 66))):
    ax = style_axes(mm_axes(fig, 138, y0, 30, 15))
    vals = np.log2(np.clip(d[col].values, 0.1, None))
    ax.hist(vals, bins=bins, color=PAL["mid2"], lw=0, zorder=1)
    obs = lor(OR("pan", "mls_mass", mod))
    ax.axvline(obs, color=PAL["blue"] if mod == "OLS" else PAL["ink2"], lw=1.0, zorder=2)
    frac = float((d[col] >= OR("pan", "mls_mass", mod)).mean())
    ax.text(0.02, 1.02, f"{lab}, {frac:.2f} \u2265 observed", transform=ax.transAxes, ha="left", va="bottom", fontsize=5.5)
    ax.set_xlim(-3.5, 3.5)
    ax.set_xticks(np.log2(TICKS))
    ax.set_xticklabels(["\u22641/8"] + TLAB[1:] if k == 1 else [])
    ax.set_ylabel("Null traits")
    if k == 1:
        ax.set_xlabel("HOXL odds ratio, null traits")
    else:
        panel_letter(fig, ax, "C", dx_mm=-10, dy_mm=5.0)

# ---------------------------------------------------------------- D: false-positive rate under null traits
ax = style_axes(mm_axes(fig, 18, 12, 40, 34), grid=True)
sets = ["pan", "Blood", "Skin", "Liver"]
fp = nl.groupby("analysis")[["frac_p05_OLS", "frac_p05_PGLS"]].mean().loc[sets]
x = np.arange(len(sets))
ax.bar(x - 0.19, fp["frac_p05_OLS"], 0.36, color=PAL["blue_light"], lw=0, zorder=2, label="Least squares")
ax.bar(x + 0.19, fp["frac_p05_PGLS"], 0.36, color=PAL["ink2"], lw=0, zorder=2, label="Phylogenetic")
ax.axhline(0.05, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=3)
ax.set_xticks(x)
ax.set_xticklabels(["All tissues", "Blood", "Skin", "Liver"])
ax.set_ylabel("CpGs at P < 0.05, null traits")
ax.set_ylim(0, 0.45)
ax.legend(loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-14, dy_mm=7.0)

# ---------------------------------------------------------------- E: single tissues and subsets
NSP = AN.set_index("analysis")["n_species"].astype(int)   # species counts in the row labels come from results/
rows = [(f"Blood ({NSP['Blood']} species)", "Blood", "mls_mass"),
        (f"Skin ({NSP['Skin']})", "Skin", "mls_mass"),
        (f"Liver ({NSP['Liver']})", "Liver", "mls_mass"),
        (f"Skin without bats ({NSP['Skin_drop_CHIROPTERA']})", "Skin_drop_CHIROPTERA", "mls_mass"),
        (f"Skin without shrews, moles, and relatives ({NSP['Skin_drop_EULIPOTYPHLA']})", "Skin_drop_EULIPOTYPHLA", "mls_mass"),
        (f"Skin without carnivores ({NSP['Skin_drop_CARNIVORA']})", "Skin_drop_CARNIVORA", "mls_mass"),
        (f"Skin without even-toed ungulates and whales ({NSP['Skin_drop_CETARTIODACTYLA']})", "Skin_drop_CETARTIODACTYLA",
         "mls_mass"),
        (f"Skin without primates ({NSP['Skin_drop_PRIMATES']})", "Skin_drop_PRIMATES", "mls_mass"),
        (f"Skin without rodents ({NSP['Skin_drop_RODENTIA']})", "Skin_drop_RODENTIA", "mls_mass"),
        (f"Skin, adults only ({NSP['Skin_adult']})", "Skin_adult", "mls_mass"),
        (f"Network training subset ({NSP['network_subset']})", "network_subset", "mls_mass"),
        ("Network training subset + tissue shares", "network_subset", "mls_mass_tissue8")]
ax = style_axes(mm_axes(fig, 116, 12, 50, 36))
for i, (lab, a, xv) in enumerate(rows):
    y = len(rows) - 1 - i
    vp = OR(a, xv, "PGLS_lambda")
    if ((M["analysis"] == a) & (M["model"] == "OLS")).any():   # dropped-order sets were fitted with the phylogenetic model only
        vo = OR(a, xv, "OLS")
        ax.plot([lor(vo), lor(vp)], [y, y], color=PAL["light"], lw=0.6, zorder=1)
        ax.scatter(lor(vo), y, s=12, color=PAL["blue_light"], lw=0, zorder=2)
    ax.scatter(lor(vp), y, s=14, color=PAL["ink2"], lw=0, zorder=3)
    ax.text(-3.35, y, lab, ha="right", va="center", fontsize=5.5)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xlim(-3.3, 3.3)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks(np.log2(TICKS))
ax.set_xticklabels(TLAB)
ax.set_xlabel("HOXL odds ratio, lifespan + mass")
ax.scatter([], [], s=12, color=PAL["blue_light"], lw=0, label="Least squares")
ax.scatter([], [], s=14, color=PAL["ink2"], lw=0, label="Phylogenetic \u03bb")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=5.5)
panel_letter(fig, ax, "E", dx_mm=-42, dy_mm=5.0)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
