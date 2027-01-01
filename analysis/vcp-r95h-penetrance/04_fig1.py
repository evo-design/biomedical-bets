"""Figure 1: VCP p.Arg95His in people and histidine 95 across mammals.

Reads results/*.tsv and numbers.json; writes figures/fig1.{pdf,png} and copies fig1.png to
site/assets/figures/vcp-r95h-penetrance/.
"""
import json
import re
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))


def rd(name):
    return pd.read_csv(RES / name, sep="\t", keep_default_na=False)


def it(text):
    return r"$\mathcal{" + text.replace(" ", r"\ ") + "}$"


fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: gnomAD counts of ClinVar P/LP missense
P = rd("clinvar_plp_missense_gnomad.tsv")
P["pos"] = P.hgvsp.map(lambda s: int(re.search(r"(\d+)", s).group(1)))
ax = mm_axes(fig, 14, 66, 70, 36)
style_axes(ax)
for _, r in P.iterrows():
    ac = int(r.exome_ac)
    col = PAL["magenta"] if r.hgvsp == "p.Arg95His" else PAL["blue"]
    ax.plot([r.pos, r.pos], [0, ac], color=PAL["mid"], lw=0.5, zorder=1)
    ax.plot(r.pos, ac, "o", ms=2.8 if ac else 2.0, color=col if ac else PAL["mid"], mec="none", zorder=2)
lab = {"p.Arg95His": ("R95H", 14, 0), "p.Arg93Cys": ("R93C", 14, 0), "p.Arg693Cys": ("R693C", 0, 0.8)}
for _, r in P[P.hgvsp.isin(lab)].iterrows():
    t, dx, dy = lab[r.hgvsp]
    ax.text(r.pos + dx, int(r.exome_ac) + dy, t, va="center", ha="left", fontsize=6)
ax.set_xlim(0, 806)
ax.set_ylim(-0.4, 12.5)
ax.set_xticks([1, 200, 400, 600, 806])
ax.set_yticks([0, 5, 10])
ax.set_xlabel("VCP residue")
ax.set_ylabel("gnomAD exome allele count")
panel_letter(fig, ax, "A", dx_mm=-12, dy_mm=2)

# ------------------------------------------------------------------ B: residue 95 by group (NCBI orthologs)
O = rd("orthologs_res95.tsv")
groups = [("Carnivora", "carnivores"), ("Artiodactyla", "even-toed ungulates and whales"),
          ("Perissodactyla", "odd-toed ungulates"), ("Pholidota", "pangolins"), ("Chiroptera", "bats"),
          ("Eulipotyphla", "shrews, moles, hedgehogs"), ("Primates", "primates"), ("Rodentia", "rodents"),
          ("Lagomorpha", "rabbits and pikas"), ("other placentals", "other placentals"),
          ("marsupials and monotremes", "marsupials and monotremes"), ("birds", "birds"), ("reptiles", "reptiles"),
          ("amphibians", "amphibians"), ("fishes", "fishes")]
ax = mm_axes(fig, 128, 50, 26, 54)
style_axes(ax)
for i, (key, label) in enumerate(groups):
    sub = O[(O["order"] == key) if key in ("Carnivora", "Artiodactyla", "Perissodactyla", "Pholidota") else
            (O["subgroup"] == key)]
    n = len(sub)
    if n == 0:
        raise SystemExit(f"no species in {key}")
    left = 0.0
    for res, col in (("H", PAL["magenta"]), ("R", PAL["blue"]), ("other", PAL["mid"])):
        k = (sub.res95 == res).sum() if res != "other" else (~sub.res95.isin(["H", "R"])).sum()
        if k:
            ax.barh(i, k / n, left=left, height=0.72, color=col, edgecolor="none")
            left += k / n
    ax.text(1.04, i, str(n), va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(groups)))
ax.set_yticklabels([g[1] for g in groups], fontsize=6)
ax.invert_yaxis()
ax.axhline(3.5, color=INK, lw=0.4, ls=(0, (2, 2)))
ax.axhline(10.5, color=INK, lw=0.4, ls=(0, (2, 2)))
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("Share of species")
ax.text(1.04, -1.1, "n", ha="left", va="center", fontsize=6)
ax.legend([Rectangle((0, 0), 1, 1, color=c) for c in (PAL["magenta"], PAL["blue"], PAL["mid"])],
          ["His95", "Arg95", "other or gap"], loc="upper center", bbox_to_anchor=(0.2, -0.13), ncol=3,
          columnspacing=0.7)
panel_letter(fig, ax, "B", dx_mm=-42, dy_mm=2)

# ------------------------------------------------------------------ C: alignment window 85-105
show = [("Homo sapiens", "human"), ("Mus musculus", "mouse"), ("Loxodonta africana", "elephant"),
        ("Pteropus vampyrus", "flying fox"), ("Monodelphis domestica", "opossum"), ("Gallus gallus", "chicken"),
        ("Danio rerio", "zebrafish"), ("Canis lupus familiaris", "dog"), ("Felis catus", "cat"),
        ("Manis javanica", "pangolin"), ("Equus caballus", "horse"), ("Camelus dromedarius", "camel"),
        ("Bos taurus", "cattle"), ("Orcinus orca", "killer whale")]
ax = mm_axes(fig, 26, 6, 62, 46)
ax.axis("off")
ax.set_xlim(-0.5, 21.5)
ax.set_ylim(len(show) + 0.2, -1.6)
for j in range(21):
    pos = 85 + j
    if pos in (85, 95, 105):
        ax.text(j, -1.0, str(pos), ha="center", va="center", fontsize=5.5)
ax.add_patch(Rectangle((9.5, -0.5), 1, len(show), facecolor=PAL["magenta_light"], edgecolor="none", zorder=0))
for i, (sp, name) in enumerate(show):
    r = O[O.species == sp]
    if len(r) != 1:
        raise SystemExit(f"{sp}: {len(r)} rows")
    r = r.iloc[0]
    ax.text(-0.9, i, name, ha="right", va="center", fontsize=6)
    for j, aa in enumerate(r.window_85_105):
        human = O[O.species == "Homo sapiens"].iloc[0].window_85_105[j]
        ax.text(j, i, aa if (aa != human or sp == "Homo sapiens") else "·", ha="center", va="center",
                fontsize=5.5, family="monospace")
    ax.text(21.6, i, str(r.n_diff), ha="left", va="center", fontsize=5.5)
ax.axhline(6.5, xmin=0.0, xmax=0.96, color=INK, lw=0.4, ls=(0, (2, 2)))
ax.text(21.6, -1.0, "diffs", ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-24, dy_mm=-1)

# ------------------------------------------------------------------ D: differences from human VCP
fer = O[O.group == "Fereuungulata"].copy()
oth = O[O.group == "other mammals"].copy()
full = lambda d: (d.n_aligned == 806) & (d.length == 806)  # noqa: E731
cats = [("identical to human", lambda d: (d.n_diff == 0) & full(d)),
        ("identical over aligned positions, length differs", lambda d: (d.n_diff == 0) & ~full(d)),
        ("R95H only", lambda d: (d.n_diff == 1) & (d.diffs == "R95H") & full(d)),
        ("R95H only, length differs", lambda d: (d.n_diff == 1) & (d.diffs == "R95H") & ~full(d)),
        ("R95H and 1 other", lambda d: (d.n_diff == 2) & d.diffs.str.contains("R95H")),
        ("other differences", None)]
ax = mm_axes(fig, 128, 19, 34, 14)
style_axes(ax)
SH = [PAL["light"], PAL["faint"], None, PAL["magenta_light"], PAL["violet_mid"], PAL["mid"]]
EDGE = [None, PAL["mid2"], None, None, None, None]
for j, (dset, col) in enumerate(((fer, PAL["magenta"]), (oth, PAL["blue"]))):
    left = 0
    used = pd.Series(False, index=dset.index)
    for k, (cname, f) in enumerate(cats):
        m = (~used) if f is None else (f(dset) & ~used)
        used |= m
        n = int(m.sum())
        if n:
            ax.barh(j, n, left=left, height=0.62, color=SH[k] or col, edgecolor=EDGE[k] or "white", lw=0.3)
            if n >= 10:
                ax.text(left + n / 2, j, str(n), ha="center", va="center", fontsize=5.5)
            left += n
ax.set_yticks([0, 1])
ax.set_yticklabels(["carnivores, ungulates,\nwhales, pangolins", "other mammals"], fontsize=6)
ax.invert_yaxis()
ax.set_xlim(0, 160)
ax.set_xlabel("Species, by VCP differences from human")
ax.legend([Rectangle((0, 0), 1, 1, facecolor=c, edgecolor=e or c, lw=0.3) for c, e in zip(
              (PAL["light"], PAL["faint"], PAL["magenta"], PAL["magenta_light"], PAL["violet_mid"], PAL["mid"]), EDGE)],
          ["identical", "identical, length differs", "R95H only", "R95H only, length differs", "R95H and one other",
           "other differences"],
          loc="upper center", bbox_to_anchor=(0.1, -0.62), ncol=3, fontsize=5.5, columnspacing=0.6)
panel_letter(fig, ax, "D", dx_mm=-30, dy_mm=3)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "vcp-r95h-penetrance"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
