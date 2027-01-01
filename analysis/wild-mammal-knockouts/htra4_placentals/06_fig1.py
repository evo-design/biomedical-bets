"""Figure 1: TOGA HTRA4 calls by clade, frameshifts and stops at the HTRA4 slot in 25 raw assemblies, and HTRA4
expression across human tissues. Reads results/ only; writes figures/fig1.{pdf,png}."""
import csv
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RES = HERE / "results"
SLUG = "wild-mammal-knockouts/htra4_placentals"


def rd(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


fig = new_figure(height_mm=118)

# A: TOGA calls per clade, one assembly per species (orangutans: all six assemblies)
cl = {(r["unit"], r["clade"]): r for r in rd("toga_htra4_clades.tsv")}
groups = [("Cetacea", "Whales and dolphins", "species"), ("Pinnipedia", "Seals, sea lions, walrus", "species"),
          ("Sirenia", "Sirenians", "species"), ("Proboscidea", "Elephants", "species"), ("Pongo", "Orangutans (assemblies)", "assembly"),
          (None, None, None),
          ("Hippopotamidae", "Hippopotamus", "species"), ("Other Carnivora", "Other carnivores", "species"),
          ("Other Afrotheria", "Other afrotherians", "species"), ("Other great apes", "Chimpanzees, gorillas", "species"),
          ("Other placentals", "Other placental mammals", "species")]
COL = {"L": PAL["magenta"], "UL": PAL["magenta_light"], "I": PAL["blue"], "other": PAL["light"]}
ax = mm_axes(fig, 42, 70, 32, 40)
style_axes(ax)
y, labels, ys = 0, [], []
for c, lab, unit in groups:
    if c is None:
        y += 0.6
        continue
    r = cl[(unit, c)]
    n = int(r["n"])
    vals = {"L": int(r["L"]), "UL": int(r["UL"]), "I": int(r["I"])}
    vals["other"] = n - sum(vals.values())
    left = 0
    for k in ["L", "UL", "I", "other"]:
        w = 100 * vals[k] / n
        if w:
            ax.barh(y, w, left=left, color=COL[k], height=0.7, lw=0)
            left += w
    ax.text(101.5, y, f"{n}", va="center", fontsize=5.5)
    labels.append(lab)
    ys.append(y)
    y += 1
ax.set_yticks(ys)
ax.set_yticklabels(labels)
ax.set_ylim(y - 0.4, -0.6)
ax.set_xlim(0, 100)
ax.set_xlabel("TOGA call (%)")
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.text(101.5, -1.0, "n", fontsize=5.5, va="center")
ax.legend(handles=[Patch(color=COL[k], lw=0, label=l) for k, l in [("L", "lost"), ("UL", "uncertain loss"), ("I", "intact"), ("other", "other")]],
          loc="upper left", bbox_to_anchor=(-0.02, -0.17), ncol=4, fontsize=5.5, columnspacing=0.6, handlelength=0.8, handletextpad=0.3)
panel_letter(fig, ax, "A", dx_mm=-40, dy_mm=3)

# B: the HTRA4 alignment at the PLEKHA2-TM2D2 slot in each genome
mp = {r["genome"]: r for r in rd("miniprot_htra4.tsv")}
order = [("Orangutans", ["Pongo_abelii_T2T", "Pongo_pygmaeus_T2T"]),
         ("Other apes", ["Homo_sapiens", "Pan_troglodytes", "Gorilla_gorilla"]),
         ("Whales", ["Balaenoptera_musculus", "Tursiops_truncatus"]),
         ("Seals, sea lions, walrus", ["Zalophus_californianus", "Odobenus_rosmarus", "Mirounga_angustirostris", "Neomonachus_schauinslandi", "Leptonychotes_weddellii"]),
         ("Sirenians", ["Trichechus_manatus", "Dugong_dugon"]),
         ("Elephants", ["Elephas_maximus", "Loxodonta_africana"]),
         ("Land relatives", ["Hippopotamus_amphibius", "Sus_scrofa", "Canis_lupus", "Procavia_capensis", "Orycteropus_afer"]),
         ("Monkeys", ["Ateles_fusciceps", "Cebus_imitator", "Sapajus_apella", "Nasalis_larvatus"])]
common = {"Pongo_abelii_T2T": "Sumatran orangutan", "Pongo_pygmaeus_T2T": "Bornean orangutan", "Homo_sapiens": "Human",
          "Pan_troglodytes": "Chimpanzee", "Gorilla_gorilla": "Gorilla", "Balaenoptera_musculus": "Blue whale",
          "Tursiops_truncatus": "Bottlenose dolphin", "Zalophus_californianus": "California sea lion", "Odobenus_rosmarus": "Walrus",
          "Mirounga_angustirostris": "Northern elephant seal", "Neomonachus_schauinslandi": "Hawaiian monk seal",
          "Leptonychotes_weddellii": "Weddell seal", "Trichechus_manatus": "Manatee", "Dugong_dugon": "Dugong",
          "Elephas_maximus": "Asian elephant", "Loxodonta_africana": "African elephant", "Hippopotamus_amphibius": "Hippopotamus",
          "Sus_scrofa": "Pig", "Canis_lupus": "Dog", "Procavia_capensis": "Rock hyrax", "Orycteropus_afer": "Aardvark",
          "Ateles_fusciceps": "Brown-headed spider monkey", "Cebus_imitator": "White-faced capuchin",
          "Sapajus_apella": "Tufted capuchin", "Nasalis_larvatus": "Proboscis monkey"}
ax = mm_axes(fig, 117, 8, 52, 97)
style_axes(ax)
y, yt, yl = 0, [], []
for grp, gs in order:
    ax.text(-8, y, grp, fontsize=5.5, ha="left", va="center", clip_on=False)
    y += 1.0
    for g in gs:
        r = mp[g]
        qlen = int(r["qlen"])
        ax.plot([1, qlen], [y, y], color=PAL["light"], lw=0.8, solid_capstyle="butt")
        ax.plot([int(r["q_from"]), int(r["q_to"])], [y, y], color=PAL["ink2"], lw=1.6, solid_capstyle="butt")
        for p in [int(x) for x in r["frameshifts"].split(",") if x]:
            ax.plot([p, p], [y - 0.38, y + 0.38], color=PAL["magenta"], lw=0.9)
        st = [int(x) for x in r["stops"].split(",") if x]
        if st:
            ax.scatter(st, [y] * len(st), marker="v", s=9, color=PAL["violet"], lw=0, zorder=3)
        yt.append(y)
        yl.append(common[g])
        y += 1
    y += 0.4
ax.set_yticks(yt)
ax.set_yticklabels(yl, fontsize=5.5)
ax.set_ylim(y - 0.6, -0.7)
qlen_h = int(mp["Homo_sapiens"]["qlen"])  # length of the human HTRA4 query (476 residues)
ax.set_xlim(-8, qlen_h + 10)
ax.set_xticks([1, 100, 200, 300, 400, qlen_h])
ax.set_xlabel("Human HTRA4 protein position")
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.legend(handles=[Line2D([], [], color=PAL["ink2"], lw=1.6, label="aligned"),
                   Line2D([], [], color=PAL["magenta"], lw=0.9, label="frameshift"),
                   Line2D([], [], color=PAL["violet"], marker="v", ls="", markersize=3, label="stop")],
          loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=3, fontsize=5.5, columnspacing=0.8)
panel_letter(fig, ax, "B", dx_mm=-34, dy_mm=7)

# C: HTRA4 RNA in human tissues (HPA consensus, top five)
hp = [(r["key"], float(r["value"])) for r in rd("context.tsv") if r["source"] == "hpa_consensus_ntpm"]
ax = mm_axes(fig, 42, 12, 32, 30)
style_axes(ax)
for i, (t, v) in enumerate(hp):
    ax.barh(i, v, color=PAL["magenta"] if i == 0 else PAL["mid"], height=0.65, lw=0)
    ax.text(v + 1.2, i, f"{v:g}", va="center", fontsize=5.5)
ax.set_yticks(range(len(hp)))
ax.set_yticklabels([t[0].upper() + t[1:] for t, _ in hp])
ax.invert_yaxis()
ax.set_xlim(0, 75)
ax.set_xlabel(f"{gene('HTRA4')} RNA (nTPM)")
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "C", dx_mm=-40, dy_mm=3)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
print("06_fig1: written")
