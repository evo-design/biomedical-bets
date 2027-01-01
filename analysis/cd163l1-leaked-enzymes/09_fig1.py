"""Figure 1: the CD163L1 Asn588 haplotype lowers several leaked intracellular enzymes in plasma, serum, and CSF, and
leaves serum aminotransferase activity unchanged. Reads results/ and numbers.json only."""
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from common import FIG, RES, SITE, load_json, read_tsv, HERE  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

N = load_json(HERE / "numbers.json")
LOW, HIGH, NEU = PAL["blue"], PAL["magenta"], PAL["mid"]


def forest(ax, rows, xlim, xticks, xlabel):
    """rows: list of (label, beta, lo, hi, colour), drawn top to bottom."""
    n = len(rows)
    for i, (lab, b, lo, hi, col) in enumerate(rows):
        y = n - 1 - i
        ax.plot([lo, hi], [y, y], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
        ax.plot([b], [y], "o", ms=3.2, mfc=col, mec=INK, mew=0.3, zorder=3)
    ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.set_yticks(range(n))
    ax.set_yticklabels([r[0] for r in rows][::-1])
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


fig = new_figure(height_mm=112)

# A: schematic
ax = mm_axes(fig, 4, 60, 70, 46)
ax.set_xlim(0, 70)
ax.set_ylim(0, 46)
ax.axis("off")
ax.add_patch(FancyBboxPatch((2, 26), 20, 14, boxstyle="round,pad=0.6,rounding_size=3", fc=PAL["faint"], ec=PAL["ink2"], lw=0.5))
ax.text(12, 42.5, "Tissue cells", ha="center", va="bottom")
for (x, y, c) in [(7, 33, LOW), (11, 36, LOW), (15, 31, LOW), (18, 35, HIGH), (9, 29, PAL["sage"]), (15, 37.5, PAL["sage"])]:
    ax.add_patch(Circle((x, y), 0.9, fc=c, ec=INK, lw=0.3))
ax.add_patch(FancyBboxPatch((27, 24), 40, 18, boxstyle="round,pad=0.2,rounding_size=2", fc=PAL["violet_light"], ec="none"))
ax.text(47, 43.5, "Plasma", ha="center", va="bottom")
ax.add_patch(FancyArrowPatch((22.8, 33), (29, 33), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=PAL["ink2"]))
ax.text(25.9, 30.2, "leak", ha="center", va="top", fontsize=6)
for (x, y, c) in [(32, 37, LOW), (35, 30, LOW), (39, 35, LOW), (36, 27, LOW), (43, 37.5, HIGH), (46, 29, HIGH),
                  (50, 34, PAL["sage"]), (54, 28, PAL["sage"]), (57, 37, PAL["sage"])]:
    ax.add_patch(Circle((x, y), 0.9, fc=c, ec=INK, lw=0.3))
# clearance cell with receptor
ax.add_patch(FancyBboxPatch((49, 3), 18, 11, boxstyle="round,pad=0.6,rounding_size=4", fc=PAL["sage_light"], ec=PAL["ink2"], lw=0.5))
ax.text(58, 8.5, "Clearance", ha="center", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((58, 23.6), (58, 15.4), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=PAL["ink2"]))
t1 = ax.text(3, 17, "Carriers of the ", ha="left", va="center")
t2 = ax.annotate("CD163L1", xycoords=t1, xy=(1, 0), ha="left", va="bottom", style="italic")
ax.annotate(" Asn588 haplotype", xycoords=t2, xy=(1, 0), ha="left", va="bottom")
for i, (c, lab) in enumerate([(LOW, "lower (GPI, SORD, LDH)"), (HIGH, "higher (NADK)"), (PAL["sage"], "unchanged (AST, ALT)")]):
    y = 12 - 4.6 * i
    ax.add_patch(Circle((4.4, y), 0.9, fc=c, ec=INK, lw=0.3))
    ax.text(6.6, y, lab, ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=-3)

# B: UK Biobank Olink, ten proteins at rs4072797-T
olink = [r for r in read_tsv(RES / "olink_rows.tsv") if r["variant"] == "rs4072797"]
olink.sort(key=lambda r: float(r["beta"]))
rows = []
for r in olink:
    b, se, p = float(r["beta"]), float(r["se"]), float(r["p"])
    col = NEU if p >= 5e-8 else (LOW if b < 0 else HIGH)
    rows.append((r["protein"], b, b - 1.959964 * se, b + 1.959964 * se, col))
rows = rows[::-1]   # most raised at the top
ax = mm_axes(fig, 101, 64, 66, 41)
style_axes(ax)
forest(ax, rows, (-0.3, 0.35), [-0.2, -0.1, 0, 0.1, 0.2, 0.3], "Effect per Asn588 allele (SD), UK Biobank Olink")
panel_letter(fig, ax, "B", dx_mm=-15)

# C: GPI across platforms and fluids
g = [("Plasma, Olink (UK)", N["olink_rs4072797_GPI"]),
     ("Serum, SomaScan (AASK)", N["cat_aask_gpi"]),
     ("Serum, SomaScan (AGES)", N["cat_ages_gpi"]),
     ("CSF, SomaScan (2024)", N["cat_csf2024_gpi"]),
     ("CSF, SomaScan (2026)", N["cat_csf2026_gpi"])]
rows = []
for lab, d in g:
    lo, hi = d.get("lo"), d.get("hi")
    rows.append((lab, d["beta"], lo, hi, LOW))
ax = mm_axes(fig, 30, 9, 30, 34)
style_axes(ax)
forest(ax, rows, (-1.1, 0.1), [-1, -0.5, 0], "GPI effect (SD)")
panel_letter(fig, ax, "C", dx_mm=-27)

# D: other proteins in other cohorts
o = [("LDHB, serum (AGES)", N["cat_ages_ldhb"]), ("PSMA7, serum (AGES)", N["cat_ages_psma7"]),
     ("UGP2, serum (AGES)", N["cat_ages_ugp2"]), ("SORD, plasma (Fenland)", N["cat_fenland_sord"]),
     ("PSMA7, serum (AASK)", N["cat_aask_psma7"]), ("PSMB4, serum (AASK)", N["cat_aask_psmb4"]),
     ("PCBD1, plasma (Fenland)", N["cat_fenland_pcbd1"]), ("RPIA, serum (AASK)", N["cat_aask_rpia"])]
rows = [(lab, d["beta"], d["lo"], d["hi"], LOW if d["beta"] < 0 else HIGH) for lab, d in o]
ax = mm_axes(fig, 92, 9, 28, 34)
style_axes(ax)
forest(ax, rows, (-0.8, 0.65), [-0.5, 0, 0.5], "Effect (SD), SomaScan")
panel_letter(fig, ax, "D", dx_mm=-29)

# E: serum enzyme activity
e = [("LDH (Iceland)", N["cat_iceland_ldh"]["beta"], N["cat_iceland_ldh"]["lo"], N["cat_iceland_ldh"]["hi"], LOW)]
for k in ("AST", "ALT", "GGT", "ALP"):
    d = N[f"panukb_rs4072797_{k}"]
    se = d["se"]
    e.append((f"{k} (UK)", d["beta"], d["beta"] - 1.959964 * se, d["beta"] + 1.959964 * se, PAL["sage"]))
ax = mm_axes(fig, 145, 9, 22, 34)
style_axes(ax)
forest(ax, e, (-0.3, 0.06), [-0.2, -0.1, 0], "Activity effect (SD)")
panel_letter(fig, ax, "E", dx_mm=-17)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
