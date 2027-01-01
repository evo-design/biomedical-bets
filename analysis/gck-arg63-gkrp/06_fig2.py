"""Figure 2: the ClinVar allele Arg63Cys matches the Arg63 profile, and Arg63 touches GKRP in the crystal structure."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())
cv = pd.read_csv(RES / "clinvar_scored.tsv", sep="\t")
sc = pd.read_csv(RES / "gck_scores.tsv", sep="\t")
mc = pd.read_csv(RES / "matched_controls.tsv", sep="\t")
iface = pd.read_csv(RES / "interface_sites.tsv", sep="\t")
ca = pd.read_csv(RES / "ca_trace.tsv", sep="\t")
A_GATE, B_GATE, LOW = 0.65, 0.75, 0.25
HI = PAL["magenta"]
rng = np.random.default_rng(11)
ONE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
       "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V"}

fig = new_figure(height_mm=98)

# A: eligible ClinVar GCK missense alleles, activity versus interaction (abundance above the gate filled)
ax = mm_axes(fig, 11, 53, 50, 37)
style_axes(ax)
ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
    (A_GATE, -1.0), 10, LOW + 1.0, fc=PAL["faint"], ec="none", zorder=0))
COLS = {"P/LP": PAL["mid"], "VUS": PAL["blue"], "B/LB": PAL["sage"], "conflicting": PAL["lavender"],
        "uncertain_risk": PAL["lavender"]}
ok = cv["abundance"] > B_GATE
for cls in ["P/LP", "conflicting", "uncertain_risk", "B/LB", "VUS"]:
    s = cv[(cv["class"] == cls) & ok & (cv["protein"] != "p.Arg63Cys")]
    ax.scatter(s["activity"], s["interaction"], s=4, color=COLS[cls], lw=0, zorder=2)
s = cv[~ok]
ax.scatter(s["activity"], s["interaction"], s=3, facecolors="none", edgecolors=PAL["light"], lw=0.3, zorder=1)
r = cv[cv["protein"] == "p.Arg63Cys"].iloc[0]
ax.errorbar(r["activity"], r["interaction"], xerr=1.96 * r["activity_se"], yerr=1.96 * r["interaction_se"],
            fmt="o", ms=3.2, color=HI, mec="none", elinewidth=0.6, capsize=0, zorder=4)
ax.annotate("Arg63Cys", (r["activity"], r["interaction"]), xytext=(1.45, -0.6), fontsize=6, va="center",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=3))
for v, xy in [("p.Val305Met", (3.3, -0.3)), ("p.Ser336Thr", (1.95, -0.3))]:
    q = cv[cv["protein"] == v].iloc[0]
    ax.annotate(v.replace("p.", ""), (q["activity"], q["interaction"]), xytext=xy, fontsize=6, va="center",
                ha="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ax.axhline(LOW, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.axvline(A_GATE, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xlim(-1.1, 3.85)
ax.set_ylim(-0.75, 2.3)
ax.set_xlabel("Activity score")
ax.set_ylabel("GKRP interaction score")
for i, (lab, col) in enumerate([("VUS", PAL["blue"]), ("Pathogenic", PAL["mid"]), ("Benign", PAL["sage"]),
                                ("Other", PAL["lavender"])]):
    x0 = [0.03, 0.22, 0.53, 0.77][i]
    ax.scatter([x0], [1.07], s=5, color=col, lw=0, transform=ax.transAxes, clip_on=False)
    ax.text(x0 + 0.025, 1.07, lab, transform=ax.transAxes, fontsize=6, va="center")
panel_letter(fig, ax, "A", dx_mm=-10, dy_mm=4)

# B: Arg63Cys scores with 95% intervals against the gates, next to the synonymous Arg63 control
ax = mm_axes(fig, 73, 53, 36, 37)
style_axes(ax)
syn = sc[sc["hgvs_pro"] == "p.Arg63="].iloc[0]
rc = sc[sc["hgvs_pro"] == "p.Arg63Cys"].iloc[0]
for i, (k, gate) in enumerate([("activity", A_GATE), ("abundance", B_GATE), ("interaction", LOW)]):
    ax.plot([i - 0.35, i + 0.35], [gate, gate], color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.errorbar(i - 0.12, syn[k], yerr=1.96 * syn[k + "_se"], fmt="o", ms=3, color=PAL["mid"], mec="none",
                elinewidth=0.6, capsize=0, zorder=2)
    ax.errorbar(i + 0.12, rc[k], yerr=1.96 * rc[k + "_se"], fmt="o", ms=3, color=HI, mec="none",
                elinewidth=0.6, capsize=0, zorder=3)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["Activity", "Abundance", "GKRP\ninteraction"])
ax.set_xlim(-0.55, 2.55)
ax.set_ylim(-0.25, 1.55)
ax.set_ylabel("Score")
ax.scatter([0.04], [1.07], s=6, color=HI, lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.09, 1.07, "Arg63Cys", transform=ax.transAxes, fontsize=6, va="center")
ax.scatter([0.55], [1.07], s=6, color=PAL["mid"], lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.60, 1.07, "Arg63=", transform=ax.transAxes, fontsize=6, va="center")
panel_letter(fig, ax, "B", dx_mm=-10, dy_mm=4)

# C: each low-interaction Arg63 substitution against its 20 activity- and abundance-matched controls
ax = mm_axes(fig, 121, 53, 48, 37)
style_axes(ax)
foc = mc.drop_duplicates("focal").sort_values("focal_interaction")
for i, (_, f) in enumerate(foc.iterrows()):
    c = mc[mc["focal"] == f["focal"]]
    ax.scatter(i + rng.uniform(-0.22, 0.22, len(c)), c["control_interaction"], s=2.5, color=PAL["mid"], lw=0, zorder=2)
    ax.scatter([i], [f["focal_interaction"]], s=8, color=HI, lw=0, zorder=3)
ax.axhline(LOW, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xticks(range(len(foc)))
ax.set_xticklabels([ONE[v.replace("p.Arg63", "")] for v in foc["focal"]])
ax.set_xlim(-0.7, len(foc) - 0.3)
ax.set_ylim(-0.45, 2.25)
ax.set_xlabel("Arg63 substitution")
ax.set_ylabel("GKRP interaction score")
ax.scatter([0.04], [1.07], s=6, color=HI, lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.09, 1.07, "Arg63", transform=ax.transAxes, fontsize=6, va="center")
ax.scatter([0.35], [1.07], s=4, color=PAL["mid"], lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.40, 1.07, "Matched controls", transform=ax.transAxes, fontsize=6, va="center")
panel_letter(fig, ax, "C", dx_mm=-10, dy_mm=4)

# D: C-alpha trace of human GCK (chain B) and rat GKRP (chain A) in PDB 4LC9, projected on a plane that contains
# the line between the two centroids
trace = ca[ca["atom"] == "CA"]
gk, gr = trace[trace["chain"] == "B"], trace[trace["chain"] == "A"]
cg, cr = gk[["x", "y", "z"]].values.mean(0), gr[["x", "y", "z"]].values.mean(0)
u = (cr - cg) / np.linalg.norm(cr - cg)
allc = trace[["x", "y", "z"]].values - (cg + cr) / 2
res = allc - np.outer(allc @ u, u)
w = np.linalg.svd(res - res.mean(0), full_matrices=False)[2][0]
w = w - (w @ u) * u
w /= np.linalg.norm(w)
origin = (cg + cr) / 2


def proj(xyz):
    d = np.atleast_2d(xyz) - origin
    return d @ u, d @ w


ax = mm_axes(fig, 6, 3, 66, 40)
ax.set_aspect("equal")
ax.axis("off")
for chain, col in [(gk, PAL["blue_light"]), (gr, PAL["violet_mid"])]:
    xyz = chain[["x", "y", "z"]].values
    resi = chain["resi"].values
    brk = np.where((np.diff(resi) != 1) | (np.linalg.norm(np.diff(xyz, axis=0), axis=1) > 4.3))[0] + 1
    for seg in np.split(np.arange(len(chain)), brk):
        px, py = proj(xyz[seg])
        ax.plot(px, py, color=col, lw=0.5, solid_capstyle="round", zorder=1)
ne = ca[(ca["chain"] == "B") & (ca["resi"] == 63) & (ca["atom"] == "NE")][["x", "y", "z"]].values[0]
ce = ca[(ca["chain"] == "A") & (ca["resi"] == 465) & (ca["atom"] == "CE1")][["x", "y", "z"]].values[0]
a63 = gk[gk["resi"] == 63][["x", "y", "z"]].values[0]
for xyz, col in [(a63, HI), (ne, HI), (ce, PAL["violet"])]:
    px, py = proj(xyz)
    ax.scatter(px, py, s=10, color=col, lw=0, zorder=3)
p1, p2 = proj(a63), proj(ne)
ax.plot([p1[0][0], p2[0][0]], [p1[1][0], p2[1][0]], color=HI, lw=0.8, zorder=3)
p3 = proj(ce)
ax.plot([p2[0][0], p3[0][0]], [p2[1][0], p3[1][0]], color=PAL["ink"], lw=0.5, ls=(0, (1, 1)), zorder=3)
gx, gy = proj(gk[["x", "y", "z"]].values)
rx, ry = proj(gr[["x", "y", "z"]].values)
ax.text(gx.min() + 8, gy.max() + 1, "GCK", fontsize=7, ha="left", va="bottom")
ax.text(rx.max() - 2, ry.max() + 1, "GKRP", fontsize=7, ha="right", va="bottom")
ax.annotate(f"Arg63 to Phe465, {N['structure']['arg63_ne_dist']:.1f} Å", (p2[0][0], p2[1][0]),
            xytext=(p2[0][0] - 4, gy.min() - 4), fontsize=6, ha="center", va="top",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=3))
ax.set_xlim(min(gx.min(), rx.min()) - 2, max(gx.max(), rx.max()) + 2)
ax.set_ylim(min(gy.min(), ry.min()) - 12, max(gy.max(), ry.max()) + 6)
panel_letter(fig, ax, "D", dx_mm=0, dy_mm=-1)

# E: interaction map check, sites ranked by median interaction; sites within 4 A of GKRP in 4LC9 colored
ax = mm_axes(fig, 92, 9, 77, 33)
style_axes(ax)
r2 = iface.sort_values("median", kind="mergesort").reset_index(drop=True)
r2["r"] = np.arange(1, len(r2) + 1)
oth, inn = r2[~r2["interface"]], r2[r2["interface"]]
ax.scatter(oth["r"], oth["median"], s=3, color=PAL["mid"], lw=0, zorder=2)
col = [HI if p == 63 else PAL["blue"] for p in inn["pos"]]
ax.scatter(inn["r"], inn["median"], s=10, c=col, lw=0, zorder=3)
q = inn[inn["pos"] == 63].iloc[0]
ax.annotate("Arg63", (q["r"], q["median"]), xytext=(18, -0.1), fontsize=6, va="center",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ax.axhline(LOW, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xlim(-5, len(r2) + 5)
ax.set_ylim(-0.25, 1.65)
ax.set_xlabel("Site rank")
ax.set_ylabel("Median interaction, retained")
ax.scatter([0.04], [1.0], s=8, color=PAL["blue"], lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.065, 1.0, "Within 4 Å of GKRP", transform=ax.transAxes, fontsize=6, va="center")
ax.scatter([0.04], [0.92], s=3, color=PAL["mid"], lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.065, 0.92, "Other sites", transform=ax.transAxes, fontsize=6, va="center")
panel_letter(fig, ax, "E", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
