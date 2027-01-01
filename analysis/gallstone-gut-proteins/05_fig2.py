"""Figure 2: the plasma module moves at many loci, and at three loci lower levels go with more gallstones.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import HERE, MODULE, RES, SITES  # noqa: E402

REPO = HERE.parents[1]
N = json.loads((HERE / "numbers.json").read_text())
H = pd.read_csv(RES / "hubs.tsv", sep="\t")
# Short label per 1-Mb window: a gene from the window's mapped genes (checked below)
LAB = {"19:48Mb": "FUT2", "13:103Mb": "SLC10A2", "17:30Mb": "TMIGD1–BLMH", "3:196Mb": "SLC51A", "2:132Mb": "GPR39",
       "2:232Mb": "GIGYF2", "10:45Mb": "MARCHF8", "3:154Mb": "ARHGEF26", "9:133Mb": "ABO", "6:150Mb": "PLEKHG1",
       "20:62Mb": "NTSR1", "19:47Mb": "SULT2A1", "16:4Mb": "CORO7", "18:57Mb": "LINC01897"}
for b, lab in LAB.items():
    mg = H[H.bin == b].mapped_genes.iloc[0]
    if not all(x in mg for x in lab.split("–")):
        raise RuntimeError(f"label {lab} not among mapped genes of {b}: {mg}")
if set(LAB) != set(H.bin):
    raise RuntimeError("hub windows changed; update labels")
SITE_STYLE = {"MARCHF8": (PAL["magenta"], "o", gene("MARCHF8")), "FUT2": (PAL["blue"], "s", gene("FUT2")),
              "17q11.2": (PAL["ink2"], "^", "17q11.2")}
HUBCOL = {"10:45Mb": PAL["magenta"], "19:48Mb": PAL["blue"], "17:30Mb": PAL["ink2"]}

fig = new_figure(height_mm=62)

# ---------------------------------------------------------------- A: hub windows
ax = mm_axes(fig, 20, 9, 30, 48)
style_axes(ax)
Hs = H.reset_index(drop=True)
for i, r in Hs.iterrows():
    ax.barh(i, r.n_prot, height=0.62, color=HUBCOL.get(r.bin, PAL["mid2"]), ec="none")
ax.set_yticks(range(len(Hs)))
ax.set_yticklabels([LAB[b] for b in Hs.bin], fontsize=5.5)
for t in ax.get_yticklabels():
    t.set_fontstyle("italic")
ax.set_ylim(len(Hs) - 0.4, -0.6)
ax.set_xlim(0, 6)
ax.set_xticks(range(0, 7))
ax.set_xlabel("Module proteins (of 6)")
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "A", dx_mm=-17)

# ---------------------------------------------------------------- B: module effects at three loci
ax = mm_axes(fig, 66, 13, 52, 44)
style_axes(ax)
prots = MODULE + ["TFRC"]
labs = ["SLC51B", "EpCAM", "GPA33", "TSPAN8", "S100A14", "CXADR", "TFRC"]
off = {"MARCHF8": -0.22, "FUT2": 0.0, "17q11.2": 0.22}
for s in SITES:
    col, mk, lab = SITE_STYLE[s]
    for i, p in enumerate(prots):
        e = N["module_by_site"][s]["proteins"][p]
        ax.plot([i + off[s]] * 2, [e["lo"], e["hi"]], color=INK, lw=0.5, zorder=1)
        ax.plot(i + off[s], e["beta"], mk, ms=3.3, mfc=col, mec=INK, mew=0.35, zorder=2, label=lab if i == 0 else None)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.axvline(len(MODULE) - 0.5, color=PAL["light"], lw=0.6, zorder=0)
ax.set_xticks(range(len(prots)))
ax.set_xticklabels(labs, rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(prots) - 0.4)
ax.set_ylim(-0.22, 0.2)
ax.set_yticks([-0.2, -0.1, 0, 0.1])
ax.set_yticklabels(["−0.2", "−0.1", "0", "0.1"])
ax.set_ylabel("Effect on plasma level")
ax.legend(loc="upper center", ncol=3, fontsize=5.5, handletextpad=0.2, borderaxespad=0.0, columnspacing=1.0)
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------------------------------------------------------- C: gallstones against module effect
ax = mm_axes(fig, 134, 13, 35, 44)
style_axes(ax)
for s in SITES:
    col, mk, lab = SITE_STYLE[s]
    x = N["module_by_site"][s]["mean_module_beta"]
    for coh, dx, fill in (("UKB", -0.004, col), ("FinnGen", 0.004, "white")):
        g = N["gallstones"][s][coh]
        ax.plot([x + dx] * 2, [g["beta"] - 1.96 * g["se"], g["beta"] + 1.96 * g["se"]], color=INK, lw=0.5, zorder=1)
        ax.plot(x + dx, g["beta"], mk, ms=3.6, mfc=fill, mec=col if fill == "white" else INK, mew=0.6, zorder=2)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xlim(-0.18, 0.13)
ax.set_xticks([-0.15, -0.1, -0.05, 0, 0.05, 0.1])
ax.set_xticklabels(["−0.15", "", "−0.05", "0", "", "0.10"])
ax.set_ylim(-0.05, 0.13)
ax.set_yticks([-0.04, 0, 0.04, 0.08, 0.12])
ax.set_yticklabels(["−0.04", "0", "0.04", "0.08", "0.12"])
ax.set_xlabel("Mean effect on module proteins")
ax.set_ylabel("Gallstone log-odds")
for s, (dx, dy, ha) in {"MARCHF8": (0.012, 0.0, "left"), "FUT2": (0.0, 0.026, "center"),
                        "17q11.2": (-0.012, 0.0, "right")}.items():
    x = N["module_by_site"][s]["mean_module_beta"]
    y = N["gallstones"][s]["UKB"]["beta"]
    ax.text(x + dx, y + dy, gene(s) if s != "17q11.2" else s, ha=ha, va="center", fontsize=5.5)
ax.plot([], [], "o", ms=3.3, mfc=PAL["mid"], mec=INK, mew=0.35, label="UK Biobank")
ax.plot([], [], "o", ms=3.3, mfc="white", mec=PAL["ink2"], mew=0.6, label="FinnGen")
ax.legend(loc="lower left", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "C", dx_mm=-12)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "gallstone-gut-proteins"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("fig2 written")
