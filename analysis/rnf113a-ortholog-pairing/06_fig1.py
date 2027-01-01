"""Figure 1: gene order of the RNF113 copies, orthology calls by resource, and knockout depletion in mouse and human."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
OUT = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "rnf113a-ortholog-pairing"
A1C, A2C = PAL["magenta"], PAL["blue"]
BP = 4.6e5  # base pairs per axes unit in panel A (same scale for all four tracks)

SY = pd.read_csv(RES / "synteny.tsv", sep="\t")
O = pd.read_csv(RES / "orthology_calls.tsv", sep="\t")
ML = pd.read_csv(RES / "mouse_lines.tsv", sep="\t")
HB = pd.read_csv(RES / "human_by_model.tsv", sep="\t", index_col=0)

fig = new_figure(height_mm=122)


# ---------------------------------------------------------------- A: gene order
def draw_track(ax, y, rows, lo, hi, x0, x1, label, colors, label_side, nudge):
    """Draw genes of one window as strand-offset boxes on a line from x0 to x1 (axes data units)."""
    sc = lambda p: x0 + (np.clip(p, lo, hi) - lo) / (hi - lo) * (x1 - x0)
    ax.plot([x0, x1], [y, y], color=INK, lw=0.6, zorder=1)
    ax.text(x0 - 0.01, y, label, ha="right", va="center", fontsize=6)
    pos = {}
    for r in rows.itertuples():
        if r.end < lo or r.start > hi:
            continue
        a, b = sc(r.start), sc(r.end)
        b = max(b, a + 0.006)
        up = r.strand == "+"
        col = colors.get(r.symbol, PAL["mid2"])
        ax.add_patch(Rectangle((a, y if up else y - 0.16), b - a, 0.16, color=col, lw=0, zorder=3 if r.symbol in colors else 2))
        side = label_side.get(r.symbol, "up" if up else "down")
        xm = (max(a, x0) + min(b, x1)) / 2 + nudge.get(r.symbol, 0)
        txt = gene(r.symbol)
        yl = {"up": y + 0.24, "high": y + 0.62, "down": y - 0.24}[side]
        ax.text(xm, yl, txt, ha="center", va="top" if side == "down" else "bottom", fontsize=5.5)
        pos[r.symbol] = ((a + b) / 2, y + (0.08 if up else -0.08))
    return pos


ax = mm_axes(fig, 0, 68, 171.9, 52)
ax.set_xlim(0, 1)
ax.set_ylim(-0.6, 3.6)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=2, dy_mm=-3)
hx = SY[SY.track == "human X"]
mx = SY[SY.track == "mouse X"]
m12 = SY[SY.track == "mouse 12"]
h14 = SY[SY.track.str.startswith("human ") & (SY.track != "human X")]
hlo, hhi = hx.start.min() - 3000, hx.end.max() + 3000
mlo, mhi = mx.start.min() - 3000, mx.end.max() + 3000
pa = draw_track(ax, 2.2, hx, hlo, hhi, 0.10, 0.10 + (hhi - hlo) / BP, "Human Xq24", {"RNF113A": A1C},
                {"RNF113A": "down", "NDUFA1": "up"}, {"RNF113A": -0.012, "NDUFA1": 0.012, "AKAP14": 0.025})
pb = draw_track(ax, 0.6, mx, mlo, mhi, 0.10, 0.10 + (mhi - mlo) / BP, "Mouse X", {"Rnf113a1": A1C},
                {"Ndufa1": "up", "Rnf113a1": "down", "Nkap": "down", "Akap14": "up"}, {"Rnf113a1": 0.012, "Ndufa1": -0.012})
for s in pa:
    t = s.capitalize() if s != "RNF113A" else "Rnf113a1"
    t = {"Rpl39": "Rpl39", "Upf3b": "Upf3b", "Ndufa1": "Ndufa1", "Akap14": "Akap14", "Nkap": "Nkap"}.get(t, t)
    if t in pb:
        (x0, y0), (x1, y1) = pa[s], pb[t]
        ax.plot([x0, x1], [y0 - 0.1, y1 + 0.1], color=A1C if s == "RNF113A" else PAL["mid"], lw=0.9 if s == "RNF113A" else 0.5,
                zorder=0)
# right half: mouse chr12 block and human 14q24.3
rlo, rhi = 84_404_000, 84_522_000
qlo, qhi = 73_944_000, 74_106_000
x0r = 0.62
pc = draw_track(ax, 2.2, m12, rlo, rhi, x0r, x0r + (rhi - rlo) / BP, "Mouse 12", {"Rnf113a2": A2C},
                {"Bbof1": "up", "Rnf113a2": "high", "Aldh6a1": "down", "Entpd5": "down", "Coq6": "up", "Lin52": "up"},
                {"Bbof1": 0.03})
pd_ = draw_track(ax, 0.6, h14, qlo, qhi, x0r, x0r + (qhi - qlo) / BP, "Human 14q24.3", {},
                 {"BBOF1": "up", "ALDH6A1": "down", "ENTPD5": "down", "COQ6": "up", "LIN52": "up"},
                 {"BBOF1": -0.01, "COQ6": -0.01})
for s, (x1, y1) in pd_.items():
    t = {"FAM161B": "Fam161b", "BBOF1": "Bbof1", "ALDH6A1": "Aldh6a1", "ENTPD5": "Entpd5", "COQ6": "Coq6",
         "LIN52": "Lin52"}.get(s)
    if t in pc:
        x0, y0 = pc[t]
        ax.plot([x0, x1], [y0 - 0.1, y1 + 0.1], color=PAL["mid"], lw=0.5, zorder=0)
# the database pairing RNF113A -> Rnf113a2
xa, ya = pa["RNF113A"]
xc, yc = pc["Rnf113a2"]
ax.annotate("", xy=(xc, yc + 0.9), xytext=(xa, ya + 0.02),
            arrowprops=dict(arrowstyle="-", color=A2C, lw=0.9, ls=(0, (3, 2)), connectionstyle="arc3,rad=-0.12"))
ax.text(0.47, 3.42, f"Ensembl 116 one-to-one and Alliance best match: {gene('RNF113A')} to {gene('Rnf113a2')}",
        ha="center", va="center", fontsize=5.5)
ax.text(0.29, -0.4, "Shared gene order places " + gene("Rnf113a1") + " at the position of " + gene("RNF113A"),
        ha="center", va="center", fontsize=5.5)
ax.text(0.80, -0.4, gene("Rnf113a2") + " lies inside " + gene("Bbof1") + "; human " + gene("BBOF1") + " holds no copy",
        ha="center", va="center", fontsize=5.5)
for xx, yy, kb in ((0.10, 1.45, 20), (x0r, 1.45, 20)):
    w = kb * 1000 / BP
    ax.plot([xx, xx + w], [yy, yy], color=INK, lw=0.6)
    ax.text(xx + w + 0.005, yy, f"{kb} kb", ha="left", va="center", fontsize=5)

# ---------------------------------------------------------------- B: orthology calls
ax = mm_axes(fig, 25, 6, 50, 57)
ax.set_xlim(-0.5, 1.5)
ax.axis("off")
panel_letter(fig, ax, "B", dx_mm=-25, dy_mm=0.5)
RESOURCES = ["Ensembl 113", "Ensembl 114", "Ensembl 115", "Ensembl 116", "New Ensembl", "Alliance", "HCOP", "NCBI",
             "MGI"]
ax.set_ylim(len(RESOURCES) + 0.6, -1.3)
ax.text(0, -1.0, gene("Rnf113a1") + "\n(X)", ha="center", va="center", fontsize=6)
ax.text(1, -1.0, gene("Rnf113a2") + "\n(chr12)", ha="center", va="center", fontsize=6)


def cell_text(res, m):
    if res == "New Ensembl":
        x = O[(O.resource == "Ensembl new platform") & (O.human == "RNF113A") & (O.mouse == m)]
    elif res == "Ensembl 116":
        x = O[(O.resource == "Ensembl Compara 116") & (O.human == "RNF113A") & (O.mouse == m)]
    else:
        x = O[(O.resource == res) & (O.human == "RNF113A") & (O.mouse == m)]
    if not len(x):
        if res == "Ensembl 116":
            b = O[(O.resource == "Ensembl Compara 116") & (O.human == "RNF113B") & (O.mouse == m)]
            if len(b):
                return "paired with\n" + gene("RNF113B"), "none"
        return "none", "none"
    r = x.iloc[0]
    if r.call.startswith("no "):
        return "none", "none"
    if res.startswith("Ensembl 11") and res != "Ensembl 116":
        return f"one-to-many\n{r.identity:.1f}%", "listed"
    if res == "Ensembl 116":   # call and confidence read from the Compara 116 row
        hc = dict(kv.split("=") for kv in r.detail.split("; "))["is_high_confidence"]
        call = r.call.replace("ortholog_", "").replace("one2one", "one-to-one").replace("one2many", "one-to-many")
        return f"{call} {r.identity:.1f}%\n{'high' if hc == '1' else 'low'} confidence", "chosen"
    if res == "New Ensembl":
        return "reciprocal\nbest hit", "chosen"
    if res == "Alliance":
        n = r.detail.split(";")[0].split("=")[1]
        return (f"{n} methods\nbest score" if r.call == "best score" else f"{n} methods"), (
            "chosen" if r.call == "best score" else "listed")
    if res == "HCOP":
        return f"{r.call}", "listed"
    if res == "NCBI":
        return "ortholog", "chosen"
    if res == "MGI":
        return "own class", "listed"
    return r.call, "listed"


FILL = {"chosen": PAL["violet_mid"], "listed": PAL["violet_light"], "none": "white"}
for i, res in enumerate(RESOURCES):
    ax.text(-0.58, i, res, ha="right", va="center", fontsize=6)
    for j, m in enumerate(("Rnf113a1", "Rnf113a2")):
        t, kind = cell_text(res, m)
        ax.add_patch(Rectangle((j - 0.47, i - 0.44), 0.94, 0.88, facecolor=FILL[kind], edgecolor=PAL["mid"], lw=0.3))
        ax.text(j, i, t, ha="center", va="center", fontsize=5, linespacing=1.0)
for j, (kind, lab) in enumerate((("chosen", "sole or best match"), ("listed", "one of several"))):
    ax.add_patch(Rectangle((-1.3 + 1.25 * j, len(RESOURCES) - 0.05), 0.14, 0.4, facecolor=FILL[kind],
                           edgecolor=PAL["mid"], lw=0.3, clip_on=False))
    ax.text(-1.1 + 1.25 * j, len(RESOURCES) + 0.15, lab, ha="left", va="center", fontsize=5.5)

# ---------------------------------------------------------------- C: mouse lines
ax = mm_axes(fig, 99, 13, 38, 49)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-20, dy_mm=0.5)
order = ML.copy()
order["law"] = order.lab == "Lawson 2020"
order = order.sort_values(["law", "Rnf113a1"], ascending=[False, False]).reset_index(drop=True)
y = np.arange(len(order))
ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.axvline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.axvline(0.5, color=PAL["mid2"], lw=0.5, ls=":", zorder=0)
for yy, r in zip(y, order.itertuples()):
    ax.plot([r.Rnf113a1, r.Rnf113a2], [yy, yy], color=PAL["light"], lw=0.8, zorder=1)
ax.scatter(order.Rnf113a1, y, s=14, color=A1C, edgecolor=INK, linewidth=0.3, zorder=3, label=gene("Rnf113a1"))
ax.scatter(order.Rnf113a2, y, s=14, marker="D", color=A2C, edgecolor=INK, linewidth=0.3, zorder=3, label=gene("Rnf113a2"))
nl = int(order.law.sum())
ax.axhline(nl - 0.5, color=PAL["mid"], lw=0.4)
ax.set_yticks(y)
ax.set_yticklabels(order.line, fontsize=5.5)
ax.set_ylim(len(order) - 0.5, -0.7)
ax.set_xlim(-0.3, 1.15)
ax.set_xlabel("Knockout depletion")
ax.text(1.13, nl / 2 - 0.5, "one study", rotation=270, ha="left", va="center", fontsize=5)
ax.text(1.13, nl + (len(order) - nl) / 2 - 0.5, "six other studies", rotation=270, ha="left", va="center", fontsize=5)
ax.legend(loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1, bbox_to_anchor=(1.0, 0.0))

# ---------------------------------------------------------------- D: human lines
ax = mm_axes(fig, 152, 13, 17, 49)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-8, dy_mm=0.5)
rng = np.random.default_rng(1)
for i, (g, col) in enumerate((("RNF113A", A1C), ("RNF113B", PAL["mid"]))):
    v = HB[g].dropna().values
    ax.scatter(i + rng.uniform(-0.3, 0.3, len(v)), np.clip(v, -0.8, 2.2), s=1.5, color=col, alpha=0.35, lw=0)
    ax.plot([i - 0.38, i + 0.38], [np.median(v)] * 2, color=INK, lw=0.8)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.axhline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.set_xticks([0, 1])
ax.set_xticklabels([gene("RNF113A"), gene("RNF113B")], fontsize=5.5, rotation=30)
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(-0.85, 2.25)
ax.set_ylabel("Knockout depletion, human lines")
ax.tick_params(axis="x", length=0)

audit_text(fig)
OUT.mkdir(exist_ok=True)
save(fig, str(OUT / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(OUT / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
