#!/usr/bin/env python3
"""Figure 1: TNFRSF6B loss goes with shorter lifespan for body size across mammals, across models, loss events, and
orders, and the losses are not contradicted by RefSeq gene models."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
SITE = A.parents[1] / "site" / "assets" / "figures" / A.name
N = json.load(open(A / "numbers.json"))
sp = pd.read_csv(R / "tnfrsf6b_species.tsv", sep="\t")
ev = pd.read_csv(R / "tnfrsf6b_events.tsv", sep="\t")
ct = pd.read_csv(R / "tnfrsf6b_contrasts.tsv", sep="\t")
oc = pd.read_csv(R / "tnfrsf6b_orders.tsv", sep="\t")
scan = pd.read_csv(R / "scan_loss_primary.tsv.gz", sep="\t")
ref = pd.read_csv(R / "tnfrsf6b_refseq.tsv", sep="\t")
C_LOST, C_INT = PAL["magenta"], PAL["blue"]
GROUPS = [("Rodentia", "Rodents", PAL["sage"]), ("Eulipotyphla", "Eulipotyphla", PAL["violet"]),
          (None, "Other orders", PAL["dusty_dark"])]
rng = np.random.default_rng(1)

fig = new_figure(height_mm=104)
H, Y1, Y2 = 34, 61, 10

# ---------------------------------------------------------------- A: lifespan for body size, intact vs lost
ax = mm_axes(fig, 13, Y1, 36, H)
style_axes(ax)
c = sp[sp.status.isin(["I", "PI", "L"])].copy()
c["x"] = np.where(c.status == "L", 1.0, 0.0)
for o, lab, col in GROUPS:
    s = c[c.order == o] if o else c[~c.order.isin([g[0] for g in GROUPS if g[0]])]
    ax.plot(s.x + rng.uniform(-0.28, 0.28, len(s)), s.lifespan_ratio, "o", ms=1.6, mew=0, color=col, alpha=0.75,
            label=lab, rasterized=True)
for x, st, med in [(0, "intact", N["median_ratio_intact"]), (1, "lost", N["median_ratio_lost"])]:
    ax.plot([x - 0.36, x + 0.36], [med, med], color=PAL["ink"], lw=0.9)
ax.set_yscale("log")
ax.set_yticks([0.25, 0.5, 1, 2, 4])
ax.set_yticklabels(["0.25", "0.5", "1", "2", "4"])
ax.minorticks_off()
ax.set_ylim(0.15, 9)
ax.axhline(1, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_xticks([0, 1])
ax.set_xticklabels([f"Intact\n(n = {N['n_intact']})", f"Lost\n(n = {N['n_lost']})"])
ax.set_xlim(-0.55, 1.55)
ax.set_ylabel("Maximum lifespan relative\nto body-size expectation")
ax.legend(loc="upper right", fontsize=5.2, markerscale=2, handletextpad=0.1, borderaxespad=0.1, frameon=False,
          bbox_to_anchor=(1.05, 1.06))
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------------------------------------------------------- B: forest plot across models
ax = mm_axes(fig, 82, Y1, 30, H)
style_axes(ax)
rows = [("primary", "Primary model"), ("lambda_ml", "Lambda refitted"), ("lambda1", "Lambda 1"),
        ("n50", "Contig N50 ≥ 1 Mb"), ("no_rodents", "Without rodents"), ("no_glires", "Without rodents, lagomorphs"),
        ("rodents_only", "Rodents only"), ("fmat", "Plus female maturity"), ("captive", "Captive records only"),
        ("ul", "Uncertain losses as lost"), ("rate", "Plus substitution rate"), ("zoo", "Zoo life expectancy")]
yy = np.arange(len(rows))[::-1]
for i, (k, lab) in enumerate(rows):
    d = N["models"][k]
    col = PAL["ink2"] if k in ("rodents_only", "zoo") else C_LOST
    ax.plot([d["fold_lo"], d["fold_hi"]], [yy[i], yy[i]], color=col, lw=0.8)
    ax.plot(d["fold"], yy[i], "o", ms=2.6, color=col, mew=0)
ax.axvline(1, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_xscale("log")
ax.set_xticks([0.4, 0.7, 1, 1.4])
ax.set_xticklabels(["0.4", "0.7", "1", "1.4"])
ax.minorticks_off()
ax.set_xlim(0.3, 1.6)
ax.set_yticks(yy)
ax.set_yticklabels([r[1] for r in rows], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.set_xlabel("Lifespan with loss (fold, 95% CI)")
panel_letter(fig, ax, "B", dx_mm=-31)

# ---------------------------------------------------------------- C: genome-wide rank in the shorter-lifespan direction
ax = mm_axes(fig, 131, Y1, 36, H)
style_axes(ax)
neg = scan[scan.t < 0].sort_values("p", kind="mergesort").reset_index(drop=True).head(40)
rk = np.arange(1, len(neg) + 1)
is_t = (neg.symbol == "TNFRSF6B").values
ax.plot(rk[~is_t], -np.log10(neg.p[~is_t]), "o", ms=2.0, color=PAL["mid"], mew=0)
ax.plot(rk[is_t], -np.log10(neg.p[is_t]), "o", ms=3.4, color=C_LOST, mew=0)
ax.annotate(gene("TNFRSF6B"), (rk[is_t][0], -np.log10(neg.p[is_t].iloc[0])), xytext=(12, 5.6), fontsize=5.5,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
thr = scan[(scan.t < 0) & (scan.q_neg <= 0.05)].p.max()
ax.axhline(-np.log10(thr), color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
ax.text(40, -np.log10(thr) + 0.12, "q = 0.05", fontsize=5.5, ha="right", va="bottom")
ax.set_xlim(0, 41)
ax.set_ylim(2.5, 9)
ax.set_xlabel("Rank, loss with shorter lifespan")
ax.set_ylabel("−log$_{10}$ P")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: independent contrasts, losses vs intact sisters
ax = mm_axes(fig, 13, Y2, 36, H)
style_axes(ax)
lo, hi = -0.5, 0.7
ax.plot([lo, hi], [lo, hi], color=PAL["mid"], lw=0.5, ls="--", zorder=0)
size = 2.0 + 1.1 * np.sqrt(ct.n_lost)
col = np.where(ct["diff"] < 0, C_LOST, PAL["ink2"])
if not ((ct[["sister_resid", "lost_resid"]].min().min() > lo) and (ct.sister_resid.max() < hi)
        and (ct.lost_resid.max() < 0.42)):
    raise RuntimeError("a contrast lies outside the panel D axes")
# largest points first, with a white edge, so that small contrasts lying on a large one stay visible
for k in np.argsort(-size.values, kind="mergesort"):
    ax.plot(ct.sister_resid.iloc[k], ct.lost_resid.iloc[k], "o", ms=size.iloc[k], color=col[k], mec="white", mew=0.4,
            alpha=0.85)
ax.set_xlim(lo, hi)
ax.set_ylim(lo, 0.42)
vals = [0.4, 0.7, 1, 2, 4]
ax.set_xticks(np.log10(vals))
ax.set_yticks(np.log10(vals[:4]))
ax.set_xticklabels([f"{v:g}" for v in vals])
ax.set_yticklabels([f"{v:g}" for v in vals[:4]])
ax.set_xlabel("Intact sister clade (lifespan ratio)")
ax.set_ylabel("Losses (lifespan ratio)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C_LOST, ms=3, label="Losses shorter-lived"),
                   Line2D([], [], marker="o", ls="", color=PAL["ink2"], ms=3, label="Losses longer-lived")],
          loc="upper left", fontsize=5.2, handletextpad=0.1, borderaxespad=0.1, frameon=False)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: orders with losses
ax = mm_axes(fig, 82, Y2, 30, H)
style_axes(ax)
o = oc[oc.lost > 0].sort_values(["lost", "called"], ascending=[True, True], kind="mergesort").reset_index(drop=True)
yy = np.arange(len(o))
ax.barh(yy, o.called, color=PAL["light"], height=0.65)
ax.barh(yy, o.lost, color=C_LOST, height=0.65)
for i, r in o.iterrows():
    ax.text(r.called + 1.5, yy[i], f"{r.lost}/{r.called}", va="center", fontsize=5.2)
ax.set_yticks(yy)
ax.set_yticklabels(o.order, fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Species called")
ax.set_xlim(0, max(o.called) * 1.3)
ax.legend(handles=[Patch(color=C_LOST, label="Lost"), Patch(color=PAL["light"], label="Intact")], loc="lower right",
          fontsize=5.2, handlelength=0.8, frameon=False)
panel_letter(fig, ax, "E", dx_mm=-24)

# ---------------------------------------------------------------- F: RefSeq gene models
ax = mm_axes(fig, 131, Y2, 36, H)
style_axes(ax)
ann = ref[ref.annotated]
bars = []
for st, lab in [(["I", "PI"], "Called intact"), (["L"], "Called lost")]:
    s = ann[ann.status.isin(st)]
    has = s.refseq_tnfrsf6b.astype(bool)
    lq = has & s.all_low_quality.fillna(False).astype(bool)
    bars.append((lab, int((has & ~lq).sum()), int(lq.sum()), int((~has).sum())))
yy = np.array([1, 0])
for (lab, ok, lq, no), y in zip(bars, yy):
    ax.barh(y, ok, color=C_INT, height=0.55)
    ax.barh(y, lq, left=ok, color=PAL["peach"], height=0.55)
    ax.barh(y, no, left=ok + lq, color=PAL["light"], height=0.55)
    ax.text(ok + lq + no + 2, y, str(ok + lq + no), va="center", fontsize=5.5)
ax.set_yticks(yy)
ax.set_yticklabels([b[0] for b in bars])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, 2.3)
ax.set_xlabel("Species with RefSeq annotation")
ax.set_xlim(0, max(sum(b[1:]) for b in bars) * 1.15)
ax.legend(handles=[Patch(color=C_INT, label="RefSeq model (flag not checked)"), Patch(color=PAL["peach"], label="Model flagged low quality"),
                   Patch(color=PAL["light"], label="No RefSeq gene")], loc="upper right", fontsize=5.2,
          handlelength=0.8, frameon=False, bbox_to_anchor=(1.02, 1.04))
panel_letter(fig, ax, "F", dx_mm=-18)

audit_text(fig)
save(fig, str(A / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(A / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
