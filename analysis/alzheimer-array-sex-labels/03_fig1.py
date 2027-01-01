"""Figure 1: label-free sex calls contradict the deposited sex of 16 Alzheimer arrays, three donors carry the
opposite sex in every called region, and the corrected labels change two published sex-stratified designs.
Reads results/ and numbers.json only."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
S = json.load(open(RES / "summary.json"))
A = pd.read_csv(RES / "array_calls.tsv", sep="\t")
dons = pd.read_csv(RES / "donors.tsv", sep="\t")
fp = pd.read_csv(RES / "fingerprint_pairs.tsv", sep="\t")
null = pd.read_csv(RES / "cao_null.tsv", sep="\t").n_probesets.to_numpy()
hc = pd.read_csv(RES / "hc_limma.tsv", sep="\t").set_index("labels")
CP, GR, DK, LT = PAL["magenta"], PAL["mid"], PAL["ink2"], PAL["light"]
fig = new_figure(height_mm=116)

# ---------------- A: XIST score against Y score ----------------
ax = mm_axes(fig, 12, 62, 42, 44)
style_axes(ax)
ok = A[A.called & ~A.mismatch]
ax.scatter(ok.Xs, ok.Ys, s=5, color=GR, lw=0, label="matches label")
m = A[A.mismatch & A.is_ad]
ax.scatter(m.Xs, m.Ys, s=9, color=CP, lw=0, label="Alzheimer's, mismatch")
m = A[A.mismatch & ~A.is_ad]
ax.scatter(m.Xs, m.Ys, s=9, facecolor="white", edgecolor=CP, lw=0.6, label="control, mismatch")
u = A[~A.called]
ax.scatter(u.Xs, u.Ys, s=9, facecolor="white", edgecolor=PAL["ink"], lw=0.6, label="both high")
ax.axvline(S["X_threshold"], color=DK, lw=0.5, ls=(0, (2, 2)))
ax.axhline(S["Y_threshold"], color=DK, lw=0.5, ls=(0, (2, 2)))
ax.set_xlabel(f"{gene('XIST')} score (z)")
ax.set_ylabel("Y-gene score (z)")
ax.text(1.0, 1.45, "female\nprofile", ha="center", va="center", fontsize=6)
ax.text(-1.0, 1.45, "male\nprofile", ha="center", va="center", fontsize=6)
ax.set_ylim(min(-1.4, float(A.Ys.min()) - 0.1), 1.85)   # keep every array in view
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0), fontsize=5.5, handletextpad=0.2, borderaxespad=0.1,
          frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------- B: Alzheimer donors by region ----------------
ax = mm_axes(fig, 70, 60, 34, 46)
REG = ["HC", "EC", "PCG", "SFG"]
ad = dons[dons.is_ad].copy()
ad["rank"] = np.where(ad.donor_level, 0, np.where(ad.n_mismatch > 0, 1, 2))
ad = ad.sort_values(["rank", "sex_dep", "donor"]).reset_index(drop=True)
for i, d in ad.iterrows():
    y = len(ad) - 1 - i
    g = A[A.donor == d.donor].set_index("region")
    for j, r in enumerate(REG):
        if r not in g.index:
            continue
        a = g.loc[r]
        if not a.called:
            ax.add_patch(__import__("matplotlib").patches.Rectangle((j + 0.08, y + 0.08), 0.84, 0.84, facecolor="white",
                                                                     edgecolor=PAL["ink"], lw=0.5))
        else:
            ax.add_patch(__import__("matplotlib").patches.Rectangle((j + 0.04, y + 0.04), 0.92, 0.92, lw=0,
                                                                     facecolor=CP if a.mismatch else LT))
    ax.text(-0.25, y + 0.5, d.sex_dep, ha="right", va="center", fontsize=5)
ax.set_xlim(-1.0, 4)
ax.set_clip_on(False)
ax.set_ylim(0, len(ad))
ax.axis("off")
for j, r in enumerate(REG):
    ax.text(j + 0.5, len(ad) + 0.4, r, ha="center", va="bottom", fontsize=5.5, rotation=90)
ax.text(-0.6, len(ad) + 0.4, "label", ha="center", va="bottom", fontsize=5.5, rotation=90)
nd = int(ad.donor_level.sum())
ax.plot([4.15, 4.15], [len(ad) - nd + 0.1, len(ad) - 0.1], color=PAL["ink"], lw=0.6, clip_on=False)
ax.text(4.35, len(ad) - nd / 2, "every called\narray opposite", ha="left", va="center", fontsize=5.5)
na = int((ad["rank"] == 1).sum())
ax.plot([4.15, 4.15], [len(ad) - nd - na + 0.1, len(ad) - nd - 0.1], color=PAL["ink"], lw=0.6, clip_on=False)
ax.text(4.35, len(ad) - nd - na / 2, "one array\nopposite", ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-4, dy_mm=4)

# ---------------- C: autosomal fingerprint ----------------
ax = mm_axes(fig, 132, 62, 38, 44)
style_axes(ax)
bins = np.linspace(-1, 1, 81)
mid = (bins[1:] + bins[:-1]) / 2
for y0, sel, c in [(2, ~fp.same_donor, GR), (1, fp.same_donor, PAL["ink2"])]:
    h, _ = np.histogram(fp[sel].r, bins=bins)
    ax.fill_between(mid, y0, y0 + 0.85 * h / h.max(), step="mid", color=c, lw=0)
fl = pd.read_csv(RES / "fingerprint_flagged.tsv", sep="\t")
dlf = fl[fl.kind == "donor_level"].set_index("donor").loc[ad.donor[ad.donor_level]]  # same order as B, top to bottom
for k, (_, r) in enumerate(dlf.iterrows()):
    yy = 0.15 + 0.3 * (len(dlf) - 1 - k)
    ax.plot([r.r_min, r.r_max], [yy, yy], color=CP, lw=0.8, solid_capstyle="butt")
    ax.scatter([r.r_median], [yy], s=8, color=CP, lw=0, zorder=3)
ax.axvline(S["fp_diff_p999"], color=DK, lw=0.5, ls=(0, (2, 2)))
ax.set_yticks([0.45, 1.3, 2.3])
ax.set_yticklabels(["three\ndonors", "same\ndonor", "different\ndonors"])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.05, 3.0)
ax.set_xlim(-1, 1)
ax.set_xlabel("Autosomal fingerprint r")
panel_letter(fig, ax, "C", dx_mm=-12)

# ---------------- D: Cao 2019 design ----------------
ax = mm_axes(fig, 12, 11, 58, 34)
style_axes(ax)
ax.hist(null, bins=np.arange(0, null.max() + 100, 100), color=GR, lw=0)
for v, lab, c in [(N["cao_deposited_n"], "deposited\nlabels", DK), (N["cao_corrected_n"], "corrected\nlabels", CP)]:
    ax.axvline(v, color=c, lw=1.0)
    ax.text(v + 60, ax.get_ylim()[1] * 0.92, f"{lab}\n{v:,}", ha="left", va="top", fontsize=5.5)
ax.set_xlabel("Probe sets differing between female and male\nAlzheimer's arrays (SFG, ages 70–99)")
ax.set_ylabel("Random relabelings")
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------- E: 2024 hippocampus design ----------------
ax = mm_axes(fig, 90, 11, 38, 34)
style_axes(ax)
x = np.arange(2)
w = 0.36
for k, (lab, c) in enumerate([("deposited", GR), ("corrected", CP)]):
    v = [hc.loc[lab, "F_AD_vs_F_CT"], hc.loc[lab, "M_AD_vs_M_CT"]]
    ax.bar(x + (k - 0.5) * w, v, width=w, color=c, lw=0, label=f"{lab} labels")
ax.set_xticks(x)
ax.set_xticklabels(["women", "men"])
ax.set_ylabel("Probe sets, Alzheimer's vs\ncontrol hippocampus")
ax.yaxis.set_major_formatter(__import__("matplotlib").ticker.FuncFormatter(lambda v, _: f"{v / 1000:.0f}k" if v else "0"))
ax.legend(loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "E", dx_mm=-12)

# ---------------- F: ratio ----------------
ax = mm_axes(fig, 146, 11, 24, 34)
style_axes(ax)
rat = [hc.loc["deposited", "ratio_F_over_M"], hc.loc["corrected", "ratio_F_over_M"]]
loo = pd.read_csv(RES / "hc_loo.tsv", sep="\t")
ax.bar([0, 1], rat, width=0.6, color=[GR, CP], lw=0)
for i, (v, lab) in enumerate(zip(rat, ["deposited", "corrected"])):
    lr = loo[loo["labels"] == lab].ratio_F_over_M
    ax.plot([i, i], [lr.min(), lr.max()], color=PAL["ink"], lw=0.6)   # range with any one array left out
    ax.text(i + 0.06, v + 0.15, f"{v:.1f}", ha="left", va="bottom", fontsize=6)
ax.set_xticks([0, 1])
ax.set_xticklabels(["deposited", "corrected"], rotation=30, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, float(np.ceil(loo.ratio_F_over_M.max())) + 0.5)
ax.set_ylabel("Ratio, women to men")
panel_letter(fig, ax, "F", dx_mm=-9)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
dst = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", dst / "fig1.png")
print("fig1 written")
