"""Array vs RRBS group contrasts in the same mice, in units of each measure's isochronic old-young gap.

Mice measured on both platforms are matched by mouse label (long-term groups). For each measure (array: the ridge
clock on all CpGs; RRBS: the clocks that pass the positive control, oriented so that higher means older), a contrast
between groups is divided by the measure's gap between old and young isochronic mice (OldIso + OldIsoRec vs
YoungIso + YoungIsoRec), so that the two platforms are on one scale. Paired bootstrap (mice resampled within group,
2,000 draws, seed 42) gives the interval of the array - RRBS difference. Also the RRBS contrasts in all 46 mice.

The array values are used as run and also chip-adjusted: each array's prediction minus the chip offset of the
least-squares model of age acceleration on group and chip in the 40 long-term livers (results/array_clock.json; chip A
is the reference, and age is constant within group, so the offsets are the same for predicted age). Each offset rests
on the few livers of split groups, so the chip-adjusted intervals hold the offsets fixed and omit their uncertainty."""
import json

import numpy as np
import pandas as pd

from common import ISO, LONG, RES

A = pd.read_csv(RES / "array_predictions.tsv", sep="\t")
A = A[A.group.isin(LONG)][["mouse", "group", "chip_label", "chron_months", "pred_all"]]
chip_coef = json.load(open(RES / "array_clock.json"))["chip_adjusted"]["chip_coefs"]["all"]
offset = {c: chip_coef.get(f"C(chip_label)[T.{c}]", 0.0) for c in sorted(A.chip_label.unique())}
if len(chip_coef) != len(offset) - 1:
    raise RuntimeError(f"chip offsets {chip_coef} do not match the chips of the long-term livers {sorted(offset)}")
A["pred_all_chipadj"] = A.pred_all - A.chip_label.map(offset)
R = pd.read_csv(RES / "rrbs_scores.tsv", sep="\t")
rr = json.load(open(RES / "rrbs.json"))
measures = rr["passing"]
M = A.merge(R.drop(columns=["group"]), on="mouse", how="inner")
if not np.allclose(M.chron_months, M.chron_years * 12, atol=0.01):
    raise RuntimeError("chronological ages differ between platforms for matched mice")
print("matched mice", len(M), M.group.value_counts().to_dict())
flip = {}
for nm in measures:
    old = R[R.group.isin(["OldIso", "OldIsoRec"])][nm].mean()
    yng = R[R.group.isin(["YoungIso", "YoungIsoRec"])][nm].mean()
    flip[nm] = bool(old < yng)
    if flip[nm]:
        M[nm], R[nm] = -M[nm], -R[nm]

PAIRS = [("OldHet", "OldIso"), ("OldHetRec", "OldIsoRec"), ("YoungHet", "YoungIso"), ("YoungHetRec", "YoungIsoRec"),
         ("YoungHet", "YoungHetRec")]


def contrasts(df, col):
    g = df.groupby("group")[col].mean()
    gap = df[df.group.isin(["OldIso", "OldIsoRec"])][col].mean() - df[df.group.isin(["YoungIso", "YoungIsoRec"])][col].mean()
    out = {f"{a}-{b}": float((g[a] - g[b]) / gap) for a, b in PAIRS}
    out["old_attached_detached_ratio"] = float((g["OldHet"] - g["OldIso"]) / (g["OldHetRec"] - g["OldIsoRec"]))
    return out


obs_a = contrasts(M, "pred_all")
obs_c = contrasts(M, "pred_all_chipadj")
res = {"matched_mice": int(len(M)), "measures": measures, "flipped": flip, "array": obs_a, "rrbs": {}, "diff": {},
       "rrbs_all46": {}, "chip_offsets_all": offset, "array_chip_adjusted": obs_c, "diff_chip_adjusted": {}}
for nm in measures:
    obs_r = contrasts(M, nm)
    rng = np.random.default_rng(42)
    boots, boots_c = [], []
    for _ in range(2000):
        idx = np.concatenate([rng.choice(np.where(M.group.values == g)[0], int((M.group == g).sum()), replace=True)
                              for g in LONG])
        bb = M.iloc[idx]
        ca, cc, cr = contrasts(bb, "pred_all"), contrasts(bb, "pred_all_chipadj"), contrasts(bb, nm)
        boots.append({k: ca[k] - cr[k] for k in ca})
        boots_c.append({k: cc[k] - cr[k] for k in cc})
    res["rrbs"][nm] = obs_r
    for key, obs, bs in (("diff", obs_a, boots), ("diff_chip_adjusted", obs_c, boots_c)):
        res[key][nm] = {}
        for k in obs:
            d = np.array([b[k] for b in bs])
            res[key][nm][k] = {"est": obs[k] - obs_r[k], "lo": float(np.percentile(d, 2.5)),
                               "hi": float(np.percentile(d, 97.5)),
                               "p": float(2 * min((d <= 0).mean(), (d >= 0).mean()))}
    res["rrbs_all46"][nm] = contrasts(R, nm)
json.dump(res, open(RES / "compare.json", "w"), indent=1, sort_keys=True)
for k in obs_a:
    print(f"{k:28s} array {obs_a[k]:+.3f} chip-adjusted {obs_c[k]:+.3f} | " + " ".join(
        f"{nm} {res['rrbs'][nm][k]:+.3f} [{res['diff'][nm][k]['lo']:+.2f},{res['diff'][nm][k]['hi']:+.2f}]" for nm in measures))
