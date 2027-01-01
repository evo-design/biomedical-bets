"""Step 7. How is splenic CD8A mRNA split between CD8-beta T cells, NK cells and
littoral cells, estimated within spleen and without dissociation?

GTEx v10 spleen (per-sample TPM from step 2). Model, ordinary least squares on linear TPM with an intercept:
    CD8A = i + a*CD8B + b*KLRF1 + c*STAB2
fitted across spleen samples. The share of all splenic CD8A attributed to each term is coefficient x summed marker /
summed CD8A (the intercept takes the rest). STAB2 marks littoral cells (step 1: the spleen littoral cluster has STAB2
1,331.6 nCPM, every other spleen cluster at most 12.6). The fit is within spleen, so it does not assume blood
CD8A:CD8B ratios (step 2 does). Because STAB2 is measured with noise, the STAB2 share is attenuated toward zero and is
read as a lower bound. The same model without an intercept (also reported) fails the shuffled-label control: a
shuffled STAB2 still takes a fifth of splenic CD8A, because without an intercept any positive column absorbs the
constant part.

Controls: (1) whole blood, where STAB2 is near zero, should give a STAB2 share near zero; (2) STAB2 shuffled across
spleen samples should give a share near zero; (3) a planted littoral component (CD8A + k*STAB2, k set so that the
planted amount is 20% of the original splenic CD8A) should raise the estimate by about that amount.
Sensitivity: CD8B + CD8B2, TRDC added, FHOD1 or LYVE1 in place of STAB2, log-ratio form dropped. Bootstrap over samples.

Outputs (results/): gtex_share.tsv, gtex_share_numbers.json
"""
import numpy as np
import pandas as pd
from scipy.optimize import nnls

from common import RES, write_json, write_tsv

N_BOOT = 2000
SEED = 20261224
PLANT = 0.20


def shares(d, markers, y="CD8A", intercept=True):
    X = d[markers].to_numpy(dtype=float)
    yv = d[y].to_numpy(dtype=float)
    tot = yv.sum()
    if intercept:
        coef, *_ = np.linalg.lstsq(np.c_[np.ones(len(d)), X], yv, rcond=None)
        out = {m: float(c * d[m].sum() / tot) for m, c in zip(markers, coef[1:])}
        out["intercept"] = float(coef[0] * len(d) / tot)
        return out
    coef, _ = nnls(X, yv)
    out = {m: float(c * d[m].sum() / tot) for m, c in zip(markers, coef)}
    out["intercept"] = 0.0
    return out


def boot_ci(d, markers, target, rng, n=N_BOOT, intercept=True):
    vals = []
    for _ in range(n):
        s = d.iloc[rng.integers(0, len(d), len(d))]
        vals.append(shares(s, markers, intercept=intercept)[target])
    return np.percentile(vals, [2.5, 97.5])


def main():
    df = pd.read_csv(RES / "gtex_samples.tsv", sep="\t")
    spl = df[df["tissue"] == "spleen"].reset_index(drop=True)
    bl = df[df["tissue"] == "whole_blood"].reset_index(drop=True)
    rng = np.random.default_rng(SEED)
    base = ["CD8B", "KLRF1", "STAB2"]

    rows = []

    def add(name, d, markers, target="STAB2", ci=True, intercept=True):
        s = shares(d, markers, intercept=intercept)
        lo, hi = boot_ci(d, markers, target, rng, intercept=intercept) if ci else (np.nan, np.nan)
        r = {"model": name, "n": len(d), "littoral_term": target, "share_littoral": s[target],
             "ci_lo": lo, "ci_hi": hi, "share_CD8B": s.get("CD8B", np.nan), "share_KLRF1": s.get("KLRF1", np.nan),
             "share_TRDC": s.get("TRDC", np.nan), "share_intercept": s["intercept"],
             "share_unexplained": 1 - sum(s.values())}
        rows.append(r)
        return r

    main_fit = add("spleen: CD8B + KLRF1 + STAB2", spl, base)
    add("spleen: CD8B+CD8B2 + KLRF1 + STAB2", spl.assign(CD8B=spl["CD8B"] + spl["CD8B2"]), base)
    add("spleen: + TRDC", spl, base + ["TRDC"])
    add("spleen: FHOD1 for STAB2", spl, ["CD8B", "KLRF1", "FHOD1"], target="FHOD1")
    add("spleen: LYVE1 for STAB2", spl, ["CD8B", "KLRF1", "LYVE1"], target="LYVE1")
    neg_blood = add("blood (negative control)", bl, base)
    noint = add("spleen: no intercept, non-negative (first version; fails shuffled control)", spl, base,
                intercept=False)
    sh0 = []
    for _ in range(200):
        s = spl.copy()
        s["STAB2"] = rng.permutation(s["STAB2"].to_numpy())
        sh0.append(shares(s, base, intercept=False)["STAB2"])
    # Shuffled STAB2 (negative control), 200 shuffles; report the mean and the 97.5th percentile.
    sh = []
    for _ in range(200):
        s = spl.copy()
        s["STAB2"] = rng.permutation(s["STAB2"].to_numpy())
        sh.append(shares(s, base)["STAB2"])
    rows.append({"model": "spleen: STAB2 shuffled (negative control, 200 shuffles)", "n": len(spl),
                 "littoral_term": "STAB2", "share_littoral": float(np.mean(sh)), "ci_lo": float(np.percentile(sh, 2.5)),
                 "ci_hi": float(np.percentile(sh, 97.5))})
    # Planted littoral component (positive control).
    k = PLANT * spl["CD8A"].sum() / spl["STAB2"].sum()
    pl = spl.assign(CD8A=spl["CD8A"] + k * spl["STAB2"])
    s_pl = shares(pl, base)
    planted_true = (k * spl["STAB2"].sum() + main_fit["share_littoral"] * spl["CD8A"].sum()) / pl["CD8A"].sum()
    rows.append({"model": f"spleen: planted littoral CD8A (+{PLANT:.0%} of total)", "n": len(spl),
                 "littoral_term": "STAB2", "share_littoral": s_pl["STAB2"], "ci_lo": np.nan, "ci_hi": np.nan,
                 "share_CD8B": s_pl["CD8B"], "share_KLRF1": s_pl["KLRF1"]})
    tab = pd.DataFrame(rows)
    write_tsv(tab, RES / "gtex_share.tsv")

    out = {
        "n_spleen": int(len(spl)), "n_blood": int(len(bl)), "n_boot": N_BOOT,
        "share_lc": main_fit["share_littoral"], "share_lc_ci_lo": float(main_fit["ci_lo"]),
        "share_lc_ci_hi": float(main_fit["ci_hi"]), "share_cd8b_t": main_fit["share_CD8B"],
        "share_nk": main_fit["share_KLRF1"], "share_unexplained": main_fit["share_unexplained"],
        "lc_over_t": main_fit["share_littoral"] / main_fit["share_CD8B"],
        "share_intercept": main_fit["share_intercept"],
        "share_lc_sens_min": float(tab.loc[tab["model"].str.startswith("spleen:") & ~tab["model"].str.contains(
            "shuffled|planted|no intercept"), "share_littoral"].min()),
        "share_lc_sens_max": float(tab.loc[tab["model"].str.startswith("spleen:") & ~tab["model"].str.contains(
            "shuffled|planted|no intercept"), "share_littoral"].max()),
        "noint_share_lc": noint["share_littoral"], "noint_shuffled_share_mean": float(np.mean(sh0)),
        "blood_share_stab2": neg_blood["share_littoral"], "shuffled_share_mean": float(np.mean(sh)),
        "shuffled_share_p975": float(np.percentile(sh, 97.5)),
        "planted_expected": float(planted_true), "planted_recovered": float(s_pl["STAB2"]),
    }
    # Blood-calibrated split (the step 2 model, CD8A = a*CD8B + b*KLRF1 fitted in blood, no intercept, applied to
    # spleen): the CD8B term, the KLRF1 term, and the excess, with a bootstrap over samples of both tissues.
    def calib(sp, bd):
        coef, *_ = np.linalg.lstsq(bd[["CD8B", "KLRF1"]].to_numpy(float), bd["CD8A"].to_numpy(float), rcond=None)
        tot = sp["CD8A"].sum()
        t_share = coef[0] * sp["CD8B"].sum() / tot
        nk_share = coef[1] * sp["KLRF1"].sum() / tot
        return t_share, nk_share, 1 - t_share - nk_share
    t_s, nk_s, ex_s = calib(spl, bl)
    bt = []
    for _ in range(N_BOOT):
        bt.append(calib(spl.iloc[rng.integers(0, len(spl), len(spl))], bl.iloc[rng.integers(0, len(bl), len(bl))]))
    bt = np.array(bt)
    out.update({"calib_share_cd8b_t": float(t_s), "calib_share_nk": float(nk_s), "calib_share_excess": float(ex_s),
                "calib_excess_over_t": float(ex_s / t_s),
                "calib_excess_over_t_ci_lo": float(np.percentile(bt[:, 2] / bt[:, 0], 2.5)),
                "calib_excess_over_t_ci_hi": float(np.percentile(bt[:, 2] / bt[:, 0], 97.5)),
                })
    rat = []
    for _ in range(N_BOOT):
        sb = shares(spl.iloc[rng.integers(0, len(spl), len(spl))], base)
        rat.append(sb["STAB2"] / sb["CD8B"])
    out["lc_over_t_ci_lo"], out["lc_over_t_ci_hi"] = (float(x) for x in np.percentile(rat, [2.5, 97.5]))
    write_json(RES / "gtex_share_numbers.json", out)
    print(tab.to_string())
    for kk, v in out.items():
        print(kk, v)


if __name__ == "__main__":
    main()
