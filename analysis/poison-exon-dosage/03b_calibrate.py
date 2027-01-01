"""Step 03b. Calibrate the copy-number t statistics against the random-gene null and score the positive controls.

The Wald t of a quasi-binomial fit is not standard normal here (residual structure across lines), so thresholds come
from the empirical null of step 03: the same model fitted with the copy ratio of random genes on other chromosomes.
Empirical FDR at threshold c = (fraction of null t above c) x (junctions tested) / (observed junctions above c).
The responsive set is every NSE junction with t above the smallest c whose empirical FDR is at most 5%.

Positive controls are the 23 autoregulated splicing regulators fixed in common.SR_POS; a control passes if its best NSE
junction is in the responsive set. Base rates: all tested genes, and for each control the 5 nearest other genes by
(log10 median denominator of the best junction, number of tested junctions), standardized.

Fits flagged as not converged in step 03 are left out, and null fits are the converged ones.

Outputs: results/ccle_calibration.tsv (key, value), results/ccle_responsive.tsv, results/ccle_sr_controls.tsv
"""
import numpy as np
import pandas as pd

from common import RES, SR_POS, CLINGEN_HI


def emp_fdr(t, null, c):
    obs = int((t > c).sum())
    exp = float((null > c).mean() * len(t))
    return obs, exp, (exp / obs if obs else np.nan)


def threshold(t, null, level=0.05):
    for c in np.sort(t):
        obs, exp, f = emp_fdr(t, null, c)
        if obs and f <= level:
            return float(c)
    return np.inf


def main():
    R = pd.read_csv(RES / "ccle_glm.tsv", sep="\t")
    out = {}
    thr = {}
    for s_ in ["NSE", "CTRL"]:
        out[f"{s_}_not_converged"] = int(((R.set == s_) & ~R.converged).sum())
    R = R[R.converged].reset_index(drop=True)
    for s_ in ["NSE", "CTRL"]:
        x = R[R.set == s_]
        t = x.t.to_numpy()
        null = x[["null_t1", "null_t2", "null_t3"]].to_numpy().ravel()
        null = null[np.isfinite(null)]
        out[f"{s_}_null_fits"] = len(null)
        out[f"{s_}_null_robust_sd"] = float(1.4826 * np.median(np.abs(null - np.median(null))))
        out[f"{s_}_tested"] = len(x)
        out[f"{s_}_genes"] = x.gene.nunique()
        out[f"{s_}_null_sd"] = float(null.std())
        out[f"{s_}_frac_t_gt3"] = float((t > 3).mean())
        out[f"{s_}_null_frac_t_gt3"] = float((null > 3).mean())
        out[f"{s_}_frac_t_lt-3"] = float((t < -3).mean())
        out[f"{s_}_null_frac_t_lt-3"] = float((null < -3).mean())
        obs, exp, f = emp_fdr(t, null, 3.0)
        out[f"{s_}_t_gt3_obs"], out[f"{s_}_t_gt3_exp"], out[f"{s_}_t_gt3_fdr"] = obs, exp, f
        c = threshold(t, null)
        thr[s_] = c
        out[f"{s_}_fdr05_threshold"] = c
        out[f"{s_}_fdr05_n"] = int((t > c).sum())
        out[f"{s_}_fdr05_genes"] = int(x[x.t > c].gene.nunique())
    out["normal_frac_gt3"] = 0.0013498980316301
    nse = R[R.set == "NSE"].copy()
    resp = nse[nse.t > thr["NSE"]].sort_values("t", ascending=False)
    hi = pd.read_csv(CLINGEN_HI, sep="\t", header=None, skiprows=1, usecols=[3, 4], names=["gene", "score"])
    hi_genes = set(hi[hi.score.astype(str) == "3"].gene.astype(str))
    resp = resp.assign(clingen_hi=resp.gene.isin(hi_genes))
    resp.to_csv(RES / "ccle_responsive.tsv", sep="\t", index=False, float_format="%.6g")
    out["responsive_hi_genes"] = int(resp[resp.clingen_hi].gene.nunique())
    out["responsive_hi_gene_list"] = ",".join(sorted(resp[resp.clingen_hi].gene.unique()))
    # gene-level table: best junction per gene
    best = nse.sort_values("t", ascending=False).drop_duplicates("gene")
    nj = nse.groupby("gene").size().rename("n_junctions")
    best = best.merge(nj, left_on="gene", right_index=True)
    best["pass"] = best.t > thr["NSE"]
    ctrl_genes = [g for g in SR_POS if g in set(best.gene)]
    S = best[best.gene.isin(ctrl_genes)][["gene", "jid", "t", "beta", "n_lines", "pooled_share", "pass"]]
    S = S.sort_values("t", ascending=False).reset_index(drop=True)
    S.to_csv(RES / "ccle_sr_controls.tsv", sep="\t", index=False, float_format="%.6g")
    out["sr_controls_listed"] = len(SR_POS)
    out["sr_controls_testable"] = len(S)
    out["sr_controls_pass"] = int(S["pass"].sum())
    out["sr_controls_fail"] = ",".join(sorted(S[~S["pass"]].gene))
    out["sr_controls_untestable"] = ",".join(sorted(set(SR_POS) - set(S.gene)))
    others = best[~best.gene.isin(SR_POS)].copy()
    out["genes_tested"] = len(best)
    out["base_rate_all_genes"] = float(others["pass"].mean())
    feats = ["ld", "nj"]
    best["ld"] = np.log10(best.median_den.clip(1))
    best["nj"] = best.n_junctions
    z = (best[feats] - best[feats].mean()) / best[feats].std()
    zc = z[best.gene.isin(ctrl_genes).to_numpy()]
    zo = z[~best.gene.isin(SR_POS).to_numpy()]
    po = best.loc[zo.index, "pass"].to_numpy()
    matched = []
    for i in zc.index:
        d = np.sqrt(((zo.to_numpy() - zc.loc[i].to_numpy()) ** 2).sum(1))
        matched.extend(list(np.argsort(d, kind="stable")[:5]))
    out["base_rate_matched_n"] = len(matched)
    out["base_rate_matched_pass"] = int(po[matched].sum())
    out["base_rate_matched"] = float(po[matched].mean())
    son = nse[(nse.gene == "SON")].sort_values("t", ascending=False)
    out["son_exit_t"] = float(son[son.jid == "chr21:33572631-33573307:+"].t.iloc[0])
    out["son_exit_beta"] = float(son[son.jid == "chr21:33572631-33573307:+"].beta.iloc[0])
    out["son_exit_lines"] = int(son[son.jid == "chr21:33572631-33573307:+"].n_lines.iloc[0])
    out["son_rank_among_responsive"] = int(np.where(resp.jid.to_numpy() == "chr21:33572631-33573307:+")[0][0] + 1)
    K = pd.DataFrame({"key": list(out), "value": [out[k] for k in out]})
    K.to_csv(RES / "ccle_calibration.tsv", sep="\t", index=False)
    print(K.to_string(), flush=True)
    print(resp.head(30)[["jid", "gene", "t", "beta", "pooled_share", "clingen_hi"]].to_string())


if __name__ == "__main__":
    main()
