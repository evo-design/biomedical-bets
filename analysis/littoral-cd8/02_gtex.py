"""Step 2. GTEx v10 bulk RNA: is CD8A in excess of CD8B in spleen compared with whole blood, does the excess track a
littoral-cell marker (STAB2) or NK and gamma-delta T-cell markers, and how large is the excess?

Outputs (results/): gtex_samples.tsv, gtex_marker_correlations.tsv, gtex_models.tsv, gtex_numbers.json
"""
import gzip

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from scipy import stats

from common import DL, RES, write_json, write_tsv

GENES = {"CD8A": "ENSG00000153563", "CD8B": "ENSG00000172116", "CD8B2": "ENSG00000254126",
         "STAB2": "ENSG00000136011", "FHOD1": "ENSG00000135723", "VWF": "ENSG00000110799", "CDH5": "ENSG00000179776",
         "LYVE1": "ENSG00000133800", "NKG7": "ENSG00000105374", "KLRD1": "ENSG00000134539",
         "GNLY": "ENSG00000115523", "KLRF1": "ENSG00000150045", "TRDC": "ENSG00000211829", "CD3E": "ENSG00000198851",
         "CD5L": "ENSG00000073754", "PTPRC": "ENSG00000081237"}
MIN_CD8B = 0.1   # TPM; samples with less CD8B are left out of ratio statistics
N_BOOT = 1000
SEED = 20261224


def read_gct(path):
    ids = {v: k for k, v in GENES.items()}
    rows = {}
    with gzip.open(path, "rt") as fh:
        fh.readline(); fh.readline()
        header = fh.readline().rstrip("\n").split("\t")
        name_col = header.index("Name")
        first_sample = header.index("Description") + 1
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            gid = parts[name_col].split(".")[0]
            if gid in ids:
                rows[ids[gid]] = np.array(parts[first_sample:], dtype=float)
    missing = set(GENES) - set(rows)
    if missing:
        raise RuntimeError(f"genes missing from {path}: {sorted(missing)}")
    return pd.DataFrame(rows, index=header[first_sample:])


def lg(x):
    return np.log2(x + 0.1)


def main():
    sp = read_gct(DL / "gtex_v10/gene_tpm_v10_spleen.gct.gz")
    bl = read_gct(DL / "gtex_v10/gene_tpm_v10_whole_blood.gct.gz")
    sp["tissue"], bl["tissue"] = "spleen", "whole_blood"
    df = pd.concat([sp, bl]).rename_axis("sample").reset_index()
    df["ratio"] = df["CD8A"] / df["CD8B"]
    df["ratio_sum"] = df["CD8A"] / (df["CD8B"] + df["CD8B2"])
    df = df.sort_values(["tissue", "sample"]).reset_index(drop=True)
    write_tsv(df, RES / "gtex_samples.tsv")

    ok = df[df["CD8B"] > MIN_CD8B]
    s, b = ok[ok["tissue"] == "spleen"], ok[ok["tissue"] == "whole_blood"]
    mw = stats.mannwhitneyu(s["ratio"], b["ratio"], alternative="two-sided")
    mw2 = stats.mannwhitneyu(s["ratio_sum"], b["ratio_sum"], alternative="two-sided")
    # Most spleen donors also gave blood, so the two groups overlap: compare within donors (Wilcoxon signed-rank).
    donor = lambda x: x["sample"].str.split("-").str[:2].str.join("-")  # noqa: E731  GTEX-XXXX
    sd, bd = s.set_index(donor(s)), b.set_index(donor(b))
    if sd.index.duplicated().any() or bd.index.duplicated().any():
        raise RuntimeError("more than one sample per donor and tissue")
    both = sd.index.intersection(bd.index)
    wx = stats.wilcoxon(sd.loc[both, "ratio"], bd.loc[both, "ratio"])

    # Correlations of log2(CD8A/CD8B) with single markers, within spleen and within blood.
    cor = []
    for t, d in (("spleen", s), ("whole_blood", b)):
        lr = np.log2(d["ratio"])
        for g in ["STAB2", "FHOD1", "VWF", "CDH5", "LYVE1", "CD5L", "NKG7", "KLRF1", "GNLY", "KLRD1", "TRDC", "CD3E",
                  "PTPRC"]:
            r = stats.spearmanr(lr, lg(d[g]))
            cor.append({"tissue": t, "marker": g, "spearman_rho": r.statistic, "p": r.pvalue, "n": len(d)})
    cor = pd.DataFrame(cor)
    write_tsv(cor, RES / "gtex_marker_correlations.tsv")

    # Nested OLS: log2 CD8A on log2 CD8B, plus NK score, gamma-delta (TRDC), and littoral (STAB2) terms.
    models = []
    for t, d in (("spleen", s), ("whole_blood", b)):
        d = d.reset_index(drop=True)
        X = pd.DataFrame({"CD8B": lg(d["CD8B"]),
                          "NK": lg(d[["NKG7", "KLRF1", "GNLY", "KLRD1"]]).mean(axis=1),
                          "TRDC": lg(d["TRDC"]), "STAB2": lg(d["STAB2"])})
        X = (X - X.mean()) / X.std()
        y = lg(d["CD8A"])
        for terms in (["CD8B"], ["CD8B", "NK"], ["CD8B", "NK", "TRDC"], ["CD8B", "STAB2"],
                      ["CD8B", "NK", "TRDC", "STAB2"]):
            fit = OLS(y, add_constant(X[terms])).fit()
            row = {"tissue": t, "model": "+".join(terms), "n": len(d), "r2": fit.rsquared}
            for k in terms[1:]:
                row[f"beta_{k}"] = fit.params[k]
                row[f"p_{k}"] = fit.pvalues[k]
            models.append(row)
    models = pd.DataFrame(models)
    write_tsv(models, RES / "gtex_models.tsv")

    # Size of the excess. Calibrate CD8A expected from CD8beta+ T cells and NK cells in blood (linear TPM, no
    # intercept: CD8A = a*CD8B + b*KLRF1), apply to spleen, and take the unexplained share of splenic CD8A.
    def fit_ab(d, extra=()):
        X = d[["CD8B", "KLRF1", *extra]].to_numpy()
        coef, *_ = np.linalg.lstsq(X, d["CD8A"].to_numpy(), rcond=None)
        return coef

    def excess_share(spl, coef, extra=()):
        pred = spl[["CD8B", "KLRF1", *extra]].to_numpy() @ coef
        return 1 - pred.sum() / spl["CD8A"].sum()

    spl_all, bl_all = df[df["tissue"] == "spleen"], df[df["tissue"] == "whole_blood"]
    coef = fit_ab(bl_all)
    share = excess_share(spl_all, coef)
    coef3 = fit_ab(bl_all, ("TRDC",))
    share3 = excess_share(spl_all, coef3, ("TRDC",))
    # Bootstrap over donors (a resampled donor brings its spleen and blood samples, if any), since most spleen donors
    # also gave blood.
    rng = np.random.default_rng(SEED)
    don_s, don_b = donor(spl_all).to_numpy(), donor(bl_all).to_numpy()
    donors = np.array(sorted(set(don_s) | set(don_b)))
    idx_s = {d: np.flatnonzero(don_s == d) for d in donors}
    idx_b = {d: np.flatnonzero(don_b == d) for d in donors}
    boot = []
    for _ in range(N_BOOT):
        dd = donors[rng.integers(0, len(donors), len(donors))]
        ss = spl_all.iloc[np.concatenate([idx_s[d] for d in dd])]
        bb = bl_all.iloc[np.concatenate([idx_b[d] for d in dd])]
        boot.append(excess_share(ss, fit_ab(bb)))
    lo, hi = np.percentile(boot, [2.5, 97.5])
    # Simplest version: blood median ratio applied to each spleen sample.
    share_median = 1 - b["ratio"].median() / s["ratio"].median()
    # Sensitivity: CD8B + CD8B2 summed (multi-mapping between the two paralogues).
    bl2 = bl_all.assign(CD8B=bl_all["CD8B"] + bl_all["CD8B2"])
    sp2 = spl_all.assign(CD8B=spl_all["CD8B"] + spl_all["CD8B2"])
    share_sum = excess_share(sp2, fit_ab(bl2))

    def rho(t, g):
        r = cor[(cor["tissue"] == t) & (cor["marker"] == g)].iloc[0]
        return float(r["spearman_rho"]), float(r["p"])

    def r2(t, m):
        return float(models[(models["tissue"] == t) & (models["model"] == m)]["r2"].iloc[0])

    full = models[(models["tissue"] == "spleen") & (models["model"] == "CD8B+NK+TRDC+STAB2")].iloc[0]
    out = {
        "n_spleen": int(len(spl_all)), "n_blood": int(len(bl_all)),
        "n_spleen_ratio": int(len(s)), "n_blood_ratio": int(len(b)),
        "median_ratio_spleen": float(s["ratio"].median()), "median_ratio_blood": float(b["ratio"].median()),
        "fold_median_ratio": float(s["ratio"].median() / b["ratio"].median()),
        "mw_p": float(mw.pvalue), "n_donors_both": int(len(both)),
        "n_donors_both_spleen_higher": int((sd.loc[both, "ratio"] > bd.loc[both, "ratio"]).sum()),
        "wilcoxon_p_paired": float(wx.pvalue), "n_donors_boot": int(len(donors)),
        "median_ratio_sum_spleen": float(s["ratio_sum"].median()),
        "median_ratio_sum_blood": float(b["ratio_sum"].median()),
        "fold_median_ratio_sum": float(s["ratio_sum"].median() / b["ratio_sum"].median()), "mw_p_sum": float(mw2.pvalue),
        "median_CD8B_spleen": float(spl_all["CD8B"].median()), "median_CD8B2_spleen": float(spl_all["CD8B2"].median()),
        "rho_spleen_STAB2": rho("spleen", "STAB2")[0], "rho_spleen_VWF": rho("spleen", "VWF")[0],
        "rho_spleen_FHOD1": rho("spleen", "FHOD1")[0], "rho_spleen_NKG7": rho("spleen", "NKG7")[0],
        "rho_spleen_KLRF1": rho("spleen", "KLRF1")[0], "rho_spleen_TRDC": rho("spleen", "TRDC")[0],
        "rho_blood_STAB2": rho("whole_blood", "STAB2")[0], "rho_blood_KLRF1": rho("whole_blood", "KLRF1")[0],
        "r2_spleen_CD8B": r2("spleen", "CD8B"), "r2_spleen_CD8B_NK": r2("spleen", "CD8B+NK"),
        "r2_spleen_CD8B_NK_TRDC": r2("spleen", "CD8B+NK+TRDC"), "r2_spleen_CD8B_STAB2": r2("spleen", "CD8B+STAB2"),
        "r2_spleen_full": r2("spleen", "CD8B+NK+TRDC+STAB2"),
        "r2_blood_CD8B": r2("whole_blood", "CD8B"), "r2_blood_CD8B_NK": r2("whole_blood", "CD8B+NK"),
        "full_beta_STAB2": float(full["beta_STAB2"]), "full_p_STAB2": float(full["p_STAB2"]),
        "full_beta_NK": float(full["beta_NK"]), "full_p_NK": float(full["p_NK"]),
        "blood_coef_CD8B": float(coef[0]), "blood_coef_KLRF1": float(coef[1]),
        "excess_share_spleen": float(share), "excess_share_ci_lo": float(lo), "excess_share_ci_hi": float(hi),
        "excess_share_with_TRDC": float(share3), "excess_share_median_ratio": float(share_median),
        "excess_share_CD8B_plus_CD8B2": float(share_sum), "n_boot": N_BOOT,
    }
    write_json(RES / "gtex_numbers.json", out)
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
