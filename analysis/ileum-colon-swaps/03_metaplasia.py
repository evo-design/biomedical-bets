"""SATB2-low enterocyte metaplasia score in inflamed IBD colon (GSE193677) and treatment-naive UC rectum (GSE109142).

GSE193677: inflamed colon biopsies of IBD patients, one per patient (rectum > sigmoid > left > transverse > right >
caecum, then lowest biopsy number). Ranking by the raw mean log2 CPM of the 10 score genes; distribution shape
(Johnson-SU against a two-component Gaussian mixture, BIC) before and after removing biopsies with ileal identity;
correlations with SATB2, Paneth and pyloric scores and with a small-intestinal enterocyte score.
GSE109142: the same statistics in 206 UC rectal biopsies, on log2(TPM + 1) and, as a normalisation check, on TPM
rescaled to protein-coding genes only.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.mixture import GaussianMixture

from common import (COLON, COLON_PRIO, DISTAL, E109, HGNC, LCPM, PANETH, PYLORIC, RES, SAMPLES2, SCORE, SI12, rawmean,
                    write_tsv, zmean)

out = {}
idt = pd.read_csv(RES / "identity_all.tsv", sep="\t").set_index("biopsy")
lc = pd.read_parquet(LCPM)[idt.index]
cuts = json.load(open(RES / "identity.json"))["ruleA_cuts"]


def resid(y, X):
    X1 = np.column_stack([np.ones(len(y)), X])
    b, *_ = np.linalg.lstsq(X1, y, rcond=None)
    r = y - X1 @ b
    return r, 1 - np.sum(r ** 2) / np.sum((y - y.mean()) ** 2)


def bic_shape(v):
    """BIC of a Johnson-SU fit (4 parameters), a two-component Gaussian mixture (5) and a normal (2) on standardised v."""
    x = (v - v.mean()) / v.std()
    n = len(x)
    p = stats.johnsonsu.fit(x)
    bic_jsu = -2 * np.sum(stats.johnsonsu.logpdf(x, *p)) + 4 * np.log(n)
    g2 = GaussianMixture(2, n_init=5, random_state=0).fit(x.reshape(-1, 1))
    g1 = GaussianMixture(1, random_state=0).fit(x.reshape(-1, 1))
    b2, b1 = g2.bic(x.reshape(-1, 1)), g1.bic(x.reshape(-1, 1))
    return {"n": int(n), "JSU_minus_GMM2": float(bic_jsu - b2), "normal_minus_GMM2": float(b1 - b2),
            "skewness": float(stats.skew(x)), "jsu_params": [float(q) for q in p],
            "gmm2_weights": [float(w) for w in g2.weights_], "gmm2_means": [float(m) for m in g2.means_.ravel()],
            "gmm2_sds": [float(np.sqrt(s)) for s in g2.covariances_.ravel()]}


def analyse(E, label, keep_scores=False):
    sc, gs = zmean(E, SCORE)
    pcm, _ = zmean(E, PANETH)
    pgm, _ = zmean(E, PYLORIC)
    si, _ = zmean(E, SI12)
    X = np.column_stack([pcm.values, pgm.values])
    ry, r2 = resid(sc.values, X)
    rsi, _ = resid(si.values, X)
    o = {"n": int(E.shape[1]), "score_genes": len(gs),
         "r_score_paneth": float(stats.spearmanr(sc, pcm)[0]),
         "r_score_pyloric": float(stats.spearmanr(sc, pgm)[0]),
         "r_score_SATB2": float(stats.spearmanr(sc, E.loc["SATB2"])[0]),
         "p_score_SATB2": float(stats.spearmanr(sc, E.loc["SATB2"])[1]),
         "R2_paneth_pyloric": float(r2),
         "partial_r_score_SI_given_paneth_pyloric": float(stats.spearmanr(ry, rsi)[0]),
         "shape_score": bic_shape(sc.values), "shape_residual": bic_shape(ry)}
    out[label] = o
    if keep_scores:
        return pd.DataFrame({"score_z": sc.values, "residual": ry, "paneth": pcm.values, "pyloric": pgm.values,
                             "SATB2": E.loc["SATB2"].values}, index=E.columns)
    return None


# ---------------- GSE193677 ----------------
inf = idt[idt.region.isin(COLON) & (idt.typere == "I") & (idt.diseasebi == "IBD")].copy()
inf["prio"] = inf.region.map(COLON_PRIO)
inf["bnum"] = inf.index.str.extract(r"_Biopsy_(\d+)$")[0].astype(int).values
inf = inf.sort_values(["patient", "prio", "bnum"]).drop_duplicates("patient")
inf["raw_score"] = rawmean(lc[inf.index], SCORE).values
out["inflamed_dedup_n"] = int(len(inf))
out["inflamed_dedup_ileal_A"] = int(inf.ileal_A.sum())
out["inflamed_dedup_ileal_B"] = int(inf.ileal_B_log2cpm.sum())

rank = inf.sort_values("raw_score", ascending=False, kind="stable")
for k in [5, 10, 20]:
    out[f"top{k}_ileal_A"] = int(rank.head(k).ileal_A.sum())
    out[f"top{k}_core_patient"] = int(rank.head(k).core_patient.sum())
first_col = rank[~rank.ileal_A].iloc[0]
out["highest_colonic_rank"] = int(np.where(~rank.ileal_A.values)[0][0] + 1)
out["highest_colonic"] = {"biopsy": first_col.name, "gsm": first_col.gsm, "region": first_col.region,
                          "HOXA13": float(first_col.HOXA13), "FABP6": float(first_col.FABP6),
                          "SATB2": float(first_col.SATB2), "ileal_prog": float(first_col.ileal_prog),
                          "colonic_prog": float(first_col.colonic_prog)}
top = rank.head(20).reset_index()[["biopsy", "gsm", "patient", "region", "raw_score", "HOXA13", "FABP6", "SATB2",
                                   "ileal_prog", "colonic_prog", "ileal_A", "ileal_B_log2cpm", "identity",
                                   "core_patient"]]
top.insert(0, "rank", np.arange(1, len(top) + 1))
write_tsv(top, "top20_inflamed_colon.tsv")

# all samples with swaps, cleaned by the two-marker rule (main) and by the composite rule (sensitivity)
s_all = analyse(lc[inf.index], "gse193677_with_swaps", keep_scores=True)
clean = inf[~inf.ileal_A]
s_cln = analyse(lc[clean.index], "gse193677_cleaned", keep_scores=True)
clean_b = inf[~inf.ileal_B_log2cpm]
analyse(lc[clean_b.index], "gse193677_cleaned_composite")
cd = clean[clean.region.isin(DISTAL) & (clean.HOXA13 > cuts["HOXA13"])]
analyse(lc[cd.index], "gse193677_cleaned_distal")
s_cln = s_cln.join(clean[["region", "raw_score", "HOXA13", "FABP6", "colonic_prog", "ileal_prog"]])
write_tsv(s_cln.reset_index().rename(columns={"index": "biopsy"}), "scores_cleaned.tsv")
s_all = s_all.join(inf[["raw_score", "ileal_A", "core_patient", "HOXA13", "FABP6", "colonic_prog", "ileal_prog"]])
write_tsv(s_all.reset_index().rename(columns={"index": "biopsy"}), "scores_with_swaps.tsv")

# cleaned high scorers keep colonic identity: top 10 cleaned biopsies by raw score
tc = clean.sort_values("raw_score", ascending=False, kind="stable").head(10)
out["clean_top10_colonic_identity"] = int((tc.identity == "colonic").sum())
out["clean_top10_HOXA13_min"] = float(tc.HOXA13.min())
out["clean_top10_SATB2_median"] = float(tc.SATB2.median())
out["clean_all_SATB2_median"] = float(clean.SATB2.median())

# healthy-rectum benchmark for the cleaned distal inflamed set
hr = idt[(idt.region == "Rectum") & (idt.diseasebi == "Control") & ~idt.ileal_A]
hr_raw = rawmean(lc[hr.index], SCORE)
cd_raw = rawmean(lc[cd.index], SCORE)
out["healthy_rectum_n"] = int(len(hr))
out["cleaned_distal_n"] = int(len(cd))
out["cleaned_distal_above_healthy_rectum_max"] = int((cd_raw > hr_raw.max()).sum())
out["cleaned_distal_above_healthy_rectum_p99"] = int((cd_raw > np.percentile(hr_raw, 99)).sum())

# ---------------- GSE109142 ----------------
E = pd.read_parquet(E109)
m2 = pd.read_csv(SAMPLES2, sep="\t")
uc = m2.loc[m2.diagnosis.str.contains("Ulcerative", case=False), "gsm"].tolist()
ctl = m2.loc[m2.diagnosis.str.contains("Control", case=False), "gsm"].tolist()
out["gse109142_uc_n"], out["gse109142_control_n"] = len(uc), len(ctl)
L = np.log2(E + 1)
s109 = analyse(L[uc], "gse109142_log2tpm", keep_scores=True)
write_tsv(s109.reset_index().rename(columns={"index": "gsm"}), "scores_gse109142.tsv")
# normalisation check: TPM rescaled over protein-coding genes (HGNC locus group)
h = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "locus_group"], dtype=str)
pc = set(h.loc[h.locus_group == "protein-coding gene", "symbol"])
keep = [g for g in E.index if g in pc]
E2 = E.loc[keep]
E2 = E2.div(E2.sum(0), axis=1) * 1e6
out["gse109142_protein_coding_genes"] = len(keep)
analyse(np.log2(E2 + 1)[uc], "gse109142_protein_coding")
yu, yc = rawmean(L[uc], SCORE), rawmean(L[ctl], SCORE)
out["gse109142_uc_vs_control"] = {"uc_median": float(yu.median()), "control_median": float(yc.median()),
                                  "mw_p": float(stats.mannwhitneyu(yu, yc).pvalue),
                                  "uc_above_control_max": int((yu > yc.max()).sum())}

json.dump(out, open(RES / "metaplasia.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1))
