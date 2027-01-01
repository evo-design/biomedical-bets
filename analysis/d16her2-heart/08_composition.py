#!/usr/bin/env python3
"""Does cell composition explain the heart share? Within GTEx heart, correlate each sample's d16HER2 share with
cell-type marker expression (Toil TPM), and compare samples with the least and most fibroblast signal.

Cell-type scores are the mean log2(TPM + 1) of the markers in common.MARKERS. Samples need >= 50 informative reads
(to limit binomial noise in the share). Purified and cultured cell types are summarised in 03_shares.py.
Outputs: results/composition.tsv, results/n08.json
"""
import json
from scipy import stats
from common import *

rng = np.random.default_rng(SEED)
A = pd.read_csv(RES / "abundance_samples.tsv.gz", sep="\t", low_memory=False)
rows, N = [], {}
for lab in ["Heart - Atrial Appendage", "Heart - Left Ventricle", "Artery - Aorta"]:
    d = A[(A.group == lab) & (A.inf >= 50)].copy()
    for ct, genes in MARKERS.items():
        d[ct] = np.log2(d[[f"tpm_{g}" for g in genes]] + 1).mean(axis=1)
    for ct in MARKERS:
        r = stats.spearmanr(d.share, d[ct])
        rows.append({"tissue": lab, "cell_type": ct, "n": int(len(d)), "rho": float(r.statistic), "p": float(r.pvalue)})
    q = d.fibroblast.quantile([0.25, 0.75])
    lo, hi = d[d.fibroblast <= q.iloc[0]].share, d[d.fibroblast >= q.iloc[1]].share
    c = d.cardiomyocyte.quantile([0.25, 0.75])
    clo, chi = d[d.cardiomyocyte <= c.iloc[0]].share, d[d.cardiomyocyte >= c.iloc[1]].share
    N[lab] = {"n": int(len(d)), "median_share_low_fibroblast_q": float(lo.median()),
              "median_share_high_fibroblast_q": float(hi.median()),
              "median_share_low_cardiomyocyte_q": float(clo.median()),
              "median_share_high_cardiomyocyte_q": float(chi.median()),
              "n_quartile": int(len(lo))}
C = pd.DataFrame(rows)
C.to_csv(RES / "composition.tsv", sep="\t", index=False, float_format="%.6g")
N["correlations"] = C.to_dict("records")
json.dump(N, open(RES / "n08.json", "w"), indent=1, sort_keys=True, default=float)
print(C.to_string())
print(json.dumps({k: v for k, v in N.items() if k != "correlations"}, indent=1))
