"""K562 genome-wide Perturb-seq (Replogle et al. 2022, raw pseudobulk): HMGCR change in every perturbation, grouped by
whether the perturbation's guides seed the HMGCR promoter at the +107 site, elsewhere in the promoter region, or not
at all (seed scan from 03_seed_hmgcr.py).

Statistic: log2((mean UMIs + 0.001) / (mean over the non-targeting pseudobulks + 0.001)).
Outputs (results/): gwps_hmgcr.tsv (every perturbation), gwps_site_summary.tsv
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "tmsb10-guide-hmgcr" / "dl"
RES = A / "results"
B = ad.read_h5ad(DL / "gwps" / "K562_gwps_raw_bulk_01.h5ad")
X = np.asarray(B.X, dtype=np.float64)
genes = B.var["gene_name"].astype(str).values
obsn = B.obs_names.astype(str).values
ntc = np.array(["non-targeting" in o for o in obsn])
print(B.shape, "non-targeting pseudobulks", int(ntc.sum()), flush=True)
ref = X[ntc].mean(axis=0)
PANEL = ["HMGCR", "TMSB10", "HMGCS1", "LDLR", "INSIG1", "SQLE", "FDPS", "LSS", "MVD", "DHCR7", "IDI1", "MSMO1", "FDFT1",
         "ACAT2", "SC5D", "CSDE1", "TLK1"]
STEROL = ["HMGCS1", "INSIG1", "SQLE", "FDPS", "LSS", "MVD", "DHCR7", "IDI1", "MSMO1", "FDFT1", "ACAT2", "SC5D"]
gi = {g: int(np.where(genes == g)[0][0]) for g in PANEL if (genes == g).any()}
print("panel genes absent:", [g for g in PANEL if g not in gi], flush=True)
L = pd.DataFrame({g: np.log2((X[:, i] + 1e-3) / (ref[i] + 1e-3)) for g, i in gi.items()}, index=obsn)
L = L[~ntc].copy()
L["target"] = [o.split("_")[1] for o in L.index]
L["sterol_median"] = L[[g for g in STEROL if g in L]].median(axis=1)
L["HMGCR_pct"] = L.HMGCR.rank(pct=True, method="average")
for g in ["CSDE1", "TLK1"]:
    L[f"{g}_pct"] = L[g].rank(pct=True, method="average")
L["HMGCR_rank_all"] = L.HMGCR.rank(method="min").astype(int)
notself = L.target != "HMGCR"
L["HMGCR_rank_nonself"] = np.nan
L.loc[notself, "HMGCR_rank_nonself"] = L.loc[notself, "HMGCR"].rank(method="min")

hits = pd.read_csv(RES / "seed_hmgcr_k562gw_pairs.tsv", sep="\t")
best = (hits.sort_values(["seed_len", "mm_20"], ascending=[False, True]).groupby("pair")
        .apply(lambda g: ";".join(f"{r.guide}:{r.seed_len}nt/{r.mm_20}mm/{r.PAM}/{r.rel:+d}" for r in g.itertuples()),
               include_groups=False))
same = set(hits[hits.same_site].pair)
L["seed_sites"] = [best.get(p, "") for p in L.index]
L["group"] = np.where(L.index.isin(same), "same site", np.where(L.index.isin(best.index), "elsewhere", "none"))
L.index.name = "perturbation"
L = L.sort_values("HMGCR")
L.to_csv(RES / "gwps_hmgcr.tsv", sep="\t", float_format="%.6g")

thr = float(L.HMGCR.quantile(0.01))
rows = [dict(key="n_perturbations", value=int(len(L))), dict(key="n_nonself", value=int(notself.sum())),
        dict(key="n_ntc", value=int(ntc.sum())), dict(key="pct1_threshold", value=thr)]
for grp in ["same site", "elsewhere", "none"]:
    s = L[(L.group == grp) & notself]
    rows += [dict(key=f"{grp}_n", value=int(len(s))), dict(key=f"{grp}_below_pct1", value=int((s.HMGCR_pct <= 0.01).sum()))]
ss = L[(L.group == "same site") & notself]
el = L[(L.group == "elsewhere") & notself]
k, n = int((ss.HMGCR_pct <= 0.01).sum()), len(ss)
rows.append(dict(key="same_site_binom_p_vs_1pct", value=float(stats.binomtest(k, n, 0.01, alternative="greater").pvalue)))
ke, ne = int((el.HMGCR_pct <= 0.01).sum()), len(el)
rows.append(dict(key="same_vs_elsewhere_fisher_p", value=float(stats.fisher_exact([[k, n - k], [ke, ne - ke]], alternative="greater")[1])))
for t in ["TMSB10", "TLK1", "AAR2", "TMEM129", "KIAA2013", "HMGCR"]:
    r = L[L.target == t]
    for p, rr in r.iterrows():
        for col in ["HMGCR", "HMGCR_pct", "HMGCR_rank_nonself", "TMSB10", "HMGCS1", "INSIG1", "sterol_median", "CSDE1", "CSDE1_pct", "TLK1", "TLK1_pct"]:
            if col in rr and pd.notna(rr[col]):
                rows.append(dict(key=f"{t}:{col}", value=float(rr[col])))
S = pd.DataFrame(rows)
S.to_csv(RES / "gwps_site_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 220)
print(S.to_string())
print(L[L.group != "none"][["target", "HMGCR", "HMGCR_pct", "HMGCR_rank_nonself", "group", "seed_sites"]].to_string())
