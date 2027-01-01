"""Step 3: GDAP2 in lysosome immunoprecipitates from mouse embryonic fibroblasts carrying wild-type VPS35 or the
Parkinson's disease mutation D620N (Pal et al. 2023, PRIDE PXD042502, DIA-NN protein-group matrix).

Enrichment = geometric mean intensity in lysosome IPs / geometric mean in mock IPs (6 + 6 per genotype). Proteins are
ranked by the lower of the two genotype enrichments among protein groups with positive intensity in all 24 IP and mock
runs. D620N/WT = ratio of geometric means (6 vs 6) in whole-cell lysates and in lysosome IPs.
Outputs: results/pal_lysoip.tsv (named proteins), results/pal_lysoip_all.tsv (every protein group), results/pal_summary.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, write_tsv  # noqa: E402

FOCUS = ["Gdap2", "Lamp1", "Lamp2", "Tmem192", "Ctsd", "Spg21", "Vps35", "Vps26a", "Vps29", "Tbc1d5", "Rab7"]

d = pd.read_csv(DL / "pal" / "20220110_MEFs_VPS35_D620N_LysoIP_OUTPUT.pg_matrix.tsv", sep="\t")
cols = [c for c in d.columns if c.endswith(".raw")]
short = {c: c.split("\\")[-1].replace("20211217_YL_MEFs_", "").replace(".raw", "") for c in cols}
d = d.rename(columns=short)
grp = {k: [s for s in short.values() if pat in s] for k, pat in
       [("IP_WT", "Lyso_IP_WT_"), ("IP_D620N", "Lyso_IP_D620N_"), ("Mock_WT", "MockIP_WT_"),
        ("Mock_D620N", "MockIP_D620N_"), ("WCL_WT", "WCL_IP_WT_"), ("WCL_D620N", "WCL_D620N_")]}
for k, v in grp.items():
    assert len(v) == 6, (k, v)
X = d[sum(grp.values(), [])].apply(pd.to_numeric, errors="coerce")
need = grp["IP_WT"] + grp["IP_D620N"] + grp["Mock_WT"] + grp["Mock_D620N"]
complete = (X[need] > 0).all(axis=1)


def geo(c):
    return np.exp(np.log(X[c]).mean(axis=1))


def arith(c):
    return X[c].mean(axis=1)


res = pd.DataFrame({"gene": d["Genes"], "protein_group": d["Protein.Group"], "complete_24": complete})
for nm, f in [("geo", geo), ("arith", arith)]:
    res[f"enrich_wt_{nm}"] = f(grp["IP_WT"]) / f(grp["Mock_WT"])
    res[f"enrich_d620n_{nm}"] = f(grp["IP_D620N"]) / f(grp["Mock_D620N"])
    res[f"enrich_min_{nm}"] = res[[f"enrich_wt_{nm}", f"enrich_d620n_{nm}"]].min(axis=1)
    res[f"rank_{nm}"] = np.nan
    res.loc[complete, f"rank_{nm}"] = res.loc[complete, f"enrich_min_{nm}"].rank(ascending=False, method="min")
res["wcl_d620n_vs_wt"] = geo(grp["WCL_D620N"]) / geo(grp["WCL_WT"])
res["ip_d620n_vs_wt"] = geo(grp["IP_D620N"]) / geo(grp["IP_WT"])
res["wcl_n"] = X[grp["WCL_WT"] + grp["WCL_D620N"]].notna().sum(axis=1)
foc = res[res.gene.isin(FOCUS)]
write_tsv(foc, "pal_lysoip.tsv")
write_tsv(res, "pal_lysoip_all.tsv")
r = d[d.Genes == "Gdap2"]
assert len(r) == 1
summ = dict(protein_groups=len(d), complete_24=int(complete.sum()))
for gt in ["WT", "D620N"]:
    ip = r[grp["IP_" + gt]].astype(float).to_numpy()
    mk = r[grp["Mock_" + gt]].astype(float).to_numpy()
    summ[f"gdap2_min_ip_over_max_mock_{gt}"] = float(np.nanmin(ip) / np.nanmax(mk))
write_tsv(pd.DataFrame([summ]), "pal_summary.tsv")
pd.set_option("display.width", 250)
print(summ)
print(foc.round(3).to_string(index=False))
