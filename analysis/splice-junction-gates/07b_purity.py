#!/usr/bin/env python3
"""Does the RAC1 neojunction come from cancer cells or from the stroma inside tumors? (alternative A2)

TCGA primary tumors (one per patient, 06_tcga_gtex.py) joined to the PanCanAtlas ABSOLUTE purity calls (Taylor et al.
2018; file TCGA_mastercalls.abs_tables_JSedit.fixed.txt, downloaded by fetch_data.sh) on the first 15 characters of
the barcode; only 'called' solutions. Brain and blood tumors (GBM, LGG, LAML, DLBC), which barely include exon 3b,
are left out. If stroma made the junction, its share would fall as purity rises.

Outputs: results/rac1_purity_bins.tsv (pooled share per purity bin, bootstrap 95% intervals), results/
rac1_purity_by_type.tsv (per tumor type with >= 60 matched tumors: pooled share in the top and bottom purity
tercile), results/numbers_purity.json."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sjg import OWN, INTER, RES, write_json

SEED = 20261224
LOW = ["GBM", "LGG", "LAML", "DLBC"]
t = pd.read_parquet(INTER / "tcga_RAC1_nj.parquet")
t = t[(t.kind == "tumour") & ~t.type.isin(LOW)].copy()
ab = pd.read_csv(OWN / "raw" / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
ab = ab[ab["call status"] == "called"].drop_duplicates("array")
t["array"] = t.barcode.str[:15]
d = t.merge(ab[["array", "purity"]], on="array", how="inner")
assert len(d) > 5000, len(d)
d["den"] = d.RAC1_nj + d.host_e5e6
d["den3b"] = d.host_e5e6


def pooled(x, num, den):
    return x[num].sum() / x[den].sum()


def boot(x, num, den, n=2000, seed=SEED):
    rng = np.random.default_rng(seed)
    a, b = x[num].to_numpy(float), x[den].to_numpy(float)
    i = rng.integers(0, len(a), size=(n, len(a)))
    v = a[i].sum(1) / b[i].sum(1)
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


BINS = [(0, 0.4, "<0.4"), (0.4, 0.7, "0.4-0.7"), (0.7, 1.01, ">=0.7")]
rows = []
for lo, hi, lab in BINS:
    x = d[(d.purity >= lo) & (d.purity < hi)]
    r = dict(bin=lab, n=len(x), n_pos=int((x.RAC1_nj >= 2).sum()), nj_share=pooled(x, "RAC1_nj", "den"),
             rac1b_index=pooled(x, "RAC1_e3_e3b", "den3b"))
    r["nj_share_lo"], r["nj_share_hi"] = boot(x, "RAC1_nj", "den")
    r["rac1b_lo"], r["rac1b_hi"] = boot(x, "RAC1_e3_e3b", "den3b")
    rows.append(r)
bins = pd.DataFrame(rows)
bins.to_csv(RES / "rac1_purity_bins.tsv", sep="\t", index=False, float_format="%.6g")

per = []
for ty, x in d.groupby("type"):
    if len(x) < 60:
        continue
    q1, q2 = x.purity.quantile([1 / 3, 2 / 3])
    lo_, hi_ = x[x.purity <= q1], x[x.purity >= q2]
    s_lo, s_hi = pooled(lo_, "RAC1_nj", "den"), pooled(hi_, "RAC1_nj", "den")
    b_lo, b_hi = pooled(lo_, "RAC1_e3_e3b", "den3b"), pooled(hi_, "RAC1_e3_e3b", "den3b")
    sh = x[x.host_e5e6 >= 20]
    rho = spearmanr(sh.purity, sh.RAC1_nj / sh.den).statistic if (sh.RAC1_nj > 0).sum() >= 10 else np.nan
    per.append(dict(type=ty, n=len(x), n_pos=int((x.RAC1_nj >= 2).sum()), nj_reads=int(x.RAC1_nj.sum()),
                    share_low_tercile=s_lo, share_high_tercile=s_hi,
                    high_over_low=s_hi / s_lo if s_lo > 0 else np.nan,
                    rac1b_low_tercile=b_lo, rac1b_high_tercile=b_hi, rac1b_high_over_low=b_hi / b_lo,
                    spearman_share_purity=rho))
per = pd.DataFrame(per).sort_values("type").reset_index(drop=True)
per.to_csv(RES / "rac1_purity_by_type.tsv", sep="\t", index=False, float_format="%.6g")
inf = per[(per.nj_reads >= 20) & per.high_over_low.notna()]

num = {"purity_n_tumours": int(len(d)), "purity_n_types": int(d.type.nunique())}
for _, r in bins.iterrows():
    k = {"<0.4": "low", "0.4-0.7": "mid", ">=0.7": "high"}[r.bin]
    for c in ("n", "n_pos", "nj_share", "nj_share_lo", "nj_share_hi", "rac1b_index"):
        num[f"purity_{k}_{c}"] = float(r[c]) if c not in ("n", "n_pos") else int(r[c])
num["purity_high_over_low_share"] = float(bins.nj_share.iloc[2] / bins.nj_share.iloc[0])
num["purity_types_informative"] = int(len(inf))
num["purity_types_high_gt_low"] = int((inf.high_over_low > 1).sum())
num["purity_median_high_over_low"] = float(inf.high_over_low.median())
num["purity_types_rac1b_high_gt_low"] = int((per.rac1b_high_over_low > 1).sum())
num["purity_types_rac1b_n"] = int(len(per))
write_json(RES / "numbers_purity.json", num)
print(bins.to_string())
print(per.to_string())
for k, v in num.items():
    print(k, v)
