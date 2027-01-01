"""Collect every number shown on the page into analysis/iapp-insulin-aging/numbers.json.

Reads the result tables written by 01_gtex.py, 02_islet_bulk.py, 04_humanislets.py, and 05_atlas_models.py.
Slopes are log2 units per decade of age; HumanIslets estimates are partial Spearman correlations unless labeled as
slopes. Values are kept to 6 significant digits; the page rounds them.
"""
import json
import re
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"


def r6(x):
    return None if pd.isna(x) else float(f"{float(x):.6g}")


def model_rows(df, keycols):
    out = {}
    for _, r in df.iterrows():
        key = "|".join(str(r[c]) for c in keycols)
        out[key] = {k: (int(r[k]) if k == "n" else r6(r[k])) for k in ["n", "beta", "se", "ci_lo", "ci_hi", "p"]}
    return out


g = pd.read_csv(RES / "gtex_models.tsv", sep="\t").rename(columns={"beta_per_decade": "beta"})
gd = pd.read_csv(RES / "gtex_donors.tsv", sep="\t")
gt = model_rows(g, ["model", "feature"])
ctl = g[(g.model == "base") & g.feature.isin(["PCSK1/INS", "G6PC2/INS", "SLC30A8/INS", "ABCC8/INS"])]
base = gt["base|IAPP/INS"]
bins = gd.groupby("age_bin").size()
gtex = dict(models=gt, n=int(len(gd)), n_bins=int(len(bins)), donors_per_bin={k: int(v) for k, v in bins.items()},
            youngest_bin_lower=int(bins.index.min()[:2]), oldest_bin_upper=int(bins.index.max()[-2:]),
            control_ratio_min=r6(ctl.beta.min()), control_ratio_max=r6(ctl.beta.max()),
            iapp_ins_pct_lower_per_decade=r6(100 * (1 - 2 ** base["beta"])),
            iapp_ins_pct_lower_over_50_years=r6(100 * (1 - 2 ** (5 * base["beta"]))),
            low_ins_tpm_cut=15, n_low_ins=int((gd.log2_INS < 4).sum()))

ib = pd.read_csv(RES / "islet_bulk_models.tsv", sep="\t")
bulk = model_rows(ib, ["dataset", "feature", "term", "subset"])
gs = pd.read_csv(RES / "gse152111_donors.tsv", sep="\t")
c152 = ib[(ib.dataset == "GSE152111") & ib.feature.isin(["PCSK1/INS", "G6PC2/INS", "SLC30A8/INS", "ABCC8/INS"])]
islet_bulk = dict(models=bulk, gse152111_age_min=r6(gs.age.min()), gse152111_age_max=r6(gs.age.max()),
                  gse152111_control_min=r6(c152.beta.min()), gse152111_control_max=r6(c152.beta.max()),
                  cohorts={r.dataset: {k: r6(r[k]) for k in ["n", "age_min", "age_max", "n_t2d"]}
                           for _, r in pd.read_csv(RES / "islet_bulk_cohorts.tsv", sep="\t").iterrows()})

at = pd.read_csv(RES / "atlas_models.tsv", sep="\t").rename(columns={"beta_per_decade": "beta"})
ad = pd.read_csv(RES / "atlas_donors_ratio.tsv", sep="\t")
pb = pd.read_csv(RES / "atlas_pseudobulk.tsv", sep="\t")
atlas = dict(models=model_rows(at, ["model", "feature"]), n=int(len(ad)), n_cells=int(pb.cells.sum()),
             n_donors_all=int(pb.donor_id.nunique()), age_min=r6(ad.age.min()),
             age_max=r6(ad.age.max()), n_center_unknown=int((ad.center_known == 0).sum()),
             control_ratio_min=r6(at[at.feature.str.endswith("_INS") & (at.model == "base") & (at.feature != "IAPP_INS")].beta.min()),
             control_ratio_max=r6(at[at.feature.str.endswith("_INS") & (at.model == "base") & (at.feature != "IAPP_INS")].beta.max()))


def hi_rows(path):
    out = {}
    for _, r in pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""]).iterrows():
        m = re.search(r"P=([0-9.e+-]+)", str(r.note))
        out[r.analysis] = dict(n=int(r.n), estimate=r6(r.estimate), lo=r6(r.lo), hi=r6(r.hi),
                               p=(r6(float(m.group(1))) if m else None))
    return out


hm = hi_rows(RES / "humanislets_main.tsv")
hf = hi_rows(RES / "humanislets_followup.tsv")
yr = pd.read_csv(RES / "humanislets_by_year.tsv", sep="\t", index_col=0)
inter = [hm["INTERACT rank age x 2019 (allRNA), coef"]["p"], hm["INTERACT log2 per decade age x 2019 (allRNA), coef"]["p"]]
ctl_r = [hm[f"CONTROL {g}/INS RNA vs age"]["estimate"] for g in ["PCSK1", "G6PC2", "SLC30A8", "ABCC8"]]
ctl_s = [hm[f"CONTROL SLOPE {g}/INS per decade"]["estimate"] for g in ["PCSK1", "G6PC2", "SLC30A8", "ABCC8"]]
humanislets = dict(main=hm, followup=hf, n_2019=int(yr.loc[2019.0, "n"]),
                   n_years=int((yr.n > 0).sum()), interaction_p_min=min(inter), interaction_p_max=max(inter),
                   control_partial_min=min(ctl_r), control_partial_max=max(ctl_r),
                   control_slope_min=min(ctl_s), control_slope_max=max(ctl_s))

numbers = dict(gtex=gtex, islet_bulk=islet_bulk, atlas=atlas, humanislets=humanislets)
json.dump(numbers, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: (v if k != "humanislets" else "...") for k, v in numbers.items()}, indent=1)[:3000])
