#!/usr/bin/env python3
"""Y-null cells in normal oesophageal epithelium of two men (CELLxGENE b07fb54c, Madissoon et al. 2019).

Reads DATA/y-loss-normal-tissue/cells/cells_oesophagus.tsv.gz (01_extract.py) and writes
  results/oes_estimates.tsv      pooled Y-null fraction under each stratification scheme and estimator
  results/oes_per_donor.tsv      per donor, donor-level null and state-matched null (exact null)
  results/oes_seeds.tsv          donor-level null with one binomial thinning draw, 20 seeds
  results/oes_depth.tsv          zero-Y rate and dropout null in bins of expected Y UMIs
  results/oes_per_sample.tsv     per donor and cold-storage time point
  results/oes_strata.tsv         per-stratum Y/X ratios and rates
  results/oes_spikein.tsv        positive control: female cells planted at known fractions
  results/oes_deep_calls.tsv     cells sequenced deeply enough for single-cell calls: counts by donor, state, sample
  results/oes_deep_ycounts.tsv   Y UMI counts of the deep cells against both dropout nulls
  results/numbers_oes.json       values quoted in the text
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402
from ynull import ACT_GENES, estimate, load, wilson, zero_table  # noqa: E402

R = HERE / "results"
R.mkdir(exist_ok=True)
CELLS = DATA / "y-loss-normal-tissue" / "cells" / "cells_oesophagus.tsv.gz"
EPI = ["epithelial cell", "stratified epithelial cell", "epithelial cell of stratum germinativum of esophagus",
       "mucus secreting cell"]
# author cell states, merged into the squamous differentiation series used in the figures
STATE = {"Epi_basal": "basal", "Epi_dividing": "dividing", "Epi_suprabasal": "suprabasal",
         "Epi_stratified": "stratified", "Epi_upper": "upper", "Glands_duct": "glands", "Glands_mucous": "glands"}
SEED_MAIN = 20261224

df = load(CELLS)
n_total = len(df)
df = df[df.cell_type.isin(EPI)].copy()
df["state"] = df.author_cell_type.map(STATE)
if df.state.isna().any():
    raise RuntimeError(f"unmapped author cell types: {sorted(df.author_cell_type[df.state.isna()].unique())}")
df["actlab"] = np.where(df.act, "act+", "act-")
male = df[df.sex == "male"].copy()
female = df[df.sex == "female"].copy()
num = {"n_cells_total": n_total, "n_samples_male": int(df[df.sex == "male"]["sample"].nunique()),
       "n_male_donors": int(male.donor_id.nunique()), "n_female_donors": int(female.donor_id.nunique()),
       "n_male_epi_cells": int(len(male)), "n_female_epi_cells": int(len(female)),
       "male_donors": sorted(male.donor_id.unique().tolist()),
       "male_stage": sorted(male.development_stage.unique().tolist())}
print(num, flush=True)

SCHEMES = {  # name: (keys, minimum cells per stratum)
    "donor": (["donor_id"], 1),                                   # donor-level null
    "donor_celltype": (["donor_id", "cell_type"], 100),           # CELLxGENE label
    "donor_state": (["donor_id", "state"], 100),                  # author cell state (finer)
    "donor_act": (["donor_id", "actlab"], 100),                   # activator status
    "donor_celltype_act": (["donor_id", "cell_type", "actlab"], 100),
    "donor_state_act": (["donor_id", "state", "actlab"], 100),
    "donor_sample": (["donor_id", "sample"], 100),                # cold-storage time point
}
rows, strata, tables = [], [], {}
for s, (keys, mc) in SCHEMES.items():
    t = zero_table(male, keys, min_cells=mc, rng=np.random.default_rng(SEED_MAIN))
    tables[s] = t
    for subset, tt in (("all", t), ("act+", t[male.loc[t.index, "act"].values])):
        for null in ("p0", "zt"):
            e = estimate(tt, null=null, seed=7)
            rows.append({"scheme": s, "subset": subset, "null": "exact" if null == "p0" else "thinned", **e})
    for st, g in t.groupby("stratum", sort=True):
        strata.append({"scheme": s, "stratum": st, "n_inf": len(g), "lam_y": g.lam_y.iloc[0], "lam_x": g.lam_x.iloc[0],
                       "r": g.r.iloc[0], "zY": g.zy.mean(), "z_null": g.p0.mean(),
                       "f": max(0.0, (g.zy.mean() - g.p0.mean()) / (1 - g.p0.mean()))})
E = pd.DataFrame(rows)
E.to_csv(R / "oes_estimates.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(strata).to_csv(R / "oes_strata.tsv", sep="\t", index=False, float_format="%.6g")
print(E.to_string(), flush=True)


def get(scheme, subset="all", null="exact"):
    r = E[(E.scheme == scheme) & (E.subset == subset) & (E.null == null)].iloc[0]
    return {k: (int(r[k]) if k == "n_inf" else float(r[k])) for k in ("n_inf", "zY", "z_null", "f", "lo", "hi")}


est = {f"{s}|{sub}|{n}": get(s, sub, n) for s in SCHEMES for sub in ("all", "act+") for n in ("exact", "thinned")}
num["estimates"] = est

# ---------------- per donor: donor-level null and the state-matched null
pdr = []
for s in ("donor", "donor_state"):
    t = tables[s]
    don = male.loc[t.index, "donor_id"].values
    for d in sorted(male.donor_id.unique()):
        td_ = t[don == d]
        for null in ("p0", "zt"):
            pdr.append({"scheme": s, "donor": d, "null": "exact" if null == "p0" else "thinned",
                        **estimate(td_, null=null, seed=7)})
PD = pd.DataFrame(pdr)
PD.to_csv(R / "oes_per_donor.tsv", sep="\t", index=False, float_format="%.6g")
num["per_donor"] = {f"{r['scheme']}|{r['donor']}|{r['null']}": {k: float(r[k]) for k in ("n_inf", "f", "lo", "hi")}
                    for r in PD.to_dict("records")}
num["r_by_donor"] = {d: float(tables["donor"][tables["donor"].stratum == d].r.iloc[0])
                     for d in sorted(male.donor_id.unique())}

# ---------------- seed spread of the original thinning scheme
sd = []
for seed in range(1, 21):
    t = zero_table(male, ["donor_id"], rng=np.random.default_rng(seed))
    e = estimate(t, null="zt", seed=7)
    sd.append({"seed": seed, **e})
SD = pd.DataFrame(sd)
SD.to_csv(R / "oes_seeds.tsv", sep="\t", index=False, float_format="%.6g")
num["seeds"] = {"n": len(SD), "f_min": float(SD.f.min()), "f_max": float(SD.f.max()),
                "f_median": float(SD.f.median()), "lo_min": float(SD.lo.min()), "lo_max": float(SD.lo.max()),
                "n_lo_above_1pct": int((SD.lo > 0.01).sum())}

# ---------------- female calibration: female cells scored against male Y levels
lam_m = male.y.sum() / male.N.sum()
tf = zero_table(female, ["donor_id"], lam_y=lambda k: lam_m)
ef = estimate(tf, seed=7)
num["female"] = {"n_inf": ef["n_inf"], "f": ef["f"], "zY": ef["zY"]}

# ---------------- depth curve: bins of expected Y UMIs (lambda_Y x depth), two ways of matching the null
BINS = [1, 2, 3, 5, 7, 10, np.inf]
BLAB = ["1-2", "2-3", "3-5", "5-7", "7-10", "10+"]
dep = []
for s, keys in (("donor", ["donor_id"]), ("donor_state", ["donor_id", "state"])):
    td = zero_table(male, keys, min_cells=SCHEMES[s][1], min_exp=1)
    td["bin"] = pd.cut(td.expY, BINS, right=False, labels=BLAB)
    td["donor"] = male.loc[td.index, "donor_id"].values
    for who, tw in [("pooled", td)] + [(d, td[td.donor == d]) for d in sorted(td.donor.unique())]:
        for b, g in tw.groupby("bin", observed=True, sort=True):
            k = int(g.zy.sum())
            lo, hi = wilson(k, len(g))
            e = estimate(g, seed=7)
            dep.append({"scheme": s, "donor": who, "bin": b, "n": len(g), "n_zero": k, "zY": k / len(g), "zY_lo": lo,
                        "zY_hi": hi, "z_null": float(g.p0.mean()), "expected_zero": float(g.p0.sum()),
                        "excess": k / len(g) - float(g.p0.mean()), "f": e["f"], "f_lo": e["lo"], "f_hi": e["hi"],
                        "median_expY": float(g.expY.median())})
DEP = pd.DataFrame(dep)
DEP.to_csv(R / "oes_depth.tsv", sep="\t", index=False, float_format="%.6g")
print(DEP.to_string(), flush=True)
num["depth"] = {f"{r['scheme']}|{r['donor']}|{r['bin']}": {k: (int(r[k]) if k in ("n", "n_zero") else float(r[k]))
                                              for k in ("n", "n_zero", "zY", "zY_lo", "zY_hi", "z_null",
                                                        "expected_zero", "excess", "f", "f_lo", "f_hi")}
                for r in DEP.to_dict("records")}

# ---------------- deeply sequenced cells: single-cell calls where dropout is negligible (state-matched null)
DEEP = 10
td = zero_table(male, ["donor_id", "state"], min_cells=SCHEMES["donor_state"][1], min_exp=DEEP)
deep = td.join(male[["donor_id", "state", "sample", "Time", "act", "XIST", "N", "x", "y"] + ACT_GENES])
k = int(deep.zy.sum())
lo, hi = wilson(k, len(deep))
# probability of each Y count under the dropout null (binomial thinning of the cell's own X-homolog count)
from scipy.stats import binom, nbinom  # noqa: E402
ymax = 40
pmf = np.array([binom.pmf(np.arange(ymax + 1), xi, ri) for xi, ri in zip(deep.x.values, deep.r.values)])
# the same under the stricter negative binomial null: Y | x is negative binomial with size x + 1 and p = 1 / (1 + r)
pmfi = np.array([nbinom.pmf(np.arange(ymax + 1), xi + 1, 1.0 / (1.0 + ri))
                 for xi, ri in zip(deep.x.values, deep.r.values)])
hist = pd.DataFrame({"y": np.arange(ymax + 1),
                     "observed": [int((deep.y == v).sum()) for v in range(ymax)] + [int((deep.y >= ymax).sum())],
                     "expected_null": list(pmf[:, :ymax].sum(axis=0)) + [float(len(deep) - pmf[:, :ymax].sum())],
                     "expected_indep": list(pmfi[:, :ymax].sum(axis=0)) + [float(len(deep) - pmfi[:, :ymax].sum())]})
hist.to_csv(R / "oes_deep_ycounts.tsv", sep="\t", index=False, float_format="%.6g")
deep_out = deep[["donor_id", "state", "sample", "Time", "N", "x", "y", "expY", "r", "p0", "XIST", "act"]].copy()
deep_out["cell"] = deep_out.index.astype(int)
deep_out.sort_values("cell").to_csv(R / "oes_deep_cells.tsv", sep="\t", index=False, float_format="%.6g")
y1_exp = float(hist.expected_null.iloc[1])
num["deep"] = {"min_expected_Y": DEEP, "n": int(len(deep)), "n_zero": k, "zY": k / len(deep), "zY_lo": lo,
               "zY_hi": hi, "expected_zero": float(deep.p0.sum()), "z_null": float(deep.p0.mean()),
               "fold_over_null": float(k / deep.p0.sum()), "n_one": int((deep.y == 1).sum()),
               "expected_one": y1_exp, "n_le1": int((deep.y <= 1).sum()),
               "le1_frac": float((deep.y <= 1).mean()), "median_expY": float(deep.expY.median()),
               "n_samples_with_zero": int(deep[deep.zy]["sample"].nunique()),
               "n_donors_with_zero": int(deep[deep.zy].donor_id.nunique())}
num["deep"]["le1_lo"], num["deep"]["le1_hi"] = wilson(num["deep"]["n_le1"], len(deep))
# spread of Y counts in deep cells: observed, and predicted by each null (mixture over cells)
_m_b = deep.x.values * deep.r.values
_v_b = _m_b * (1 - deep.r.values)
_m_i = (deep.x.values + 1.0) * deep.r.values
_v_i = _m_i * (1 + deep.r.values)
num["deep"].update({
    "y_mean": float(deep.y.mean()), "y_var": float(deep.y.var(ddof=0)),
    "y_var_null": float(_v_b.mean() + (_m_b ** 2).mean() - _m_b.mean() ** 2),
    "y_var_indep": float(_v_i.mean() + (_m_i ** 2).mean() - _m_i.mean() ** 2),
    "expected_zero_indep": float(deep.p0i.sum()), "fold_over_indep": float(k / deep.p0i.sum()),
    "expected_one_indep": float(hist.expected_indep.iloc[1]),
    "n_ge22": int((deep.y >= 22).sum()), "expected_ge22_null": float(len(deep) - pmf[:, :22].sum()),
    "expected_ge22_indep": float(len(deep) - pmfi[:, :22].sum())})
# the state-matched estimate under the stricter negative binomial null, pooled and per donor
_t = tables["donor_state"]
_don = male.loc[_t.index, "donor_id"].values
num["indep_null"] = {"pooled": estimate(_t, null="p0i", seed=7)}
for d in sorted(male.donor_id.unique()):
    num["indep_null"][d] = estimate(_t[_don == d], null="p0i", seed=7)
dc = []
for col in ("donor_id", "state", "sample", "act"):
    for v, g in deep.groupby(col, sort=True):
        dc.append({"by": col, "value": str(v), "n": len(g), "n_zero": int(g.zy.sum()),
                   "expected_zero": float(g.p0.sum()), "zY": float(g.zy.mean())})
DC = pd.DataFrame(dc)
DC.to_csv(R / "oes_deep_calls.tsv", sep="\t", index=False, float_format="%.6g")
print(DC.to_string(), flush=True)
num["deep_by"] = {f"{r['by']}|{r['value']}": {"n": int(r["n"]), "n_zero": int(r["n_zero"]),
                                             "expected_zero": float(r["expected_zero"])}
                  for r in DC.to_dict("records")}
# XIST: Y-silent male cells (all informative cells and deep cells) against Y-positive male cells and female cells
ti = tables["donor_state"].join(male[["XIST"]])
fem_inf = zero_table(female, ["donor_id", "state"], min_cells=100,
                     lam_y=lambda key: male[male.state == key[1]].y.sum() / male[male.state == key[1]].N.sum())
fem_inf = fem_inf.join(female[["XIST"]])
num["xist"] = {
    "deep_yzero_n": k, "deep_yzero_xist_pos": int((deep[deep.zy].XIST > 0).sum()),
    "inf_yzero_n": int(ti.zy.sum()), "inf_yzero_xist_pos": int((ti[ti.zy].XIST > 0).sum()),
    "inf_ypos_n": int((~ti.zy).sum()), "inf_ypos_xist_pos": int((ti[~ti.zy].XIST > 0).sum()),
    "female_n": int(len(fem_inf)), "female_xist_pos": int((fem_inf.XIST > 0).sum()),
}
xs = num["xist"]
xs["inf_yzero_xist_frac"] = xs["inf_yzero_xist_pos"] / xs["inf_yzero_n"]
xs["inf_ypos_xist_frac"] = xs["inf_ypos_xist_pos"] / xs["inf_ypos_n"]
xs["female_xist_frac"] = xs["female_xist_pos"] / xs["female_n"]
# activator expression by cell state (share of cells with >= 1 UMI of CEACAM5 or MSLN)
st = male.groupby("state", sort=True).agg(n=("act", "size"), act=("act", "mean"),
                                           ceacam5=("CEACAM5", lambda v: float((v > 0).mean())),
                                           msln=("MSLN", lambda v: float((v > 0).mean())),
                                           lam_y=("y", "sum"), umis=("N", "sum"))
st["lam_y"] = st.lam_y / st.umis
st = st.drop(columns="umis").reset_index()
st.to_csv(R / "oes_states.tsv", sep="\t", index=False, float_format="%.6g")
print(st.to_string(), flush=True)
num["states"] = {r["state"]: {"n": int(r["n"]), "act": float(r["act"]), "ceacam5": float(r["ceacam5"]),
                              "msln": float(r["msln"]), "lam_y": float(r["lam_y"])} for r in st.to_dict("records")}

# ---------------- positive control: plant female cells (truly Y-null) into the male pool
spk = []
for s in ("donor", "donor_state"):
    keys, mc = SCHEMES[s]
    base = estimate(tables[s], seed=7)
    spk.append({"scheme": s, "target": 0.0, "planted_frac": 0.0, "n_planted": 0, **base})
    rng = np.random.default_rng(99)
    for frac in (0.005, 0.01, 0.02):
        # female cells that would be informative under the male Y level of their stratum, relabelled as male donors
        parts, n_plant = [male], int(round(frac * base["n_inf"] / (1 - frac)))
        cand = []
        for key, g in male.groupby(keys, sort=True):
            if len(g) < mc:
                continue
            ly = g.y.sum() / g.N.sum()
            key = key if isinstance(key, tuple) else (key,)
            fm = female
            for c, v in zip(keys[1:], key[1:]):
                fm = fm[fm[c] == v]
            fm = fm[ly * fm.N >= 5].copy()
            fm["donor_id"] = key[0]
            cand.append(fm)
        cand = pd.concat(cand)
        # a female cell can qualify for several strata (one per male donor); keep it once, in a random one of them,
        # so that no female cell is planted twice
        order = rng.permutation(len(cand))
        cand = cand.iloc[np.sort(order[~pd.Index(cand.index[order]).duplicated(keep="first")])]
        pick = cand.iloc[np.sort(rng.choice(len(cand), n_plant, replace=False))].copy()
        pick.index = [f"plant_{i}" for i in range(len(pick))]
        mix = pd.concat([male, pick])
        t = zero_table(mix, keys, min_cells=mc)
        e = estimate(t, seed=7)
        n_pl = int(t.index.astype(str).str.startswith("plant_").sum())
        spk.append({"scheme": s, "target": frac, "planted_frac": n_pl / e["n_inf"], "n_planted": n_pl, **e})
SPK = pd.DataFrame(spk)
SPK["recovered"] = SPK.f - SPK.groupby("scheme").f.transform("first")
SPK.to_csv(R / "oes_spikein.tsv", sep="\t", index=False, float_format="%.6g")
print(SPK.to_string(), flush=True)
num["spikein"] = {f"{r['scheme']}|{r['target']}": {"planted_frac": float(r["planted_frac"]),
                                                   "n_planted": int(r["n_planted"]), "f": float(r["f"]),
                                                   "recovered": float(r["recovered"])}
                  for r in SPK.to_dict("records")}

# ---------------- per sample (cold-storage time point), state-matched null within donor x sample
tsm = zero_table(male, ["donor_id", "sample", "state"], min_cells=100)
tsm = tsm.join(male[["donor_id", "sample", "Time"]])
ps = []
for (d, smp), g in tsm.groupby(["donor_id", "sample"], sort=True):
    ps.append({"donor": d, "sample": smp, "time": g.Time.iloc[0], **estimate(g, seed=7)})
PS = pd.DataFrame(ps)
PS["hours"] = PS.time.str.rstrip("h").astype(int)
PS = PS.sort_values(["donor", "hours"]).reset_index(drop=True)
PS.to_csv(R / "oes_per_sample.tsv", sep="\t", index=False, float_format="%.6g")
print(PS.to_string(), flush=True)
num["per_sample"] = {f"{r['donor']}|{r['time']}": {k: float(r[k]) for k in ("n_inf", "f", "lo", "hi")}
                     for r in PS.to_dict("records")}
num["per_sample_f_range"] = [float(PS.f.min()), float(PS.f.max())]
num["per_sample_n_lo_above_zero"] = int((PS.lo > 0).sum())
num["n_samples"] = int(len(PS))

json.dump(num, open(R / "numbers_oes.json", "w"), indent=1, sort_keys=True)
print("wrote", R / "numbers_oes.json")
