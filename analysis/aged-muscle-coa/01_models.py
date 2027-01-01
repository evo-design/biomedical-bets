"""Age models for pantothenate, coenzyme A, and their ratio in the 12 organs of ST003188.

For each organ, adult mice only (3, 18, 21, and 24 months; 14 per age, 7 of each sex):
  - log2 pantothenate, log2 CoA, and log2(pantothenate / CoA) regressed on age in months plus sex (OLS), on raw
    intensities and after subtracting each sample's median log2 intensity (median-normalized);
  - the ratio change from 3 to 24 months (difference of group means) and sex-stratified slopes;
  - where CoA's median-normalized age t ranks among all metabolites detected in at least 80% of adult samples
    (unresolved isobars deposited as rows with identical values count once);
  - a within-batch order check on all 70 mice (y ~ sex-by-age cell + sample number) and the age t of the ratio after
    removing that linear trend, with the trend's uncertainty carried into the test (common.drift_adjusted_age_fit);
  - energy-charge metabolites in muscle, pancreas, and kidney.
Writes tables to results/.
"""
import numpy as np
import pandas as pd

from common import (ADULT_MIN_AGE, COA, ORGAN_ORDER, PANTO, RES, age_fit, drift_adjusted_age_fit, drift_fit,
                    median_normalized, parse_mwtab)

RES.mkdir(parents=True, exist_ok=True)
meta, L = parse_mwtab()
LM = median_normalized(L)
# Unresolved isobars (for example ATP and dGTP) are deposited as separate rows with identical values in every sample.
# For the metabolite ranks each such group counts once, under its alphabetically first name.
_key = L.round(9).fillna(-1e9).apply(lambda r: tuple(r), axis=1)
SAME = {}
for _, grp in L.index.to_series().groupby(_key.values):
    names = sorted(grp)
    SAME[names[0]] = names[1:]
DISTINCT = [met for met in L.index if met in SAME]

# Design
design = meta.groupby(["organ", "age", "sex"]).size().rename("n").reset_index()
design.to_csv(RES / "design.tsv", sep="\t", index=False)
pd.DataFrame([{"n_metabolites": L.shape[0], "n_distinct_measurements": len(DISTINCT),
               "n_animal_samples": L.shape[1]}]).to_csv(RES / "deposit.tsv", sep="\t", index=False)
if not (design["n"] == 7).all():
    raise ValueError("expected 7 mice per organ, age, and sex")

rows, ranks, drift, permouse = [], [], [], []
for organ in ORGAN_ORDER:
    m_all = meta[meta.organ == organ]
    m = m_all[m_all.age >= ADULT_MIN_AGE]
    rec = {"organ": organ, "n_adult": len(m), "n_all": len(m_all)}
    for tag, M in (("raw", L), ("med", LM)):
        for nm, key in (("panto", PANTO), ("coa", COA)):
            f = age_fit(M.loc[key], m)
            for k in ("slope", "t", "p", "n"):
                rec[f"{nm}_{tag}_{k}"] = f[k]
    ratio = L.loc[PANTO] - L.loc[COA]
    f = age_fit(ratio, m)
    for k in ("slope", "t", "p", "n"):
        rec[f"ratio_{k}"] = f[k]
    if f["n"] >= 10:
        r = ratio.reindex(m.index)
        rec["ratio_mean24_minus_mean3"] = float(r[m.age == 24].mean() - r[m.age == 3].mean())
        for sx in ("Male", "Female"):
            ms = m[m.sex == sx]
            d = ms.assign(y=r.reindex(ms.index)).dropna(subset=["y"])
            rec[f"ratio_slope_{sx.lower()}"] = float(np.polyfit(d.age, d.y, 1)[0])
        # within-batch order check and the ratio's age t after removing the trend
        for nm, y in (("coa", L.loc[COA]), ("panto", L.loc[PANTO]), ("ratio", ratio)):
            dfit = drift_fit(y, m_all)
            fa = drift_adjusted_age_fit(y, m_all)
            drift.append({"organ": organ, "var": nm, "order_slope": dfit["slope"], "order_t": dfit["t"],
                          "order_p": dfit["p"], "age_t": age_fit(y, m)["t"], "age_slope_order_adjusted": fa["slope"],
                          "age_t_order_adjusted": fa["t"], "age_p_order_adjusted": fa["p"],
                          "df_order_adjusted": fa["df"]})
        # CoA rank among all metabolites (median-normalized age t)
        ts = []
        for met in DISTINCT:
            y = LM.loc[met, m.index]
            if y.notna().sum() < 0.8 * len(m):
                continue
            ts.append((met, age_fit(y, m)["t"], ";".join(SAME[met])))
        T = pd.DataFrame(ts, columns=["metabolite", "age_t_med", "same_values_as"]).dropna(subset=["age_t_med"])
        T = T.sort_values(["age_t_med", "metabolite"])
        T.to_csv(RES / f"metabolite_age_t_{organ.split(' ')[0].lower()}.tsv", sep="\t", index=False)
        tc = float(T.loc[T.metabolite == COA, "age_t_med"].iloc[0])
        # order-check rank of CoA among metabolites detected in at least 60 of the 70 mice
        od = []
        for met in DISTINCT:
            y = L.loc[met, m_all.index]
            if y.notna().sum() < 60 or y.std() == 0:
                continue
            od.append((met, drift_fit(y, m_all)["t"]))
        O = pd.DataFrame(od, columns=["metabolite", "order_t"])
        oc = float(O.loc[O.metabolite == COA, "order_t"].iloc[0])
        ranks.append({"organ": organ, "n_metabolites": len(T), "coa_age_t_med": tc,
                      "coa_rank_most_depleted": int((T.age_t_med < tc).sum()) + 1,
                      "coa_fraction_below": float((T.age_t_med < tc).mean()),
                      "n_metabolites_order": len(O), "coa_order_t": oc,
                      "coa_order_rank_most_negative": int((O.order_t < oc).sum()) + 1})
    rows.append(rec)
    for s in m_all.index:
        permouse.append({"organ": organ, "sample": s, "age": int(m_all.at[s, "age"]), "sex": m_all.at[s, "sex"],
                         "idx": int(m_all.at[s, "idx"]), "log2_panto": L.at[PANTO, s], "log2_coa": L.at[COA, s]})

R = pd.DataFrame(rows)
R.to_csv(RES / "organ_models.tsv", sep="\t", index=False)
pd.DataFrame(ranks).to_csv(RES / "coa_rank.tsv", sep="\t", index=False)
pd.DataFrame(drift).to_csv(RES / "order_check.tsv", sep="\t", index=False)
pd.DataFrame(permouse).sort_values(["organ", "age", "sex", "idx"]).to_csv(RES / "mouse_values.tsv", sep="\t",
                                                                          index=False, float_format="%.6f")

# Energy-charge metabolites
want = ["Coenzyme A", "Pantothenic acid", "Phosphocreatine", "ATP", "ADP", "GTP", "NAD+", "NADH"]
missing = [w for w in want if w not in L.index]
if missing:
    raise ValueError(f"metabolites not found: {missing}")
en = []
for organ in ("Muscle (Quad)", "Pancreas", "Kidney"):
    m = meta[(meta.organ == organ) & (meta.age >= ADULT_MIN_AGE)]
    for met in want:
        en.append({"organ": organ, "metabolite": met, "age_t_raw": age_fit(L.loc[met], m)["t"],
                   "age_t_med": age_fit(LM.loc[met], m)["t"]})
pd.DataFrame(en).to_csv(RES / "energy.tsv", sep="\t", index=False)

pd.set_option("display.width", 250)
print(R[["organ", "panto_raw_t", "coa_raw_t", "panto_med_t", "coa_med_t", "ratio_t", "ratio_p",
         "ratio_mean24_minus_mean3"]].round(3).to_string())
print(pd.DataFrame(ranks).round(3).to_string())
print(pd.DataFrame(drift).query("var == 'ratio' or organ == 'Kidney'").round(3).to_string())
print(pd.DataFrame(en).round(2).to_string())
