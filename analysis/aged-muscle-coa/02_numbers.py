"""Collect every number shown on the page into analysis/aged-muscle-coa/numbers.json (reads results/ only)."""
import json

import numpy as np
import pandas as pd

from common import HERE, ORGAN_LABEL, ORGAN_ORDER, RES

out = {}
design = pd.read_csv(RES / "design.tsv", sep="\t")
mv = pd.read_csv(RES / "mouse_values.tsv", sep="\t")
out["design"] = {
    "n_organs": int(design.organ.nunique()),
    "n_solid_organs": int(design.organ.nunique() - 1),
    "ages_months": sorted(int(a) for a in design.age.unique()),
    "mice_per_age_per_organ": int(design.groupby(["organ", "age"]).n.sum().unique()[0]),
    "mice_per_sex_per_age": int(design.n.unique()[0]),
    "n_adult_per_organ": int(design[design.age >= 3].groupby("organ").n.sum().unique()[0]),
    "n_adult_per_sex_per_organ": int(design[design.age >= 3].groupby(["organ", "sex"]).n.sum().unique()[0]),
    "n_mice": int(design.groupby("organ").n.sum().unique()[0]),
    "n_metabolites": int(pd.read_csv(RES / "deposit.tsv", sep="\t").n_metabolites.iloc[0]),
    "n_distinct_measurements": int(pd.read_csv(RES / "deposit.tsv", sep="\t").n_distinct_measurements.iloc[0]),
    "n_animal_samples": int(pd.read_csv(RES / "deposit.tsv", sep="\t").n_animal_samples.iloc[0]),
}

R = pd.read_csv(RES / "organ_models.tsv", sep="\t").set_index("organ")
org = {}
for o in ORGAN_ORDER:
    r = R.loc[o]
    d = {k: (None if pd.isna(r[k]) else float(r[k])) for k in
         ("panto_raw_t", "panto_raw_p", "coa_raw_t", "coa_raw_p", "panto_med_t", "panto_med_p", "coa_med_t",
          "coa_med_p", "ratio_t", "ratio_p", "ratio_mean24_minus_mean3")}
    if d["ratio_mean24_minus_mean3"] is not None:
        d["ratio_fold_24v3"] = 2 ** d["ratio_mean24_minus_mean3"]
        d["ratio_up_both_sexes"] = bool(r["ratio_slope_male"] > 0 and r["ratio_slope_female"] > 0)
    # 24- vs 3-month change of each arm (raw intensities)
    g = mv[mv.organ == o]
    for nm, col in (("panto", "log2_panto"), ("coa", "log2_coa")):
        a24, a3 = g.loc[g.age == 24, col].dropna(), g.loc[g.age == 3, col].dropna()
        if len(a24) and len(a3):
            dl = float(a24.mean() - a3.mean())
            d[f"{nm}_log2_24v3"] = dl
            d[f"{nm}_fold_24v3"] = 2 ** dl
            d[f"{nm}_pct_change_24v3"] = 100 * (2 ** dl - 1)
            dm = float(a24.median() - a3.median())             # the same change on group medians
            d[f"{nm}_pct_change_24v3_median"] = 100 * (2 ** dm - 1)
    r24 = (g.log2_panto - g.log2_coa)[g.age == 24].dropna()
    r3 = (g.log2_panto - g.log2_coa)[g.age == 3].dropna()
    if len(r24) and len(r3):
        d["ratio_fold_24v3_median"] = 2 ** float(r24.median() - r3.median())
    org[ORGAN_LABEL[o]] = d
out["organ"] = org

solid = R.drop(index="Plasma")
up = solid[(solid.ratio_t > 0) & (solid.ratio_p < 0.05)]
both = solid[(solid.panto_raw_t > 0) & (solid.panto_raw_p < 0.05) & (solid.coa_raw_t < 0) & (solid.coa_raw_p < 0.05)]
coa_only = solid[(solid.coa_raw_t < 0) & (solid.coa_raw_p < 0.05) & (solid.panto_raw_p >= 0.05)]
panto_only = solid[(solid.panto_raw_t > 0) & (solid.panto_raw_p < 0.05) & (solid.coa_raw_p >= 0.05)]
out["summary"] = {
    "n_ratio_up": int(len(up)), "ratio_up_organs": [ORGAN_LABEL[o] for o in up.index],
    "n_ratio_up_both_sexes": int(sum(org[ORGAN_LABEL[o]]["ratio_up_both_sexes"] for o in up.index)),
    "n_both_arms": int(len(both)), "both_arms_organs": [ORGAN_LABEL[o] for o in both.index],
    "coa_only_organs": [ORGAN_LABEL[o] for o in coa_only.index],
    "panto_only_organs": [ORGAN_LABEL[o] for o in panto_only.index],
    "n_coa_down_raw": int(((solid.coa_raw_t < 0) & (solid.coa_raw_p < 0.05)).sum()),
}

rk = pd.read_csv(RES / "coa_rank.tsv", sep="\t").set_index("organ")
out["coa_rank"] = {ORGAN_LABEL[o]: {"rank": int(rk.at[o, "coa_rank_most_depleted"]),
                                     "n_metabolites": int(rk.at[o, "n_metabolites"]),
                                     "fraction_below": float(rk.at[o, "coa_fraction_below"]),
                                     "order_t": float(rk.at[o, "coa_order_t"]),
                                     "order_rank": int(rk.at[o, "coa_order_rank_most_negative"]),
                                     "n_metabolites_order": int(rk.at[o, "n_metabolites_order"])}
                   for o in rk.index}
top10 = [ORGAN_LABEL[o] for o in rk.index if rk.at[o, "coa_fraction_below"] < 0.10]
out["coa_rank_summary"] = {"organs_top_tenth": top10, "n_organs_top_tenth": len(top10)}

oc = pd.read_csv(RES / "order_check.tsv", sep="\t")
ocr = oc[oc["var"] == "ratio"].set_index("organ")
out["order_check"] = {ORGAN_LABEL[o]: {"ratio_age_t": float(ocr.at[o, "age_t"]),
                                        "ratio_age_t_adjusted": float(ocr.at[o, "age_t_order_adjusted"]),
                                        "ratio_age_p_adjusted": float(ocr.at[o, "age_p_order_adjusted"])}
                      for o in ocr.index}
occ = oc[oc["var"] == "coa"].set_index("organ")
out["order_check_coa"] = {ORGAN_LABEL[o]: {"order_slope": float(occ.at[o, "order_slope"]),
                                            "order_t": float(occ.at[o, "order_t"]),
                                            "age_t_adjusted": float(occ.at[o, "age_t_order_adjusted"]),
                                            "age_p_adjusted": float(occ.at[o, "age_p_order_adjusted"])}
                          for o in occ.index}
k = oc[(oc.organ == "Kidney") & (oc["var"] == "coa")].iloc[0]
out["order_check_kidney_coa"] = {"order_t": float(k.order_t), "order_p": float(k.order_p),
                                 "age_t_adjusted": float(k.age_t_order_adjusted)}
still = [ORGAN_LABEL[o] for o in up.index
         if ocr.at[o, "age_t_order_adjusted"] > 0 and ocr.at[o, "age_p_order_adjusted"] < 0.05]
out["order_check_summary"] = {"n_ratio_up_still_up": len(still), "still_up": still,
                              "dropped": [ORGAN_LABEL[o] for o in up.index if ORGAN_LABEL[o] not in still]}

en = pd.read_csv(RES / "energy.tsv", sep="\t")
out["energy"] = {ORGAN_LABEL[o]: {r.metabolite: {"age_t_raw": None if pd.isna(r.age_t_raw) else float(r.age_t_raw),
                                                  "age_t_med": None if pd.isna(r.age_t_med) else float(r.age_t_med)}
                                   for r in en[en.organ == o].itertuples()} for o in en.organ.unique()}


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


json.dump(clean(out), open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(clean(out)["summary"], indent=1))
print(json.dumps(clean(out)["order_check_summary"], indent=1))
for o in ("Muscle", "Pancreas", "Kidney", "Plasma"):
    print(o, {k: round(v, 3) if isinstance(v, float) else v for k, v in out["organ"][o].items()})
