#!/usr/bin/env python3
"""Step 1: which GSE44770 arrays are copies of GSE33000 arrays, from today's GEO series matrices.

For every GSE44770 array, the Pearson correlation with every GSE33000 array over the probes complete in both, the best
and second-best match, whether the best match is mutual, and the largest absolute difference between the two value
vectors. An array is called a twin when its best match is identical (largest absolute difference below 1e-6).
Diagnosis, sex and age of each pair are compared. The series headers are read for the reuse note and the dates.

Writes results/overlap_pairs.tsv, results/overlap_summary.json and results/geo_records.tsv.
"""
import json

import numpy as np
import pandas as pd

from common import RES, load_ad_pair, zc

RES.mkdir(exist_ok=True)
A, B, ma, mb, sa, sb, n_common = load_ad_pair()
print(f"GSE33000 arrays {A.shape[1]}, GSE44770 arrays {B.shape[1]}, shared probes {n_common}, complete in both {A.shape[0]}")

R = zc(B.values).T @ zc(A.values)                      # GSE44770 x GSE33000
best = R.argmax(1)
srt = np.sort(R, 1)
mx, second = srt[:, -1], srt[:, -2]
mutual = R.argmax(0)[best] == np.arange(R.shape[0])
maxabs = np.abs(B.values - A.values[:, best]).max(0)
RB = zc(B.values).T @ zc(B.values)
np.fill_diagonal(RB, -np.inf)
within = RB.max(1)

lab33 = ma["ch2|disease status"]
lab44 = mb["ch2|disease"].map({"A": "Alzheimer's disease", "N": "non-demented"})
sex44 = mb["ch2|gender"].map({"M": "male", "F": "female"})
age44 = mb["ch2|age"].astype(str) + " yrs"
g44, g33 = list(B.columns), list(A.columns[best])
pairs = pd.DataFrame({
    "gsm_GSE44770": g44, "best_gsm_GSE33000": g33, "best_r": np.round(mx, 6), "second_r": np.round(second, 6),
    "within_GSE44770_nearest_r": np.round(within, 6), "mutual_best": mutual, "max_abs_diff": maxabs,
    "twin": maxabs < 1e-6,
    "diagnosis_GSE44770": lab44.loc[g44].values, "diagnosis_GSE33000": lab33.loc[g33].values,
    "sex_GSE44770": sex44.loc[g44].values, "sex_GSE33000": ma["ch2|gender"].loc[g33].values,
    "age_GSE44770": age44.loc[g44].values, "age_GSE33000": ma["ch2|age"].loc[g33].values,
})
pairs = pairs.sort_values("gsm_GSE44770").reset_index(drop=True)
pairs.to_csv(RES / "overlap_pairs.tsv", sep="\t", index=False)

tw = pairs[pairs.twin]
nt = pairs[~pairs.twin]
summary = {
    "n_GSE33000": int(A.shape[1]), "n_GSE44770": int(B.shape[1]), "n_probes_shared": n_common,
    "n_probes_complete": int(A.shape[0]),
    "n_twins": int(len(tw)), "n_not_twin": int(len(nt)),
    "twin_max_abs_diff": float(tw.max_abs_diff.max()), "twin_min_r": round(float(tw.best_r.min()), 6),
    "twin_mutual_best": int(tw.mutual_best.sum()),
    "twin_diag_agree": int((tw.diagnosis_GSE44770 == tw.diagnosis_GSE33000).sum()),
    "twin_sex_agree": int((tw.sex_GSE44770 == tw.sex_GSE33000).sum()),
    "twin_age_agree": int((tw.age_GSE44770 == tw.age_GSE33000).sum()),
    "twin_ad": int((tw.diagnosis_GSE44770 == "Alzheimer's disease").sum()),
    "twin_control": int((tw.diagnosis_GSE44770 == "non-demented").sum()),
    "median_best_r_all": round(float(pairs.best_r.median()), 4),
    "median_second_r": round(float(pairs.second_r.median()), 4), "max_second_r": round(float(pairs.second_r.max()), 4),
    "median_within_GSE44770_r": round(float(pairs.within_GSE44770_nearest_r.median()), 4),
    "max_within_GSE44770_r": round(float(pairs.within_GSE44770_nearest_r.max()), 4),
    "not_twin_gsm": list(nt.gsm_GSE44770), "not_twin_best_r": [round(float(x), 2) for x in nt.best_r],
    "not_twin_diagnosis": list(nt.diagnosis_GSE44770),
    "GSE44770_ad": int((mb["ch2|disease"] == "A").sum()), "GSE44770_control": int((mb["ch2|disease"] == "N").sum()),
    "GSE33000_ad": int((lab33 == "Alzheimer's disease").sum()), "GSE33000_control": int((lab33 == "non-demented").sum()),
    "GSE33000_hd": int((lab33 == "Huntington's disease").sum()),
}
twins33 = set(tw.best_gsm_GSE33000)
adnd = lab33[lab33.isin(["Alzheimer's disease", "non-demented"])].index
summary["GSE33000_adnd_without_twin"] = int(sum(g not in twins33 for g in adnd))
summary["GSE33000_adnd_without_twin_ad"] = int(sum((g not in twins33) and lab33[g] == "Alzheimer's disease" for g in adnd))
summary["GSE33000_adnd_without_twin_control"] = summary["GSE33000_adnd_without_twin"] - summary["GSE33000_adnd_without_twin_ad"]
json.dump(summary, open(RES / "overlap_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1))

rows = []
for acc, s in (("GSE33000", sa), ("GSE44770", sb)):
    design = " ".join(s.get("Series_overall_design", []))
    reuse = [x.strip() for x in design.split(".") if "reused" in x.lower()]
    rows.append({"series": acc, "title": " ".join(s.get("Series_title", [])),
                 "submission_date": s.get("Series_submission_date", [""])[0],
                 "last_update_date": s.get("Series_last_update_date", [""])[0],
                 "status": s.get("Series_status", [""])[0],
                 "pubmed_id": ";".join(s.get("Series_pubmed_id", [])),
                 "reuse_note": " | ".join(reuse),
                 "n_samples_in_matrix": int(A.shape[1] if acc == "GSE33000" else B.shape[1])})
rec = pd.DataFrame(rows)
rec.to_csv(RES / "geo_records.tsv", sep="\t", index=False)
print(rec.to_string())
if not all(rec.reuse_note.str.len() > 0):
    print("WARNING: a series header no longer carries a reuse note")
