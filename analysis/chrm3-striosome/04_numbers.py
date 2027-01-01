"""Collect the numbers shown on the page into numbers.json."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def f(x, nd=6):
    return None if pd.isna(x) else round(float(x), nd)


out = {"cohorts": {}, "marker_rule": {}, "xenium": {}}
g = pd.read_csv(R / "cohort_groups.tsv", sep="\t")
s = pd.read_csv(R / "cohort_summary.tsv", sep="\t").set_index("cohort")
for name, t in g.groupby("cohort"):
    d = {}
    for _, r in t.iterrows():
        k = f"{r.cls}_{r.comp}"
        d[k] = dict(n=int(r.n), det=int(r.det), pct=f(100 * r.frac, 4), cpm=f(r.cpm, 3), median_depth=f(r.median_depth, 1),
                    n_donors=int(r.n_donors))
    x = s.loc[name]
    d.update(n_donors=int(x.n_donors), d1_cpm_ratio=f(x.d1_cpm_ratio_matrix_over_strio, 4),
             d2_over_d1_matrix=f(x.d2_over_d1_cpm_matrix, 4), d2_over_d1_strio=f(x.d2_over_d1_cpm_strio, 4),
             d1_diff_pp=f(x.d1_diff_pp, 4), or_strio=f(x.or_strio_depth_donor, 4), or_lo=f(x.or_lo, 4),
             or_hi=f(x.or_hi, 4), strict_d1_n=int(x.strict_d1_n), strict_d1_diff_pp=f(x.strict_d1_diff_pp, 4),
             donors_eligible=int(x.donors_eligible), donors_matrix_higher=int(x.donors_matrix_higher),
             donor_median_diff_pp=f(x.donor_median_diff_pp, 4), quintiles_matrix_higher=int(x.quintiles_matrix_higher),
             n_quintiles=int(x.n_quintiles))
    if pd.notna(x.get("or_strio_drop_top_donor")):
        # adjusted odds ratio without the donor with the largest matrix-minus-striosome difference
        d.update(drop_top_donor=str(x.drop_top_donor), drop_top_donor_pct_M=f(100 * x.drop_top_donor_det_M, 4),
                 drop_top_donor_pct_S=f(100 * x.drop_top_donor_det_S, 4), or_strio_drop_top=f(x.or_strio_drop_top_donor, 4),
                 or_drop_lo=f(x.or_drop_lo, 4), or_drop_hi=f(x.or_drop_hi, 4))
    out["cohorts"][name] = d
labelled = [k for k in ["GSE225158", "GSE327450_caudate", "SEAAD10X"]]
out["cpm_ratio_min"] = min(out["cohorts"][k]["d1_cpm_ratio"] for k in labelled)
out["cpm_ratio_max"] = max(out["cohorts"][k]["d1_cpm_ratio"] for k in labelled)
for _, r in pd.read_csv(R / "marker_rule.tsv", sep="\t").iterrows():
    out["marker_rule"][r.cohort] = dict(n_d1=int(r.n_d1), n_matrix_like=int(r.n_matrix_like), n_strio_like=int(r.n_strio_like),
                                        pct_matrix_like=f(100 * r.frac_matrix_like, 4), pct_strio_like=f(100 * r.frac_strio_like, 4),
                                        diff_pp=f(r.diff_pp, 4), units_matrix_higher=int(r.units_matrix_higher), units=int(r.units))
x = pd.read_csv(R / "xenium_summary.tsv", sep="\t")
for _, r in x.iterrows():
    out["xenium"][f"{r.cls}_{r.gene}"] = dict(n_matrix=int(r.n_matrix), n_strio=int(r.n_strio), pct_matrix=f(100 * r.det_matrix, 4),
                                              pct_strio=f(100 * r.det_strio, 4), ratio=f(r.ratio_matrix_over_strio, 4),
                                              ratio_strio_over_matrix=f(1 / r.ratio_matrix_over_strio, 4))
st = pd.read_csv(R / "xenium_stats.tsv", sep="\t", index_col=0)["value"]
out["xenium"]["stats"] = {k: (int(v) if float(v).is_integer() else f(v, 4)) for k, v in st.items()}
dn = pd.read_csv(R / "xenium_donors.tsv", sep="\t")
out["xenium"]["donor_ratios"] = [f(v, 4) for v in dn.ratio]
out["xenium"]["n_sections_total"] = int(dn.n_sections.sum())
(A / "numbers.json").write_text(json.dumps(out, indent=1) + "\n")
print("wrote numbers.json")
