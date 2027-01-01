"""Collect every number shown on the page into numbers.json (rounded and derived values computed here)."""
import json

import numpy as np
import pandas as pd

from common import COWAN_MIN_RATIO, HERE, JORSTAD, MIN_CELLS, RES, SILETTI

R = pd.read_csv(RES / "census_ratios.tsv", sep="\t")
C = pd.read_csv(RES / "census_by_collection.tsv", sep="\t")
D = pd.read_csv(RES / "census_by_dataset.tsv", sep="\t")
B = pd.read_csv(RES / "capillary_beds.tsv", sep="\t")
W = pd.read_csv(RES / "cowan_replication.tsv", sep="\t")
I = pd.read_csv(RES / "independent_ratios.tsv", sep="\t")
K = pd.read_csv(RES / "independent_classes.tsv", sep="\t")
S = pd.read_csv(RES / "independent_samples.tsv", sep="\t")


def r3(x):
    return None if pd.isna(x) else float(f"{float(x):.6g}")


def row(comp, s, scale="raw", gene="CA4"):
    q = R[(R.comparison == comp) & (R.suspension == s) & (R.scale == scale) & (R.gene == gene)]
    if len(q) != 1:
        raise RuntimeError(f"expected one row for {comp} {s} {scale} {gene}, got {len(q)}")
    return q.iloc[0]


def trio(q):
    return {"ratio": r3(q.ratio), "lo": r3(q.lo), "hi": r3(q.hi)}


N = {}
cc_nb, cc_br = "choriocapillaris / neighbouring chorioretinal EC", "choriocapillaris / pooled adult brain EC"
N["within_eye"] = {}
for s in ("nucleus", "cell"):
    q = row(cc_nb, s)
    N["within_eye"][s] = dict(trio(q), n_cc=int(q.n_num), n_neighbours=int(q.n_den), cc_ca4=r3(q.num_median),
                              neighbour_ca4=r3(q.den_median),
                              cdh5=trio(row(cc_nb, s, gene="CDH5")), plvap=trio(row(cc_nb, s, gene="PLVAP")),
                              pecam1=trio(row(cc_nb, s, gene="PECAM1")))
N["pooled"] = {}
for s in ("nucleus", "cell"):
    q = row(cc_br, s)
    N["pooled"][s] = dict(trio(q), n_cc=int(q.n_num), n_brain=int(q.n_den), cc_ca4=r3(q.num_median),
                          brain_ca4=r3(q.den_median), cdh5=trio(row(cc_br, s, "CDH5")), pan=trio(row(cc_br, s, "pan-EC")),
                          adult_eye=trio(row("adult choriocapillaris / pooled adult brain EC", s)),
                          n_cc_adult=int(row("adult choriocapillaris / pooled adult brain EC", s).n_num),
                          cdh5_gene_raw=trio(row(cc_br, s, gene="CDH5")))
ts = "choriocapillaris / pooled adult brain EC, two-stage study-group bootstrap"
N["pooled"]["nucleus"]["two_stage_raw"] = trio(row(ts, "nucleus"))
N["pooled"]["nucleus"]["two_stage_pan"] = trio(row(ts, "nucleus", "pan-EC"))
N["pooled"]["nucleus"]["n_brain_groups"] = int(R[R.comparison == ts].n_groups.iloc[0])
N["pooled"]["nucleus"]["n_panec_genes"] = int(row(cc_br, "nucleus", "pan-EC").n_panec_genes)
N["pooled"]["cell"]["n_panec_genes"] = int(row(cc_br, "cell", "pan-EC").n_panec_genes)

cn = C[(C.suspension == "nucleus")]
c3 = cn[cn.n_pb >= 3]
coll = {}
for key, name in (("jorstad", JORSTAD), ("siletti", SILETTI),
                  ("psychad", "Population-scale cross-disorder atlas of the human prefrontal cortex at single-cell resolution"),
                  ("seaad", "SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas")):
    q = cn[cn.collection == name].iloc[0]
    coll[key] = dict(n_pb=int(q.n_pb), n_datasets=int(q.n_datasets), share_pct=r3(100 * q.share), brain_ca4=r3(q.brain_ca4),
                     raw=r3(q.raw), raw_lo=r3(q.raw_lo), raw_hi=r3(q.raw_hi), pan=r3(q.pan), pan_lo=r3(q.pan_lo),
                     pan_hi=r3(q.pan_hi), cdh5=r3(q.cdh5), cdh5_lo=r3(q.cdh5_lo), cdh5_hi=r3(q.cdh5_hi))
bp0 = pd.read_csv(RES / "brain_pb.tsv", sep="\t")
bcl = pd.read_csv(RES / "brain_pb_coll.tsv", sep="\t")
bcl = bcl[bcl.suspension_type == "nucleus"]
for key, name in (("jorstad", JORSTAD), ("siletti", SILETTI)):
    coll[key]["n_dataset_pb"] = int(((bp0.suspension_type == "nucleus") & (bp0.collection == name)).sum())
coll["jorstad_siletti_shared_donors"] = len(set(bcl[bcl.collection == JORSTAD].donor_id)
                                            & set(bcl[bcl.collection == SILETTI].donor_id))
coll["n_collections_ge3"] = int(len(c3))
coll["min_median"] = r3(c3.brain_ca4.min())
coll["max_median"] = r3(c3.brain_ca4.max())
coll["spread_fold"] = r3(c3.brain_ca4.max() / c3.brain_ca4.min())
coll["n_raw_below_1"] = int((c3.raw < 1).sum())
coll["n_pan_below_1"] = int((c3.pan < 1).sum())
coll["n_cdh5_below_1"] = int((c3.cdh5 < 1).sum())
low = c3.sort_values("cdh5").iloc[0]
coll["lowest_cdh5"] = dict(collection=low.collection, n_pb=int(low.n_pb), cdh5=r3(low.cdh5), pan=r3(low.pan), raw=r3(low.raw))
coll["min_pan"] = r3(c3.pan.min())
cc_cell = C[(C.suspension == "cell") & (C.n_pb >= 3)]
coll["cell_n_collections_ge3"] = int(len(cc_cell))
coll["cell_top_collection_n_pb"] = int(cc_cell.n_pb.max()) if len(cc_cell) else 0
N["collections"] = coll

d3 = D[(D.suspension == "nucleus") & (D.n_pb >= 3)]
N["datasets"] = dict(n_ge3=int(len(d3)), n_ge3_siletti=int((d3.collection == SILETTI).sum()),
                     n_collections_ge3=int(d3.collection.nunique()),
                     k_raw=int((d3.ca4 >= d3.cc_ca4).sum()), k_pan=int((d3.pan >= d3.cc_pan).sum()),
                     k_cdh5=int((d3.cdh5 >= d3.cc_cdh5).sum()),
                     cc_over_p90_raw=r3(d3.cc_ca4.iloc[0] / np.percentile(d3.ca4, 90)),
                     cc_over_p90_pan=r3(d3.cc_pan.iloc[0] / np.percentile(d3.pan, 90)),
                     max_raw=r3(d3.ca4.max()))

beds = {}
for _, q in B.iterrows():
    k = q.ec_class.lower().replace(", all labels", "").replace(", all organs", "").replace(" ", "_")
    beds.setdefault(k, {})[q.suspension] = dict(n_pb=int(q.n_pb), n_datasets=int(q.n_datasets), median=r3(q["median"]),
                                                lo=r3(q.lo), hi=r3(q.hi), raw=r3(q.ratio_raw), cdh5=r3(q.ratio_cdh5),
                                                pan=r3(q.ratio_pan))
N["beds"] = beds

w = W.set_index("comparison")
N["cowan"] = dict(vs_retina_raw=r3(w.loc["RPE-choroid EC / retinal EC", "raw"]),
                  vs_retina_cdh5=r3(w.loc["RPE-choroid EC / retinal EC", "cdh5"]),
                  vs_brain_raw=r3(w.loc["RPE-choroid EC / adult brain EC (cells)", "raw"]),
                  vs_brain_cdh5=r3(w.loc["RPE-choroid EC / adult brain EC (cells)", "cdh5"]),
                  n_pb=int(w.loc["RPE-choroid EC / retinal EC", "n_num"]))
per = W[W.comparison.str.startswith("per donor")].sort_values("raw")
N["cowan"]["donor_low_raw"] = r3(per.raw.iloc[0])
N["cowan"]["donor_low_cells"] = int(per.n_num.iloc[0])
N["cowan"]["donor_low_ca4"] = r3(per.num_ca4.iloc[0])
N["cowan"]["donor_high_raw"] = r3(per.raw.iloc[-1])
N["cowan"]["threshold"] = COWAN_MIN_RATIO
N["cowan"]["threshold_met"] = bool(min(N["cowan"][k] for k in ("vs_retina_raw", "vs_retina_cdh5", "vs_brain_raw",
                                                                 "vs_brain_cdh5")) >= COWAN_MIN_RATIO)
mv = W[W.comparison.str.startswith("Monavarfeshani")].iloc[0]
N["monavarfeshani"] = dict(n_pb=int(mv.n_num), median=r3(mv.num_ca4), min=r3(mv.num_min), max=r3(mv.num_max))

# independent choroid data
ind = {}
for _, q in I.iterrows():
    key = f"{q.eye}|{q.call}|{q.eye_class}|{q.brain_ref}"
    ind[key] = {k: (r3(q[k]) if k not in ("n_eye", "n_brain") else (None if pd.isna(q[k]) else int(q[k])))
                for k in ("n_eye", "n_brain", "eye_ca4", "brain_ca4", "raw", "raw_lo", "raw_hi", "cdh5", "cdh5_lo",
                          "cdh5_hi") if k in q and not pd.isna(q[k])}
N["independent"] = ind
cap = I[(I.eye_class == "EC_capillary_type") & I.brain_ref.isin(["EC_all", "EC_capillary_type"])]
N["independent_range"] = dict(raw_min=r3(cap.raw.min()), raw_max=r3(cap.raw.max()), cdh5_min=r3(cap.cdh5.min()),
                              cdh5_max=r3(cap.cdh5.max()), n_comparisons=int(len(cap)))
allec = I[(I.eye_class == "EC_all") & (I.brain_ref == "EC_all")]
N["independent_range"]["all_ec_raw_min"] = r3(allec.raw.min())
N["independent_range"]["all_ec_raw_max"] = r3(allec.raw.max())
v19 = S[S.dataset == "Voigt2019"]
L = pd.read_csv(RES / "voigt_shared_libraries.tsv", sep="\t")
Dn = pd.read_csv(RES / "independent_donors.tsv", sep="\t", dtype={"donor": str})
Dn = Dn[Dn.n_cells >= MIN_CELLS]
capA = Dn[(Dn.call == "A") & (Dn.cls == "EC_capillary_type")]
N["voigt2019"] = dict(n_samples=int(v19["sample"].nunique()), n_donors=int(v19.donor.nunique()),
                      n_shared_libraries=int(L.same_library.sum()),
                      min_shared_fraction=r3(L[L.same_library].shared_fraction.min()),
                      max_other_shared_fraction=r3(L[~L.same_library].shared_fraction.max()),
                      n_donors_capillary=int(capA[capA.dataset == "Voigt2019"].donor.nunique()))
v22 = S[S.dataset == "Voigt2022"]
left = set(L[L.same_library].best_2022)
v22u = v22[~v22["sample"].isin(left)]
N["voigt2022"] = dict(n_donors=int(v22.donor.nunique()), n_controls=int(v22[v22.status == "control"].donor.nunique()),
                      n_left_out=len(left), n_donors_used=int(v22u.donor.nunique()),
                      n_controls_used=int(v22u[v22u.status == "control"].donor.nunique()),
                      n_donors_capillary=int(capA[capA.dataset == "Voigt2022"].donor.nunique()))
wb = S[S.dataset == "Walchli2024_adult_brain"]
nlib = wb.groupby("donor")["sample"].nunique()
N["walchli"] = dict(n_samples=int(wb["sample"].nunique()), n_patients=int(wb.donor.nunique()),
                    n_patients_two_libraries=int((nlib > 1).sum()))
N["classes"] = {f"{q.dataset}|{q.call}|{q.cls}": dict(n_pb=int(q.n_pb), n_cells=int(q.n_cells), CA4=r3(q.CA4),
                                                       PLVAP=r3(q.PLVAP), CDH5=r3(q.CDH5)) for _, q in K.iterrows()}

cs = pd.read_csv(RES / "census_summary.tsv", sep="\t").iloc[0]
N["census"] = {k: int(cs[k]) for k in cs.index}
bp = pd.read_csv(RES / "brain_pb.tsv", sep="\t")
bdn = pd.read_csv(RES / "brain_pb_donor.tsv", sep="\t")
for s_ in ("nucleus", "cell"):
    b = bp[bp.suspension_type == s_]
    N["pooled"][s_]["n_brain_datasets_all"] = int(b.dataset_id.nunique())
    N["pooled"][s_]["n_brain_collections"] = int(b.collection.nunique())
    N["pooled"][s_]["n_brain_dataset_pb"] = int(len(b))
    N["pooled"][s_]["n_brain_donors"] = int((bdn.suspension_type == s_).sum())
    N["pooled"][s_]["n_brain_donors_multi_collection"] = int(((bdn.suspension_type == s_) & (bdn.n_collections > 1)).sum())
ep = pd.read_csv(RES / "eye_pb.tsv", sep="\t")
cc = ep[(ep.tissue == "chorioretinal region") & (ep.cell_type == "fenestrated endothelial cell")]
N["pooled"]["n_cc_donors"] = int(cc.donor_id.nunique())
N["pooled"]["n_cc_donors_both"] = int(len(set(cc[cc.suspension_type == "nucleus"].donor_id) & set(cc[cc.suspension_type == "cell"].donor_id)))
# whole-cell choriocapillaris donors that come from GEO series of the laboratory behind the 2019 and 2022 studies
ccc = cc[cc.suspension_type == "cell"]
N["pooled"]["cell_cc_from_gse183320"] = int(ccc.donor_id.str.startswith("mullins_GSE183320").sum())
N["pooled"]["cell_cc_from_same_lab"] = int(ccc.donor_id.str.startswith("mullins_").sum())
N["pooled"]["nucleus_cc_from_same_lab"] = int(cc[cc.suspension_type == "nucleus"].donor_id.str.startswith("mullins_").sum())

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, ensure_ascii=False)
print(json.dumps({k: N[k] for k in ("within_eye", "pooled", "datasets", "cowan", "independent_range")}, indent=1))
