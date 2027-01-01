#!/usr/bin/env python3
"""Sanger screens: Project Score 2019 (largely the same cell lines as DepMap, processed separately) and a held-out
test in Sanger organoids and cell lines that DepMap 24Q4 never screened.

Project Score 2019
  PELO scaled Bayes factor (positive = more essential), z-scored across models; cell lines matched to DepMap by
  normalised name (ambiguous names dropped), one per patient. FOCAD-only minus MSI-only from OLS with an
  either-marker indicator and a proliferation score (mean log2(TPM+1) of MKI67, PCNA, MCM2, TOP2A), HC3 errors;
  then with lineage dummies (lineages with at least 3 models).
Held-out Sanger models
  Project Score 2 Sanger-source screens and Sanger organoid screens (QC passed) whose model is not in DepMap 24Q4
  CRISPR. PELO gene-level fold change. FOCAD deletion from DepMap copy number where available, else Cell Model
  Passports WGS total copy number < 0.5 or category "Deletion"; MSI from DepMap MSIScore where available, else the
  Cell Model Passports msi_status. Each patient counts once: models from the same patient (Cell Model Passports
  patient_id, for example a primary tumour and its metastasis) are averaged before fitting. OLS (classical errors)
  with one-sided p values: positive control either marker vs neither; test FOCAD-only minus MSI-only; secondary with
  lineage dummies (lineages with at least 5 patients).
All Sanger-run Project Score 2 screens (technical check): one model per DepMap PatientID (first ModelID), as in
02_depmap.py.

Outputs (results/): sanger_contrasts.tsv, sanger_heldout_models.tsv (one row per model),
sanger_heldout_patients.tsv (one row per patient, the unit of the fits), ps2019_group_means.tsv,
sanger_independence.tsv
"""
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS  # statsmodels.api fails to import under pandas 3

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
os.makedirs(RES, exist_ok=True)
DEP = PUBLIC / "data" / "depmap_24q4"
EX = DATA / "pelo-focad-msi" / "extract"
DL = DATA / "pelo-focad-msi" / "dl"

FOCAD_DEL = 0.25
MSI_HIGH = 20
WGS_DEL_TCN = 0.5
POLYT_MAX = 9
rows = []


def log(*a):
    print(*a, flush=True)


def rec(analysis, term, n, n1, n2, est, lo, hi, p, note=""):
    rows.append(dict(analysis=analysis, term=term, n=n, n1=n1, n2=n2, estimate=est, lo95=lo, hi95=hi, p=p, note=note))
    log(f"{analysis:44s} {term:30s} n={n} ({n1} vs {n2}) {est:+.4f} [{lo:+.4f}, {hi:+.4f}] p={p:.4g} {note}")


def key(x):
    return re.sub("[^A-Z0-9]", "", str(x).upper())


mt = pd.read_csv(DEP / "Model.csv", low_memory=False).set_index("ModelID").sort_index()
sig = pd.read_csv(DEP / "OmicsSignatures.csv", index_col=0)
cn = pd.read_csv(EX / "depmap_cn_sel.tsv", sep="\t", index_col=0)
ex = pd.read_csv(EX / "depmap_expr_sel.tsv", sep="\t", index_col=0)
ttc = pd.read_csv(EX / "depmap_ttc37_polyT.tsv", sep="\t", index_col=0)["TTC37_polyT"]
dmg = pd.read_csv(EX / "depmap_ski_dmg.tsv", sep="\t", index_col=0)
crispr_ids = pd.read_parquet(EX / "crispr_full.parquet", columns=["PELO"]).index

# ------------------------------------------------------------------ Project Score 2019
log("=== Project Score 2019 ===")
ps = pd.read_csv(EX / "ps2019_sel.tsv", sep="\t", index_col=0)["PELO"]
ps.index = [key(i) for i in ps.index]
ps = ps[~ps.index.duplicated(keep=False)]
desc = mt.copy()
desc["key"] = desc["CellLineName"].fillna("").map(key)
desc.loc[desc["key"].duplicated(keep=False), "key"] = None
t = desc[["PatientID", "OncotreeLineage", "key"]].copy()
t["s_PELO"] = t["key"].map(ps)
t["FOCAD"] = cn["FOCAD"].reindex(t.index)
t["MSIScore"] = sig["MSIScore"].reindex(t.index)
t["prolif"] = ex.reindex(t.index)[["MKI67", "PCNA", "MCM2", "TOP2A"]].mean(axis=1)
t = t.dropna(subset=["s_PELO", "FOCAD", "MSIScore", "prolif", "PatientID"]).sort_index().drop_duplicates("PatientID")
f = t["FOCAD"] < FOCAD_DEL
mi = t["MSIScore"] >= MSI_HIGH
log(f"models {len(t)}; FOCAD-only {int((f & ~mi).sum())}, MSI-only {int((mi & ~f).sum())}, both {int((f & mi).sum())}")
z = (t["s_PELO"] - t["s_PELO"].mean()) / t["s_PELO"].std()

tt = t[~(f & mi)]
fo = (f & ~mi).loc[tt.index].astype(float)
ei = ((f | mi) & ~(f & mi)).loc[tt.index].astype(float)
X = np.column_stack([fo, ei, tt["prolif"], np.ones(len(tt))])
r = OLS(z.loc[tt.index].values, X).fit(cov_type="HC3")
ci = r.conf_int()[0]
rec("ps2019_route[either+prolif]", "FOCAD_only minus MSI_only (SD)", len(tt), int(fo.sum()), int(ei.sum() - fo.sum()),
    r.params[0], ci[0], ci[1], r.pvalues[0])

t3 = t[t.groupby("OncotreeLineage")["PatientID"].transform("size") >= 3]
f3 = t3["FOCAD"] < FOCAD_DEL
mi3 = t3["MSIScore"] >= MSI_HIGH
t3 = t3[~(f3 & mi3)]
z3 = (t3["s_PELO"] - t3["s_PELO"].mean()) / t3["s_PELO"].std()
fo3 = (f3 & ~mi3).loc[t3.index].astype(float)
ei3 = (f3 | mi3).loc[t3.index].astype(float)
L3 = pd.get_dummies(t3["OncotreeLineage"], dtype=float)
X = np.column_stack([fo3, ei3, t3["prolif"], L3.values])
r = OLS(z3.values, X).fit(cov_type="HC3")
ci = r.conf_int()[0]
rec("ps2019_route[either+prolif+lineage]", "FOCAD_only minus MSI_only (SD)", len(t3), int(fo3.sum()),
    int(ei3.sum() - fo3.sum()), r.params[0], ci[0], ci[1], r.pvalues[0])

skidef = ((ttc.reindex(t.index) <= POLYT_MAX).fillna(False)
          | (dmg.reindex(t.index).fillna(0)[["SKIC2", "SKIC3", "SKIC8"]] > 0).any(axis=1))
grp = pd.Series("neither", index=t.index)
grp[f & ~mi] = "FOCAD_only"
grp[mi & ~f & skidef] = "MSI_SKIdef"
grp[mi & ~f & ~skidef] = "MSI_SKIintact"
grp[f & mi] = "both"
pm = (pd.DataFrame({"group": grp, "z": z}).groupby("group")["z"].agg(["size", "mean", "median"])
      .rename(columns={"size": "n"}).reset_index())
pm.to_csv(RES / "ps2019_group_means.tsv", sep="\t", index=False, float_format="%.6g")
log(pm.to_string())

# ------------------------------------------------------------------ held-out Sanger models
log("\n=== held-out Sanger models ===")
ml = pd.read_csv(DL / "cmp" / "model_list_20261013.csv", low_memory=False).set_index("model_id")
s2m = {str(k): v for k, v in zip(mt["SangerModelID"], mt.index) if isinstance(k, str)}


def screens(path, kind):
    d = pd.read_csv(path, sep="\t")
    d["qc_pass"] = d["qc_pass"].astype(str).str.upper() == "TRUE"
    d["ModelID"] = d["model_id"].map(s2m)
    d["kind"] = kind
    return d


ps2 = screens(EX / "ps2_sel.tsv", "cell line")
org = screens(EX / "org_sel.tsv", "organoid")
san = ps2[(ps2["source"] == "Sanger") & ps2["qc_pass"]]
held_lines = san[~san["ModelID"].isin(crispr_ids)]
V = held_lines.groupby("model_id").agg(PELO=("PELO", "mean"), ModelID=("ModelID", "first"), kind=("kind", "first"))
O = org[org["qc_pass"]]
O = O.groupby("model_id").agg(PELO=("PELO", "mean"), ModelID=("ModelID", "first"), kind=("kind", "first"))
O = O[~O["ModelID"].isin(crispr_ids)]
Hm = pd.concat([V, O[~O.index.isin(V.index)]]).sort_index()
log(f"held-out Sanger-only cell lines {len(V)}, organoids {len(O)}")

w = pd.read_csv(EX / "cmp_wgs_cn_sel.tsv", sep="\t")
wf = w[w["symbol"] == "FOCAD"].groupby("model_id").agg(tcn=("total_copy_number", "min"), cat=("cn_category", "first"))
if (w[w["symbol"] == "FOCAD"].groupby("model_id").size() > 1).any():
    log("WARNING: some models have several WGS FOCAD rows; using the minimum total copy number")
Hm["FOCAD_cn_depmap"] = Hm["ModelID"].map(cn["FOCAD"])
Hm["FOCAD_tcn_wgs"] = Hm.index.map(wf["tcn"])
Hm["FOCAD_cat_wgs"] = Hm.index.map(wf["cat"])
Hm["MSIScore"] = Hm["ModelID"].map(sig["MSIScore"])
Hm["msi_status_cmp"] = Hm.index.map(ml["msi_status"])
Hm["tissue"] = Hm.index.map(ml["tissue"])
Hm["patient_id"] = Hm.index.map(ml["patient_id"])
Hm["lineage"] = Hm["ModelID"].map(mt["OncotreeLineage"]).fillna(Hm["tissue"])
foc = np.where(Hm["FOCAD_cn_depmap"].notna(), Hm["FOCAD_cn_depmap"] < FOCAD_DEL,
               np.where(Hm["FOCAD_tcn_wgs"].notna(),
                        (Hm["FOCAD_tcn_wgs"] < WGS_DEL_TCN) | (Hm["FOCAD_cat_wgs"].astype(str).str.lower() == "deletion"),
                        np.nan))
msi = np.where(Hm["MSIScore"].notna(), Hm["MSIScore"] >= MSI_HIGH,
               np.where(Hm["msi_status_cmp"].notna(), Hm["msi_status_cmp"].astype(str).str.upper() == "MSI", np.nan))
Hm["FOCAD_del"] = foc.astype(float)
Hm["MSI_high"] = msi.astype(float)
K = Hm.dropna(subset=["PELO", "FOCAD_del", "MSI_high"]).copy()
K["group"] = np.select([(K.FOCAD_del == 1) & (K.MSI_high == 0), (K.MSI_high == 1) & (K.FOCAD_del == 0),
                        (K.FOCAD_del == 1) & (K.MSI_high == 1)], ["FOCAD_only", "MSI_only", "both"], "neither")
Hm = Hm.join(K["group"])
Hm.index.name = "model_id"
Hm.to_csv(RES / "sanger_heldout_models.tsv", sep="\t", float_format="%.6g")
log("classifiable held-out models:", len(K), K.groupby(["kind", "group"]).size().to_dict())
# any marker-positive held-out model sharing a patient with a DepMap-screened model would not be independent
dep_patients = set(ml.loc[ml.index.isin(mt.loc[mt.index.isin(crispr_ids), "SangerModelID"].dropna()), "patient_id"].dropna())
shared_pat = K[(K.group != "neither") & K.patient_id.isin(dep_patients)]
log("marker-positive held-out models sharing a patient with a DepMap-screened model:", len(shared_pat))
# one observation per patient: models from the same patient are averaged (no patient spans two marker groups)
K["patient_id"] = K["patient_id"].fillna(pd.Series(K.index, index=K.index))
for col in ["group", "lineage", "kind"]:
    if (K.groupby("patient_id")[col].nunique(dropna=False) > 1).any():
        raise SystemExit(f"models of one patient differ in {col}")
KP = (K.reset_index().sort_values("model_id").groupby("patient_id")
      .agg(PELO=("PELO", "mean"), group=("group", "first"), lineage=("lineage", "first"), kind=("kind", "first"),
           tissue=("tissue", "first"), n_models=("model_id", "size"), model_ids=("model_id", ",".join)))
KP.to_csv(RES / "sanger_heldout_patients.tsv", sep="\t", float_format="%.6g")
log(f"classified held-out models {len(K)} from {len(KP)} patients; {len(K) - len(KP)} models merged into "
    f"same-patient means;", KP.groupby("group").size().to_dict())
pd.DataFrame({"check": ["marker_positive_heldout", "marker_positive_sharing_patient_with_depmap_screened",
                        "classified_models", "classified_patients", "models_merged_same_patient",
                        "marker_positive_patients"],
              "n": [int((K.group != "neither").sum()), len(shared_pat), len(K), len(KP), len(K) - len(KP),
                    int((KP.group != "neither").sum())]}).to_csv(
    RES / "sanger_independence.tsv", sep="\t", index=False)
for g in ["neither", "FOCAD_only", "MSI_only", "both"]:
    s = KP.PELO[KP.group == g]
    if len(s):
        rec("heldout_raw_mean", g, len(s), len(s), 0, s.mean(), s.min(), s.max(), np.nan, f"median {s.median():.4f}")


def one_sided(est, p_two):
    return p_two / 2 if est < 0 else 1 - p_two / 2


def t1fit(K, label, lineage):
    W = K[K.group != "both"].copy()
    W["pos"] = (W.group != "neither").astype(float)
    W["fo"] = (W.group == "FOCAD_only").astype(float)
    X = W[["pos", "fo"]].assign(const=1.0)
    if lineage:
        lin = W["lineage"].fillna("Unknown")
        vc = lin.value_counts()
        lin2 = lin.where(lin.map(vc) >= 5, "Other")
        D = pd.get_dummies(lin2, dtype=float)
        D = D.iloc[:, 1:] if D.shape[1] > 1 else D
        X = pd.concat([X, D], axis=1)
    X = X.loc[:, (X.std() > 0) | (X.columns == "const")]
    if "pos" not in X.columns:
        log(f"{label}: not estimable (no marker-positive models)")
        return
    Xc = X.drop(columns=["fo"]) if "fo" in X.columns else X
    fc = OLS(W.PELO.values, Xc.values).fit()
    i = list(Xc.columns).index("pos")
    ci = fc.conf_int()[i]
    rec(f"{label}", "either vs neither", len(W), int(W.pos.sum()), int(len(W) - W.pos.sum()), fc.params[i], ci[0],
        ci[1], one_sided(fc.params[i], fc.pvalues[i]), f"t {fc.tvalues[i]:.3f}; one-sided p")
    if "fo" in X.columns:
        f2 = OLS(W.PELO.values, X.values).fit()
        i = list(X.columns).index("fo")
        ci = f2.conf_int()[i]
        rec(f"{label}", "FOCAD_only minus MSI_only", len(W), int((W.group == "FOCAD_only").sum()),
            int((W.group == "MSI_only").sum()), f2.params[i], ci[0], ci[1], one_sided(f2.params[i], f2.pvalues[i]),
            f"t {f2.tvalues[i]:.3f}; one-sided p")


t1fit(KP, "heldout_sanger", False)
t1fit(KP, "heldout_sanger[lineage]", True)
t1fit(KP[KP.kind == "organoid"], "heldout_organoids_only", False)
# leave-one-out over the FOCAD-only patients
for pid in KP.index[KP.group == "FOCAD_only"]:
    t1fit(KP.drop(index=pid), f"heldout_sanger[drop {pid}]", False)
# sensitivity: the first model of each patient (by model_id) instead of the same-patient mean
K1 = K.sort_index().drop_duplicates("patient_id")
t1fit(K1, "heldout_sanger[first model per patient]", False)

# secondary: all Sanger-source Project Score 2 screens with DepMap calls (overlap DepMap lines; technical check)
A = san.dropna(subset=["ModelID"]).groupby("ModelID").agg(PELO=("PELO", "mean"))
A["FOCAD_del"] = (cn["FOCAD"].reindex(A.index) < FOCAD_DEL).where(cn["FOCAD"].reindex(A.index).notna())
A["MSI_high"] = (sig["MSIScore"].reindex(A.index) >= MSI_HIGH).where(sig["MSIScore"].reindex(A.index).notna())
A["lineage"] = mt["OncotreeLineage"].reindex(A.index)
A = A.dropna(subset=["PELO", "FOCAD_del", "MSI_high"])
pid = mt["PatientID"].reindex(A.index)
A = A[~(pid.duplicated() & pid.notna())]   # one model per patient (first ModelID), as in 02_depmap.py
A["group"] = np.select([(A.FOCAD_del == 1) & (A.MSI_high == 0), (A.MSI_high == 1) & (A.FOCAD_del == 0),
                        (A.FOCAD_del == 1) & (A.MSI_high == 1)], ["FOCAD_only", "MSI_only", "both"], "neither")
log("all Sanger PS2 screens:", A.group.value_counts().to_dict())
t1fit(A, "ps2_all_sanger", False)
t1fit(A, "ps2_all_sanger[lineage]", True)

pd.DataFrame(rows).to_csv(RES / "sanger_contrasts.tsv", sep="\t", index=False, float_format="%.6g")
log("done")
