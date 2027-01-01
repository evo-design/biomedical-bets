#!/usr/bin/env python3
"""Write numbers.json (every number shown on the page) from results/*.tsv, and evaluate the five failure checks
(keys kill_K1_fires to kill_K5_fires; each is true when the claim fails that check; see README.md, Outputs).

    python 03_numbers.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
MIN_CM = 50


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


N = {}

# ------------------------------------------------------------------ current release
D = rd("ts_current_cm_by_donor.tsv").set_index("donor_id")
DA = rd("ts_current_cm_by_donor_assay.tsv")
cells = rd("ts_current_cells_by_donor_tissue.tsv")
t12 = DA[(DA.donor_id == "TSP12") & (DA.assay_group == "10x")].iloc[0]
oth = D.drop(index="TSP12")
ge50 = oth[oth.n_cm >= MIN_CM]
cur = {
    "n_cells_total": int(cells.n_cells.sum()),
    "n_donors": int(cells.donor_id.nunique()),
    "tsp12_n_cells": int(cells[cells.donor_id == "TSP12"].n_cells.sum()),
    "tsp12_tissues": sorted(cells[cells.donor_id == "TSP12"].tissue.unique().tolist()),
    "n_cm_total": int(D.n_cm.sum()),
    "tsp12_n_cm": int(D.loc["TSP12", "n_cm"]),
    "tsp12_share_cm": r(D.loc["TSP12", "n_cm"] / D.n_cm.sum()),
    "tsp12_share_cm_pct": r(100 * D.loc["TSP12", "n_cm"] / D.n_cm.sum(), 1),
    "cldn6_pos_cm_total": int(D.cldn6_pos.sum()),
    "tsp12_cldn6_pos_cm_all_assays": int(D.loc["TSP12", "cldn6_pos"]),
    "tsp12_share_cldn6_pos_cm_pct": r(100 * D.loc["TSP12", "cldn6_pos"] / D.cldn6_pos.sum(), 2),
    "tsp12_cm10x_n": int(t12.n_cm), "tsp12_cm10x_cldn6_pos": int(t12.cldn6_pos),
    "tsp12_cm10x_cldn6_frac": r(t12.cldn6_frac), "tsp12_cm10x_cldn6_pct": r(100 * t12.cldn6_frac, 2),
    "tsp12_cm10x_cldn6_ci": [r(t12.ci_lo), r(t12.ci_hi)],
    "other_donors_n": int(len(oth)), "other_n_cm": int(oth.n_cm.sum()), "other_cldn6_pos": int(oth.cldn6_pos.sum()),
    "other_donors": {d: {"n_cm": int(x.n_cm), "cldn6_pos": int(x.cldn6_pos)} for d, x in oth.iterrows()},
    "other_donors_ge50": int(len(ge50)),
    "other_ge50_max_frac": r(ge50.cldn6_frac.max()) if len(ge50) else None,
}
CT = rd("ts_current_celltypes.tsv")
ct12 = CT[CT.donor_id == "TSP12"]
cur["tsp12_hepatocyte_or_native_cells"] = int(ct12[ct12.cell_type.isin(["hepatocyte", "native cell"])].n_cells.sum())
cur["kill_K1_fires"] = bool((ge50.cldn6_frac >= 0.30).any() or (ge50.cldn6_frac >= 0.10).sum() >= 3)
N["current_release"] = cur

M = rd("ts_current_tsp12_cm10x_markers.tsv").iloc[0]
N["tsp12_cm10x_markers_pct"] = {g: r(100 * M[g], 1) for g in ["TNNI1", "TNNT2", "MYL7", "NPPA", "MYH1", "MYOD1",
                                                              "LIN28A", "LIN28B", "XIST", "DDX3Y", "KRT18", "KRT19",
                                                              "MDK"]}
SKEL = ["MYH1", "MYOD1"]
N["tsp12_cm10x_cta_npos"] = {k.replace("_npos", ""): int(v) for k, v in M.items()
                             if k.endswith("_npos") and k.replace("_npos", "") not in SKEL}
N["tsp12_cm10x_skeletal_npos"] = {g: int(M[f"{g}_npos"]) for g in SKEL}
N["tsp12_cm10x_n"] = int(M.n_cm10x)
N["tsp12_cm10x_cldn6_counts_median_pos"] = r(M.cldn6_counts_median_pos, 1)

# ------------------------------------------------------------------ troponin ratio
tro = {"tsp12": r(D.loc["TSP12", "TNNI1_over_TNNI3"], 1),
       "tsp12_TNNI1_cp10k": r(D.loc["TSP12", "TNNI1_cp10k"], 2), "tsp12_TNNI3_cp10k": r(D.loc["TSP12", "TNNI3_cp10k"], 2),
       "ts_other_ge50_max": r(ge50.TNNI1_over_TNNI3.max(), 4), "ts_other_ge50_n": int(len(ge50))}
R = rd("reference_cm_by_donor.tsv")
Rg = R[R.n_cm >= MIN_CM]
kan = Rg[Rg.dataset == "Kanemaru 2023"]
tro["kanemaru_n"] = int(len(kan))
tro["kanemaru_max"] = r(kan.TNNI1_over_TNNI3.max(), 4)
adult_other = pd.concat([ge50.TNNI1_over_TNNI3, kan.TNNI1_over_TNNI3])
tro["adult_ts_kan_n"] = int(len(adult_other))
tro["adult_ts_kan_max"] = r(adult_other.max(), 3)
tro["tsp12_over_adult_max"] = int(np.floor(D.loc["TSP12", "TNNI1_over_TNNI3"] / adult_other.max()))
RE = rd("reichart_troponin_by_disease_donor.tsv")
for lab, dis in [("reichart_normal", "normal"), ("reichart_dcm", "dilated cardiomyopathy")]:
    x = RE[RE.disease == dis]
    tro[f"{lab}_n"] = int(len(x))
    tro[f"{lab}_max"] = r(x.TNNI1_over_TNNI3.max(), 3)
    tro[f"{lab}_median"] = r(x.TNNI1_over_TNNI3.median(), 4)
dcm = RE[RE.disease == "dilated cardiomyopathy"]
tro["reichart_dcm_n_under18"] = int((~dcm.adult).sum())
tro["reichart_dcm_adult_n"] = int(dcm.adult.sum())
tro["reichart_dcm_adult_max"] = r(dcm[dcm.adult].TNNI1_over_TNNI3.max(), 3)
tro["reichart_dcm_under18_max"] = r(dcm[~dcm.adult].TNNI1_over_TNNI3.max(), 3)
tro["reichart_normal_all_adult"] = bool(RE[RE.disease == "normal"].adult.all())
dcm_max = RE[RE.disease == "dilated cardiomyopathy"].TNNI1_over_TNNI3.max()
nor_max = RE[RE.disease == "normal"].TNNI1_over_TNNI3.max()
tro["tsp12_over_dcm_max"] = int(np.floor(D.loc["TSP12", "TNNI1_over_TNNI3"] / dcm_max))
tro["dcm_max_over_normal_max"] = r(dcm_max / nor_max, 1)
F = rd("fetal_cm_by_stage.tsv").sort_values("week")
tro["fetal"] = {f"week_{int(x.week)}": {"n_cm": int(x.n_cm), "ratio": r(x.TNNI1_over_TNNI3, 2),
                                        "cldn6_pct": r(100 * x.cldn6_frac, 1)} for _, x in F.iterrows()}
tro["fetal_weeks"] = [int(w) for w in F.week]
tro["fetal_min"] = r(F.TNNI1_over_TNNI3.min(), 2)
tro["fetal_max"] = r(F.TNNI1_over_TNNI3.max(), 2)
tro["kill_K4_fires"] = bool(D.loc["TSP12", "TNNI1_over_TNNI3"] < 10 * adult_other.max())
N["troponin"] = tro

# ------------------------------------------------------------------ reference datasets
P = rd("reference_cm_pooled.tsv")
# Litvinukova 2020 and Kanemaru 2023 (two Heart Cell Atlas releases) share donors; `person` (02_summarize.py) counts
# each donor once. Cardiomyocyte totals are given per dataset only, since a pooled total would count shared donors twice.
pm = Rg.groupby("person").cldn6_frac.max()          # each donor at its highest value
ref = {"n_datasets": int(len(P)), "n_donors_ge50": int(Rg.person.nunique()), "n_profiles_ge50": int(len(Rg)),
       "n_donors_in_two_datasets": int((Rg.groupby("person").size() > 1).sum()),
       "max_donor_frac_pct": r(100 * Rg.cldn6_frac.max(), 2),
       "max_donor": f"{Rg.loc[Rg.cldn6_frac.idxmax(), 'dataset']} {Rg.loc[Rg.cldn6_frac.idxmax(), 'donor_id']}",
       "pooled": {x.dataset: {"n_cm": int(x.n_cm), "cldn6_pos": int(x.cldn6_pos), "pct": r(100 * x.cldn6_frac, 2),
                              "n_donors_ge50": int(x.n_donors_ge50)} for _, x in P.iterrows()},
       "pooled_pct_min": r(100 * P.cldn6_frac.min(), 2), "pooled_pct_max": r(100 * P.cldn6_frac.max(), 2),
       "donors_ge10pct": int((pm >= 0.10).sum()), "donors_ge30pct": int((pm >= 0.30).sum())}
ref["kill_K2_fires"] = bool(ref["donors_ge30pct"] > 0 or ref["donors_ge10pct"] >= 3)
ref["tsp12_over_ref_max"] = int(np.floor(t12.cldn6_frac / Rg.cldn6_frac.max()))
W = rd("kanemaru_wholecell.tsv").iloc[0]
ref["kanemaru_wholecell"] = {k: int(v) for k, v in W.items()}
N["reference"] = ref

# ------------------------------------------------------------------ GTEx
C = rd("gtex_calibration.tsv")
c6 = C[(C.target == "CLDN6") & (C.role == "target")].iloc[0]
cal = C[(C.target == "CLDN6") & (C.role == "calibration")]
calmax = cal[["tpm_lv", "tpm_aa"]].max(axis=1)
g = {"cldn6_lv": r(c6.tpm_lv), "cldn6_aa": r(c6.tpm_aa),
     "calib_n": int(len(cal)), "calib_ge1": int((calmax >= 1).sum()),
     "calib_min_tpm": r(calmax.min(), 1), "calib_max_tpm": r(calmax.max(), 0),
     "calib_genes": cal.symbol.tolist()}
g["kill_K3_fires"] = bool(max(c6.tpm_lv, c6.tpm_aa) >= 1 and g["calib_ge1"] >= 8)
N["gtex"] = g

# ------------------------------------------------------------------ five targets
T = rd("targets.tsv")
N["targets"] = {x.target: {"tsp12_current_pct": r(100 * x.tsp12_cm10x_frac_current, 1),
                           "tsp12_v1_pct": r(100 * x.tsp12_cm10x_frac_v1, 1),
                           "ref_max_donor_pct": r(100 * x.ref_max_donor_frac, 2),
                           "gtex_lv": r(x.gtex_lv, 3), "gtex_aa": r(x.gtex_aa, 3),
                           "calib_ge1": int(x.n_calib_ge1tpm),
                           "calib_ge1_current": int(x.n_calib_ge1tpm_current)} for _, x in T.iterrows()}
N["targets_ref_max_pct_max"] = r(100 * T.ref_max_donor_frac.max(), 2)
N["targets_gtex_max"] = r(T[["gtex_lv", "gtex_aa"]].max().max(), 2)
N["targets_calib_ge1_min"] = int(T.n_calib_ge1tpm.min())

# ------------------------------------------------------------------ release 1 (TSP12)
V = rd("ts_v1_tsp12_summary.tsv").iloc[0]
N["release1"] = {"n_cells": int(V.n_cells), "tissues": V.tissues, "n_fe": int(V.n_fe), "n_cm": int(V.n_cm),
                 "cldn6_pos_cm": int(V.cldn6_pos_cm), "cldn6_pct_cm": r(100 * V.cldn6_pos_cm / V.n_cm, 1),
                 "n_cm10x": int(V.n_cm10x),
                 "ss2_cm": f"{int(V.ss2_cm_cldn6)}/{int(V.ss2_cm_n)}", "ss2_cm_cldn6": int(V.ss2_cm_cldn6),
                 "ss2_cm_n": int(V.ss2_cm_n), "ss2_other_cldn6": int(V.ss2_other_cldn6),
                 "ss2_other_n": int(V.ss2_other_n), "ss2_other_afp": int(V.ss2_other_afp),
                 "ss2_fe_n": int(V.ss2_fe_n), "ss2_fe_cldn6": int(V.ss2_fe_cldn6),
                 "atria_n": int(V.cm10x_atria_n), "atria_cldn6_pct": r(100 * V.cm10x_atria_cldn6_frac, 1),
                 "ventricle_n": int(V.cm10x_ventricle_n),
                 "ventricle_cldn6_pct": r(100 * V.cm10x_ventricle_cldn6_frac, 1)}
A = rd("ambient_summary.tsv").iloc[0]
N["ambient"] = {"n_source": int(A.n_source), "n_hepatic": int(A.n_hepatic), "n_fe10x": int(A.n_fe10x),
                "n_cm10x": int(A.n_cm10x), "n_endo10x": int(A.n_endo10x), "rho": r(A.rho_source_cm, 2),
                "hep_cm_pct": [r(100 * A.hep_r_cm_min, 1), r(100 * A.hep_r_cm_max, 1)],
                "hep_endo_pct": [r(100 * A.hep_r_endo_min, 1), r(100 * A.hep_r_endo_max, 1)],
                "cldn6_cm_pct": r(100 * A.cldn6_r_cm, 0), "cldn6_endo_pct": r(100 * A.cldn6_r_endo, 0),
                "cldn6_over_hep_max": r(A.cldn6_over_hep_max, 0)}
S = rd("ambient_source_genes.tsv").set_index("symbol")
N["ambient"]["afp_class"] = S.loc["AFP", "class"]          # AFP is one of the secreted liver transcripts
N["ambient"]["afp_cm_pct"] = r(100 * S.loc["AFP", "r_cm"], 1)
N["ambient"]["afp_endo_pct"] = r(100 * S.loc["AFP", "r_endo"], 1)
N["ambient"]["kill_K5_fires"] = bool(A.cldn6_r_cm <= A.hep_r_cm_max)

(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print("failure checks:", {k: v for sec in N.values() if isinstance(sec, dict) for k, v in sec.items() if k.startswith("kill")})
print("03_numbers.py: wrote numbers.json")
