"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import pandas as pd

from common import AN, MIN_CELLS, MIN_UMIS, RES

N = {}


def r(x, d):
    return float(round(float(x), d))


def pct(x, d=0):
    v = round(100 * float(x), d)
    return int(v) if d == 0 else float(v)


# ---- lung atlas, donor-level comparisons
C = pd.read_csv(RES / "hlca_compare.tsv", sep="\t").set_index(["set", "metric"])
for key, s in [("kam", "Kaminski_2020"), ("ban", "Banovich_Kropski_2020"), ("main", "main_pooled"),
               ("ind", "indep_pooled")]:
    for m, mk in [("AF_MAPK10", "af"), ("F_MAPK10", "fib"), ("AF_COL1A1", "af_col1a1"),
                  ("F_COL1A1", "fib_col1a1"), ("cil_frac", "cilfrac")]:
        row = C.loc[(s, m)]
        N[f"{key}_{mk}_ratio"] = r(row.ratio, 2)
        N[f"{key}_{mk}_ratio_1"] = r(row.ratio, 1)
        N[f"{key}_{mk}_p"] = float(f"{row.mw_p:.2g}")
        N[f"{key}_{mk}_n_ipf"] = int(row.n_ipf)
        N[f"{key}_{mk}_n_ctl"] = int(row.n_ctl)
        N[f"{key}_{mk}_mean_ipf"] = r(row.mean_ipf, 0) if m != "cil_frac" else pct(row.mean_ipf, 1)
        N[f"{key}_{mk}_mean_ctl"] = r(row.mean_ctl, 0) if m != "cil_frac" else pct(row.mean_ctl, 1)
N["n_af_donors_total"] = int(C.loc[("main_pooled", "AF_MAPK10")].n_ipf + C.loc[("main_pooled", "AF_MAPK10")].n_ctl)
for s, k in [("Sheppard_2020", "shep"), ("Schiller_2020", "schi")]:
    N[f"{k}_af_ratio"] = r(C.loc[(s, "AF_MAPK10")].ratio, 2)
T = pd.read_csv(RES / "hlca_donors.tsv", sep="\t")
N["n_ind_ipf_donors"] = int(T[T.study.isin(["Misharin_Budinger_2018", "Sheppard_2020", "Schiller_2020"])
                              & (T.cond == "IPF")].shape[0])
N["n_ind_ctl_donors"] = int(T[T.study.isin(["Misharin_Budinger_2018", "Sheppard_2020", "Schiller_2020"])
                              & (T.cond == "Healthy")].shape[0])
N["n_main_ipf_donors"] = int(T[T.study.isin(["Kaminski_2020", "Banovich_Kropski_2020"]) & (T.cond == "IPF")].shape[0])
N["n_main_ctl_donors"] = int(T[T.study.isin(["Kaminski_2020", "Banovich_Kropski_2020"])
                               & (T.cond == "Healthy")].shape[0])
N["min_cells"] = MIN_CELLS
N["n_main_donors"] = N["n_main_ipf_donors"] + N["n_main_ctl_donors"]

# ---- where MAPK10 sits (two main studies, cells pooled)
CT = pd.read_csv(RES / "hlca_celltypes.tsv", sep="\t")
ct = CT[CT.set == "main"].set_index(["ct", "cond"])
for c, k in [("Multiciliated", "cil"), ("Alveolar fibroblasts", "af"), ("AT2", "at2")]:
    for cond in ["Healthy", "IPF"]:
        N[f"ct_{k}_{cond.lower()}_cpm"] = r(ct.loc[(c, cond)].mapk10_cpm, 0)
        N[f"ct_{k}_{cond.lower()}_share"] = pct(ct.loc[(c, cond)].umi_share, 0)
        N[f"ct_{k}_{cond.lower()}_share_1"] = pct(ct.loc[(c, cond)].umi_share, 1)
        N[f"ct_{k}_{cond.lower()}_n"] = int(ct.loc[(c, cond)].n)
N["ct_af_cell_ratio"] = r(ct.loc[("Alveolar fibroblasts", "IPF")].mapk10_cpm
                          / ct.loc[("Alveolar fibroblasts", "Healthy")].mapk10_cpm, 1)
N["ct_cil_cell_ratio"] = r(ct.loc[("Multiciliated", "IPF")].mapk10_cpm
                           / ct.loc[("Multiciliated", "Healthy")].mapk10_cpm, 1)

# ---- ambient RNA and cell-state checks
A = pd.read_csv(RES / "hlca_ambient.tsv", sep="\t")


def a(check, study, cond):
    return A[(A.check == check) & (A.study == study) & (A.cond == cond)].iloc[0]


for cond in ["Healthy", "IPF"]:
    lc = cond.lower()
    N[f"amb_kam_obs_{lc}"] = r(a("af_mapk10_observed", "Kaminski_2020", cond).value, 0)
    N[f"amb_kam_exp_{lc}"] = r(a("af_mapk10_ambient_expected", "Kaminski_2020", cond).value, 1)
    N[f"amb_kam_cil0_cpm_{lc}"] = r(a("af_cil0_cells_mapk10_cpm", "Kaminski_2020", cond).value, 0)
    N[f"amb_kam_cil0_n_{lc}"] = int(a("af_cil0_cells_n", "Kaminski_2020", cond).value)
    N[f"amb_ban_obs_{lc}"] = r(a("af_mapk10_observed", "Banovich_Kropski_2020", cond).value, 0)
    N[f"amb_ban_exp_{lc}"] = r(a("af_mapk10_ambient_expected", "Banovich_Kropski_2020", cond).value, 1)
    N[f"amb_ban_cil0_cpm_{lc}"] = r(a("af_cil0_cells_mapk10_cpm", "Banovich_Kropski_2020", cond).value, 0)
    N[f"amb_ban_cil0_n_{lc}"] = int(a("af_cil0_cells_n", "Banovich_Kropski_2020", cond).value)
    for s, k in [("Kaminski_2020", "kam"), ("Banovich_Kropski_2020", "ban")]:
        N[f"cthrc1neg_{k}_cpm_{lc}"] = r(a("af_cthrc1neg_cells_mapk10_cpm", s, cond).value, 0)
        N[f"cthrc1neg_{k}_n_{lc}"] = int(a("af_cthrc1neg_cells_n", s, cond).value)
for s, k in [("Kaminski_2020", "kam"), ("Banovich_Kropski_2020", "ban")]:
    raw, adj = a("af_log2_ipf_raw", s, "IPF-Healthy"), a("af_log2_ipf_ciladj", s, "IPF-Healthy")
    N[f"reg_{k}_raw"] = r(raw.value, 1)
    N[f"reg_{k}_raw_p"] = float(f"{raw.p:.2g}")
    N[f"reg_{k}_adj"] = r(adj.value, 1)
    N[f"reg_{k}_adj_p"] = float(f"{adj.p:.2g}")

# ---- bulk cohorts
B = pd.read_csv(RES / "bulk_mapk10.tsv", sep="\t")
for coh in ["GSE134692", "GSE53845", "GSE110147"]:
    x = B[(B.cohort == coh) & (B.gene == "MAPK10")].iloc[0]
    k = coh.lower()
    N[f"{k}_n_ipf"] = int(x.n_ipf)
    N[f"{k}_n_ctl"] = int(x.n_ctl)
    N[f"{k}_lfc"] = r(x.lfc, 2)
    N[f"{k}_welch_p"] = float(f"{x.welch_p:.1g}") if x.welch_p >= 1e-4 else 0.0001
    N[f"{k}_adj"] = r(x.ciladj_coef, 2)
    N[f"{k}_adj_p"] = float(f"{x.ciladj_p:.2g}") if x.ciladj_p >= 1e-4 else 0.0001
    N[f"{k}_r_cil"] = r(x.r_with_cil, 2)
    N[f"{k}_n_cil_genes"] = int(x.n_cil_genes)
N["bulk_lfc_min"] = r(B[B.gene == "MAPK10"].lfc.min(), 2)
N["bulk_lfc_max"] = r(B[B.gene == "MAPK10"].lfc.max(), 2)

# ---- mouse
M = pd.read_csv(RES / "mouse_mapk10.tsv", sep="\t").set_index(["dataset", "group"])
t10 = M.loc[("TMS_lung_10x", "fibroblasts")]
N["tms10x_fib_n"] = int(t10.n)
N["tms10x_fib_cpm"] = r(t10.mapk10_cpm, 1)
N["tms10x_max_count"] = int(t10.max_mapk10_count_dataset)
N["tms10x_fib_col1a1_cpm"] = r(t10.col1a1_cpm, 0)
ss2 = M.loc[("TMS_lung_SmartSeq2", "fibroblast of lung")]
N["tmsss2_fib_n"] = int(ss2.n)
N["tmsss2_fib_cpm"] = r(ss2.mapk10_cpm, 1)
N["tmsss2_fib_detect"] = pct(ss2.detect, 1)
mop = M.loc[("MOp_CGE_interneurons_10x", "GABAergic neuron")]
N["mop_n"] = int(mop.n)
N["mop_cpm"] = r(mop.mapk10_cpm, 0)
N["mop_detect"] = pct(mop.detect, 0)
S = pd.read_csv(RES / "tsukui_samples.tsv", sep="\t")
N["tsukui_fib_mapk10_max"] = r(S.fib_Mapk10_cpm.max(), 2)
N["tsukui_fib_mapk10_min"] = r(S.fib_Mapk10_cpm.min(), 0)
N["tsukui_n_fib_min"] = int(S.n_fib.min())
N["tsukui_n_fib_max"] = int(S.n_fib.max())
N["tsukui_n_fib_total"] = int(S.n_fib.sum())
N["tsukui_min_umis"] = MIN_UMIS
for g in ["Col1a1", "Cthrc1"]:
    for grp, k in [("untreated", "ut"), ("bleomycin", "bleo")]:
        v = S[S.group == grp][f"fib_{g}_cpm"].values
        N[f"tsukui_{g.lower()}_{k}_a"] = r(v[0], 0) if g == "Col1a1" else r(v[0], 1 if grp == "untreated" else 0)
        N[f"tsukui_{g.lower()}_{k}_b"] = r(v[1], 0) if g == "Col1a1" else r(v[1], 1 if grp == "untreated" else 0)
# human healthy alveolar fibroblasts in the two main studies (donor means)
N["human_healthy_af_min"] = r(min(C.loc[("Kaminski_2020", "AF_MAPK10")].mean_ctl,
                                  C.loc[("Banovich_Kropski_2020", "AF_MAPK10")].mean_ctl), 0)
N["human_healthy_af_max"] = r(max(C.loc[("Kaminski_2020", "AF_MAPK10")].mean_ctl,
                                  C.loc[("Banovich_Kropski_2020", "AF_MAPK10")].mean_ctl), 0)

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
