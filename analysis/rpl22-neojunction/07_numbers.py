#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (rounded as displayed), from results/ only."""
import json

import numpy as np
import polars as pl

from rpl import HERE, RES

rd = lambda name: pl.read_csv(RES / name, separator="\t")
pct = lambda x, d=1: round(100 * float(x), d)
N = {}

# ---------- informative counts (GTEx tissues, TCGA projects) ----------
gc = rd("group_counts.tsv")


def cnt(source, group, D, m=300):
    r = gc.filter((pl.col("source") == source) & (pl.col("group") == group) & (pl.col("D_def") == D)
                  & (pl.col("min_depth") == m))
    if r.height != 1:
        raise SystemExit(f"missing row {source} {group} {D} {m}")
    r = r.row(0, named=True)
    return dict(n_pos=r["n_pos"], n_inf=r["n_inf"], pct=pct(r["frac"]), lo=pct(r["lo95"]), hi=pct(r["hi95"]),
                pooled_pct=pct(r["pooled_psi"], 2), exp_pos=round(r["exp_pos_homog"], 2),
                pos_c_min=r["pos_c_min"], pos_c_max=r["pos_c_max"], pos_tot_max=r["pos_tot_max"],
                frac_c_ge1=pct(r["n_c_ge1"] / r["n_inf"], 0))


LCL, SKIN, FIB, CML = ("Cells - EBV-transformed lymphocytes", "Skin - Sun Exposed (Lower leg)",
                       "Cells - Cultured fibroblasts", "Cells - Leukemia cell line (CML)")
groups = {"lcl": ("GTEx", LCL), "skin": ("GTEx", SKIN), "fibroblasts": ("GTEx", FIB), "cml_line": ("GTEx", CML),
          "gtex_normal": ("GTEx", "ALL_GTEx_normal"), "gtex_incl_cml": ("GTEx", "ALL_GTEx_incl_CML"),
          "stad": ("TCGA", "STAD"), "ov": ("TCGA", "OV"), "tcga": ("TCGA", "ALL_TCGA")}
for D in ("D_donor", "D_canon", "D_proj", "D_accC"):
    N[f"inf_{D}"] = {k: cnt(s, g, D) for k, (s, g) in groups.items()}
# skin not exposed to sun, for comparison with the sun-exposed skin of the main table
N["inf_skin_not_sun_D_donor"] = cnt("GTEx", "Skin - Not Sun Exposed (Suprapubic)", "D_donor")
N["inf_depth1000_D_donor"] = {k: cnt(s, g, "D_donor", 1000) for k, (s, g) in groups.items()
                              if k in ("gtex_incl_cml", "gtex_normal", "tcga")}
N["inf_depth_sensitivity_D_donor"] = {f"{k}_{m}": cnt(s, g, "D_donor", m) for m in (200, 500)
                                      for k, (s, g) in groups.items() if k in ("lcl", "skin", "stad", "ov",
                                                                               "gtex_normal", "tcga")}
N["inf_matched_D_donor"] = {"gtex_2x76_normal": cnt("GTEx_2x76", "ALL_GTEx_normal", "D_donor"),
                            "gtex_2x76_lcl": cnt("GTEx_2x76", LCL, "D_donor"),
                            "gtex_2x76_skin": cnt("GTEx_2x76", SKIN, "D_donor"),
                            "tcga_2x75": cnt("TCGA_2x75", "ALL_TCGA", "D_donor")}
N["inf_matched500_D_donor"] = {"gtex_2x76_normal": cnt("GTEx_2x76", "ALL_GTEx_normal", "D_donor", 500),
                               "tcga_2x75": cnt("TCGA_2x75", "ALL_TCGA", "D_donor", 500)}
# two-sided Fisher exact test, normal vs tumour informative-positive counts at the same read length
from scipy.stats import fisher_exact
for key in ("inf_matched_D_donor", "inf_matched500_D_donor"):
    g, t = N[key]["gtex_2x76_normal"], N[key]["tcga_2x75"]
    N[key]["fisher_p"] = round(float(fisher_exact([[g["n_pos"], g["n_inf"] - g["n_pos"]],
                                                    [t["n_pos"], t["n_inf"] - t["n_pos"]]])[1]), 2)
N["inf_matched_D_canon"] = {"gtex_2x76_normal": cnt("GTEx_2x76", "ALL_GTEx_normal", "D_canon"),
                            "tcga_2x75": cnt("TCGA_2x75", "ALL_TCGA", "D_canon")}
# robustness rule: LCL and skin point estimates >= OV, and their CIs overlap the OV or STAD CI, under every definition
ok = []
for D in ("D_donor", "D_canon", "D_proj", "D_accC"):
    x = N[f"inf_{D}"]
    for k in ("lcl", "skin"):
        overl = any(x[k]["lo"] <= x[t]["hi"] and x[t]["lo"] <= x[k]["hi"] for t in ("ov", "stad"))
        ok.append(x[k]["pct"] >= x["ov"]["pct"] and overl)
N["robust_all_definitions"] = bool(all(ok))

pos = rd("positives.tsv").filter((pl.col("source") == "GTEx") & (pl.col("D_def") == "D_donor") & (pl.col("group") != CML))
N["gtex_normal_positives"] = dict(n=pos.height, c_min=int(pos["c"].min()), c_max=int(pos["c"].max()),
                                  tot_min=int(pos["tot"].min()), tot_max=int(pos["tot"].max()))
posall = rd("positives.tsv").filter(pl.col("D_def") == "D_donor")
N["all_positives_tot_max"] = int(posall["tot"].max())

lc = rd("lcl_centre.tsv").row(0, named=True)
N["lcl_centre"] = dict(n_inf=lc["n_inf_total"], n_largest=lc["n_largest_centre"], n_pos=lc["n_pos_total"],
                       p=round(lc["p_all_pos_in_largest_centre"], 2))

# ---------- Kwok's rule read literally ----------
lit = rd("literal_rule.tsv").filter(pl.col("group") == "ALL")
L = {}
for r in lit.iter_rows(named=True):
    L[f"{r['source']}|{r['rule']}"] = dict(n=r["n"], n_pos=r["n_pos"], pct=pct(r["n_pos"] / r["n"], 1),
                                           pct3=pct(r["n_pos"] / r["n"], 3), median_tot=int(r["median_tot"]),
                                           n_tot_lt100=r["n_tot_lt100"], pct_tot_lt100=pct(r["n_tot_lt100"] / r["n"], 0),
                                           n_tot_ge300=r["n_tot_ge300"], pct_tot_ge300=pct(r["n_tot_ge300"] / r["n"], 1))
N["literal_rule"] = L
db = rd("depth_bins.tsv")
N["depth_bins"] = {f"{r['source']}|{r['depth_bin']}": dict(n=r["n"], n_pos=r["n_pos"],
                                                            pct=None if r["frac"] is None else pct(r["frac"], 1),
                                                            pooled_pct=pct(r["pooled_psi"], 2))
                   for r in db.iter_rows(named=True)}

# ---------- pooled usage by tissue and project ----------
g76 = rd("gtex_tissue_pooled_2x76.tsv").filter((pl.col("n") >= 10) & ~pl.col("cancer_line"))
N["gtex_2x76_tissues"] = dict(n_tissues=g76.height, min_pct=pct(g76["pooled_psi"].min(), 2),
                              max_pct=pct(g76["pooled_psi"].max(), 2),
                              min_tissue=g76.sort("pooled_psi")["SMTSD"][0], max_tissue=g76.sort("pooled_psi")["SMTSD"][-1],
                              lcl_pct=pct(g76.filter(pl.col("SMTSD") == LCL)["pooled_psi"][0], 2),
                              skin_pct=pct(g76.filter(pl.col("SMTSD") == SKIN)["pooled_psi"][0], 2),
                              skin_not_sun_pct=pct(g76.filter(pl.col("SMTSD") == "Skin - Not Sun Exposed (Suprapubic)")
                                                   ["pooled_psi"][0], 2),
                              fib_pct=pct(g76.filter(pl.col("SMTSD") == FIB)["pooled_psi"][0], 2),
                              n_samples=int(g76["n"].sum()))
tpc = rd("tcga_project_by_readlength.tsv")
t75 = tpc.filter(pl.col("rl_class") == "2x75/2x76")
t48 = tpc.filter(pl.col("rl_class") == "2x48/2x50")
N["tcga_2x75_projects"] = dict(n=t75.height, projects=",".join(t75["project"].to_list()),
                               min_pct=pct(t75["pooled_psi"].min(), 2), max_pct=pct(t75["pooled_psi"].max(), 2),
                               median_canon_min=int(t75["median_canon"].min()), median_canon_max=int(t75["median_canon"].max()))
N["tcga_2x48_projects"] = dict(n=t48.height, min_pct=pct(t48["pooled_psi"].min(), 1), max_pct=pct(t48["pooled_psi"].max(), 1),
                               median_pct=pct(t48["pooled_psi"].median(), 1),
                               median_canon_min=int(t48["median_canon"].min()), median_canon_max=int(t48["median_canon"].max()))
t76 = tpc.filter(pl.col("rl_class") == "1x76")
N["tcga_1x76_groups"] = dict(n=t76.height, min_pct=pct(t76["pooled_psi"].min(), 2), max_pct=pct(t76["pooled_psi"].max(), 2))
mt = rd("tumour_vs_gtex_matched.tsv")
N["matched_tissue"] = {r["project"]: dict(n_T=r["n_T"], n_N=r["n_N"], psi_T=pct(r["psi_T"], 2), psi_N=pct(r["psi_N"], 2),
                                          ratio=round(r["ratio"], 2), lo=round(2 ** r["lo95"], 2),
                                          hi=round(2 ** r["hi95"], 2), n_tissues=r["n_tissues"])
                       for r in mt.iter_rows(named=True)}
tis = mt.filter(pl.col("project") != "ALL_2x75")
N["matched_tissue_range"] = dict(min=round(tis["ratio"].min(), 1), max=round(tis["ratio"].max(), 1))
gr = rd("gtex_by_readlength.tsv")
grd = {r["read_length"]: r for r in gr.iter_rows(named=True)}
N["gtex_long_reads"] = dict(n=grd["500"]["n"], n_tissues=grd["500"]["n_tissues"], pct=pct(grd["500"]["pooled_psi"], 3),
                            obs_over_exp=round(grd["500"]["obs_over_exp"], 2),
                            fold_lower=round(1 / grd["500"]["obs_over_exp"], 0),
                            n_202=grd["202"]["n"], pct_202=pct(grd["202"]["pooled_psi"], 3),
                            n_152=grd["152"]["n"], pct_152=pct(grd["152"]["pooled_psi"], 2),
                            all_long_n=grd["202+500"]["n"], all_long_obs_over_exp=round(grd["202+500"]["obs_over_exp"], 2))

# ---------- TCGA tumour vs adjacent normal ----------
tn = rd("tcga_tumour_vs_normal.tsv")
for scope in ("all", "matched"):
    s = tn.filter(pl.col("scope") == scope)
    exc = s.filter(~pl.col("includes_parity"))
    low = s.filter(pl.col("includes_parity") & (pl.col("c_N") <= 5))   # few NJ reads in adjacent normal tissue
    N[f"tn_{scope}"] = dict(n_projects=s.height, n_parity=int(s["includes_parity"].sum()),
                            n_parity_low_normal_nj=low.height,
                            low_normal_nj_min=int(low["c_N"].min()) if low.height else None,
                            low_normal_nj_max=int(low["c_N"].max()) if low.height else None,
                            n_tumour_higher_point=int((s["log2_T_over_N"] > 0).sum()),
                            exceptions={r["project"]: dict(log2=round(r["log2_T_over_N"], 2), lo=round(r["lo95"], 2),
                                                           hi=round(r["hi95"], 2), fold=round(2 ** r["log2_T_over_N"], 1),
                                                           fold_lo=round(2 ** r["lo95"], 2), fold_hi=round(2 ** r["hi95"], 2))
                                        for r in exc.iter_rows(named=True)})

# ---------- SRA ----------
st = rd("sra_test.tsv")
S = {}
for r in st.iter_rows(named=True):
    S[f"{r['cls']}|{r['part']}"] = dict(n_inf=r["n_inf"], n_pos=r["n_pos"], pct=pct(r["frac"], 2) if r["frac"] is not None else None,
                                        pct1=pct(r["frac"], 1) if r["frac"] is not None else None,
                                        lo=pct(r["lo95"], 3), hi=pct(r["hi95"], 3), studies=r["pos_studies"],
                                        max_one_study=r["max_pos_one_study"])
N["sra_counts"] = rd("sra_counts.tsv").to_dicts()[0]
N["sra_test"] = S
ppn, can = S["PPN|all"], S["cancer_or_line|all"]
N["sra_test"]["ppn_long_share_pct"] = pct(S["PPN|mate>=81"]["n_inf"] / ppn["n_inf"], 1)
N["sra_test"]["cancer_long_share_pct"] = pct(S["cancer_or_line|mate>=81"]["n_inf"] / can["n_inf"], 1)
N["sra_test"]["ppn_lower_bound_gt_1pct"] = bool(ppn["lo"] > 1.0)
pb = rd("sra_pooled_by_length.tsv")
allr = pb.filter(pl.col("scope") == "all")
# shares from the read sums (the pooled_psi column is stored to 6 decimals, too coarse to round again)
exact = lambda r: r["c"] / (r["c"] + r["canon"])
N["sra_pooled_all_runs"] = {r["rlbin"]: dict(pct=pct(exact(r), 3), pct2=pct(exact(r), 2),
                                              runs=r["runs"], median_canon=r["median_canon"]) for r in allr.iter_rows(named=True)}
a = N["sra_pooled_all_runs"]
N["sra_fold_41_55_over_81_110"] = round(float(allr.filter(pl.col("rlbin") == "41-55")["pooled_psi"][0]
                                              / allr.filter(pl.col("rlbin") == "81-110")["pooled_psi"][0]), 0)
cl = pb.filter(pl.col("scope") == "test_runs")
ratios = {}
for b in ("41-55", "56-80", "81-110", ">110", "<=40"):
    p_ = cl.filter((pl.col("cls") == "PPN") & (pl.col("rlbin") == b))["pooled_psi"][0]
    c_ = cl.filter((pl.col("cls") == "cancer_or_line") & (pl.col("rlbin") == b))["pooled_psi"][0]
    ratios[b] = dict(ppn_pct=pct(p_, 3), cancer_pct=pct(c_, 3), ppn_pct2=pct(p_, 2), cancer_pct2=pct(c_, 2),
                     ratio=round(p_ / c_, 2))
N["sra_class_by_length"] = ratios
rr = [ratios[b]["ratio"] for b in ("41-55", "56-80", "81-110", ">110")]
N["sra_ratio_range_ge41"] = dict(min=round(min(rr), 2), max=round(max(rr), 2))
ls = rd("sra_lcl_skin.tsv").filter(pl.col("min_depth") == 300)
LS = {}
for r in ls.iter_rows(named=True):
    LS[f"{r['group']}|{r['D_def']}"] = dict(n_inf=r["n_inf"], n_pos=r["n_pos"], pct=pct(r["frac"]), lo=pct(r["lo95"]),
                                            hi=pct(r["hi95"]), pooled_pct=pct(r["pooled_psi"], 2),
                                            studies=r["n_studies_in_set"], runs=r["n_runs_in_set"])
N["sra_lcl_skin"] = LS
mb = rd("sra_lcl_skin_by_mate.tsv")
MB = {}
for r in mb.iter_rows(named=True):
    MB.setdefault(f"{r['group']}|{r['D_def']}", {})[r["part"]] = r
N["sra_lcl_skin_mates"] = {k: dict(n_inf=sum(x["n_inf"] for x in v.values()), n_ge81=v["mate>=81"]["n_inf"],
                                   n_lt81=v["mate<81"]["n_inf"], n_unknown=v["mate_unknown"]["n_inf"],
                                   pos_ge81=v["mate>=81"]["n_pos"], pos_lt81=v["mate<81"]["n_pos"],
                                   pct_ge81=pct(v["mate>=81"]["n_inf"] / sum(x["n_inf"] for x in v.values()), 0))
                           for k, v in MB.items()}
g = LS["LCL_GEUVADIS_ERP001942|D_donor"]
gl = N["inf_D_donor"]["lcl"]
N["geuvadis_replicates"] = bool(g["pct"] >= 2.0 and g["lo"] <= gl["hi"] and gl["lo"] <= g["hi"])

# ---------- genome copies and protein ----------
kc = rd("junction_kmer_copies.tsv")
N["kmer_copies"] = {f"{r['kind']}_{r['kmer_len']}": dict(n=r["n_copies"], pp=r["n_in_processed_pseudogene"])
                    for r in kc.iter_rows(named=True)}
pr = rd("nj_protein.tsv").row(0, named=True)
N["protein"] = dict(length=pr["protein_length_canonical"], deleted=pr["deleted_positions"], residues=pr["deleted_residues"],
                    exon3_first6=pr["exon3_first6"])

N["parameters"] = dict(min_depth=300, psi_cut_pct=1, expected_reads_at_1pct=3, bootstrap=2000)


# GTEx donors behind the informative and positive normal samples
gd = rd("gtex_informative_donors.tsv")
N["gtex_informative_donors"] = {f"{r['scope']}_{r['min_depth']}": {k: int(r[k]) for k in
                                ("n_inf", "n_inf_donors", "n_pos", "n_pos_donors")} for r in gd.iter_rows(named=True)}


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in sorted(x.items())}
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


json.dump(clean(N), open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(clean(N), indent=1, sort_keys=True)[:6000])
