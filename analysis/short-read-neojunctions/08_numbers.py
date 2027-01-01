#!/usr/bin/env python3
"""Collect the displayed numbers into numbers.json (rounding done here, from results/ only)."""
import json

import polars as pl

from srn import HERE, RES, write_json


def r(x, n=2):
    return None if x is None else round(float(x), n)


def pct(x, n=2):
    return None if x is None else round(100 * float(x), n)


tc = json.load(open(RES / "tcga_summary.json"))
sr = json.load(open(RES / "sra_summary.json"))
jl = json.load(open(RES / "junction_loss_summary.json"))
G = pl.read_csv(RES / "tcga_groups.tsv", separator="\t")
C = pl.read_csv(RES / "tcga_contrasts.tsv", separator="\t")
P = pl.read_csv(RES / "sra_pooled.tsv", separator="\t")
B = pl.read_csv(RES / "sra_dose_response.tsv", separator="\t")
K = pl.read_csv(RES / "kmer_centred_copies.tsv", separator="\t")
F = pl.read_csv(RES / "kmer_fraction.tsv", separator="\t")
H = pl.read_csv(RES / "kmer_hits.tsv", separator="\t")
L = pl.read_csv(RES / "junction_loss.tsv", separator="\t")
GS = pl.read_csv(RES / "gene_set.tsv", separator="\t")
PR = pl.read_csv(RES / "tcga_rule1pct_by_project.tsv", separator="\t")

g = {row["grp"]: row for row in G.iter_rows(named=True)}
n = {}

# ---------------- TCGA
ia = tc["inf_all"]
n["tcga"] = dict(
    n_primary=ia["n_tumours"], n_inf=ia["n_inf"], n_inf_long=ia["n_inf_long"], pct_inf_long=r(ia["pct_inf_long"], 1),
    n_inf_short=ia["n_inf"] - ia["n_inf_long"], n_inf_unc_2x48=ia["n_inf_by_grp"]["UNC 2x48/2x50"],
    n_unc_2x48=g["UNC 2x48/2x50"]["n"],
    n_inf_gbm=ia["n_inf_by_grp"]["Broad GBM 2x76"], n_gbm=g["Broad GBM 2x76"]["n"],
    n_pos=ia["n_pos"], n_pos_short=ia["n_pos_short"], n_pos_long=ia["n_pos_long"],
    n_cases=tc["inf_case_rep"]["n_tumours"], n_inf_cases=tc["inf_case_rep"]["n_inf"],
    n_projects=tc["projects"]["n"], n_projects_long=tc["projects"]["n_any_long"],
    n_projects_short=tc["projects"]["n_mostly_short"],
    pct_short_tumours=r(100 * (g["UNC 2x48/2x50"]["n"] + g["BCGSC STAD 2x50"]["n"] + g["BCGSC LAML 2x50"]["n"]
                               + g["UNC 1x76"]["n"]) / ia["n_tumours"], 0),
)
n["tcga_groups"] = {k: dict(n=v["n"], median_J2=int(float(v["median_J2"]) + 0.5), median_J1=r(v["median_J1"], 0),
                            median_J2_over_J1=r(v["median_J2_over_J1"], 3), nj_psi_pct=pct(v["pooled_nj_psi"], 2),
                            nj_reads=v["nj_reads"], n_inf=v["n_inf"], pct_inf=r(v["pct_inf"], 1), n_pos=v["n_pos"],
                            r7nov_psi_pct=pct(v["pooled_r7nov_psi"], 1), mean_R7e1=r(v["mean_R7e1"], 1))
                    for k, v in g.items()}
c = tc["contrasts"]
cu, cs = c["UNC COAD/READ/UCEC 1x76 vs 2x48"], c["BCGSC STAD (centre 13) 2x75 vs 2x50"]
n["tcga_contrast"] = dict(
    unc_n_long=cu["n_long"], unc_n_short=cu["n_short"], unc_long=r(cu["median_long"], 3), unc_short=r(cu["median_short"], 4),
    unc_fold=r(cu["fold"], 0), unc_p=float(f"{cu['p_one_sided']:.1e}"),
    stad_n_long=cs["n_long"], stad_n_short=cs["n_short"], stad_long=r(cs["median_long"], 3),
    stad_short=r(cs["median_short"], 3), stad_fold=r(cs["fold"], 1), stad_p=float(f"{cs['p_one_sided']:.1e}"),
    gbm=r(g["Broad GBM 2x76"]["median_J2_over_J1"], 3))
w = tc["within"]
n["tcga_within_psi"] = {k: dict(n=v["n"], nj=v["nj"], psi_pct=pct(v["pooled_nj_psi"], 2)) for k, v in w.items()}
ru = tc["rule1pct"]
n["rule1pct"] = dict(n_short_groups=ru["n_short_groups"], n_short_ge10=ru["n_short_ge10"],
                     short_median=r(ru["short_median"], 0), short_min=r(ru["short_min"], 1), short_max=r(ru["short_max"], 0),
                     n_long_groups=ru["n_long_groups"], n_long_ge10=ru["n_long_ge10"], long_min=r(ru["long_min"], 1),
                     long_max=r(ru["long_max"], 1),
                     pct_all_short=r(100 * ru["all_short"]["k"] / ru["all_short"]["n"], 0),
                     pct_all_long=r(100 * ru["all_long"]["k"] / ru["all_long"]["n"], 1),
                     dep={c.replace("/", "_"): dict(n=v["n"], k=v["k"], pct=r(100 * v["k"] / v["n"], 1))
                          for c, v in ru["depth_matched"].items()})
k12 = tc["kwok12"]
n["kwok12"] = dict(k12, pct_2x48_50=r(100 * k12["n_2x48_50"] / k12["n"], 0))
n["rpl7_tcga"] = dict(n_pos=tc["r7"]["n_pos"], n_pos_long=tc["r7"]["n_pos_long"], n_inf=tc["r7"]["n_inf"],
                      n_inf_long=tc["r7"]["n_inf_long"],
                      bcgsc_mean_e1=r(g["BCGSC OV/ESCA 2x75"]["mean_R7e1"], 0), gbm_mean_e1=r(g["Broad GBM 2x76"]["mean_R7e1"], 1))

# ---------------- SRA panel (primary test)
pt = sr["panel_test"]
pp = {row["rl"]: row for row in P.filter(pl.col("set") == "panel").iter_rows(named=True)}
n["sra_panel"] = dict(
    runs=sr["panel_size"]["runs"], studies=sr["panel_size"]["studies"],
    studies_jx=sr["panel_size"]["studies_with_junction_reads"],
    n_short=pt["n_le52"], n_long=pt["n_ge75"], n_short_zero=pt["n_le52_zero"], med_short=r(pt["median_le52"], 3),
    med_long=r(pt["median_ge75"], 2), p=float(f"{pt['p']:.1e}"),
    within_n=sr["within_study_n"], within_rise=sr["within_study_n_rise"],
    psi_short_pct=pct(pp["le52"]["nj_psi"], 2), psi_long_pct=pct(pp["ge75"]["nj_psi"], 3),
    nj_short=pp["le52"]["NJ"], nj_long=pp["ge75"]["NJ"], studies_short=pp["le52"]["studies"],
    studies_long=pp["ge75"]["studies"], runs_short=pp["le52"]["runs"], runs_long=pp["ge75"]["runs"],
    psi_fold=r(pp["le52"]["nj_psi"] / pp["ge75"]["nj_psi"], 0),
    r7_e1_int_short=r(pp["le52"]["r7e1_over_int"], 3), r7_e1_int_long=r(pp["ge75"]["r7e1_over_int"], 2),
    r7_psi_short_pct=pct(pp["le52"]["r7nov_psi"], 2), r7_psi_long_pct=pct(pp["ge75"]["r7nov_psi"], 2))
pd_ = sr["panel_test_disjoint"]
n["sra_panel"].update(disjoint_n_short=pd_["n_le52"], disjoint_n_long=pd_["n_ge75"], disjoint_p=float(f"{pd_['p']:.1e}"),
                      disjoint_left_out=pd_["left_out"])
n["sra_all_disjoint"] = dict(n_short=sr["all_other_test_disjoint"]["n_le52"], n_long=sr["all_other_test_disjoint"]["n_ge75"],
                             n_left_out=sr["all_other_test_disjoint"]["n_left_out"], z=r(sr["all_other_test_disjoint"]["z"], 0))
ao = sr["all_other_test"]
n["sra_all"] = dict(n_short=ao["n_le52"], n_long=ao["n_ge75"], med_short=r(ao["median_le52"], 3),
                    med_long=r(ao["median_ge75"], 2), z=r(ao["z"], 0), n_short_zero=ao["n_le52_zero"],
                    runs=int(B["runs"].sum()))
b = {row["bin"]: row for row in B.iter_rows(named=True)}
n["dose"] = {k: dict(runs=v["runs"], median=r(v["median"], 2), nj_psi_pct=pct(v["nj_psi"], 3),
                     pooled_j2_j1=r(v["pooled_j2_over_j1"], 3), n_inf=v["n_inf"], n_inf_pos1=v["n_inf_pos1"],
                     pct_inf_pos1=r(100 * v["n_inf_pos1"] / v["n_inf"], 2) if v["n_inf"] else None,
                     n_j1=v["n_j1"], n_j1_rule1=v["n_j1_rule1"],
                     pct_j1_rule1=r(100 * v["n_j1_rule1"] / v["n_j1"], 2) if v["n_j1"] else None,
                     r7e1_j1=r(v["r7e1_over_j1"], 3), r7nov_psi_pct=pct(v["r7nov_psi"], 3),
                     nj_j1=v["nj_over_j1"], r7nov_j1=v["r7nov_over_j1"])
             for k, v in b.items()}
n["dose_summary"] = dict(
    j2_step=r(b["81-100"]["median"] / b["75-80"]["median"], 0),
    r7_step=r(b["81-100"]["r7e1_over_j1"] / b["75-80"]["r7e1_over_j1"], 0),
    psi_fold_7580_vs_81100=r(b["75-80"]["nj_psi"] / b["81-100"]["nj_psi"], 0),
    psi_fold_4152_vs_81100=r(b["41-52"]["nj_psi"] / b["81-100"]["nj_psi"], 0),
    r7_psi_fold=r(b["75-80"]["r7nov_psi"] / b["81-100"]["r7nov_psi"], 0),
    long_inf=int(sum(b[k]["n_inf"] for k in ["81-100", "101-125", ">125"])),
    long_inf_pos1=int(sum(b[k]["n_inf_pos1"] for k in ["81-100", "101-125", ">125"])),
    nj_j1_min=float(f"{min(v['nj_over_j1'] for v in b.values()):.1e}"),
    nj_j1_max=float(f"{max(v['nj_over_j1'] for v in b.values()):.1e}"),
    tcga_vs_long_psi_2x48=r(g["UNC 2x48/2x50"]["pooled_nj_psi"] / b["81-100"]["nj_psi"], 0),
    tcga_vs_long_psi_2x75=r(g["BCGSC OV/ESCA 2x75"]["pooled_nj_psi"] / b["81-100"]["nj_psi"], 0))
SHORT_BINS, LONG_BINS = ["<=40", "41-52", "53-64", "65-74", "75-80"], ["81-100", "101-125", ">125"]
for nm, bins in [("le80", SHORT_BINS), ("ge81", LONG_BINS)]:
    nn, kk = sum(b[k]["n_j1"] for k in bins), sum(b[k]["n_j1_rule1"] for k in bins)
    n["dose_summary"][f"rule1_{nm}"] = dict(n=int(nn), k=int(kk), pct=r(100 * kk / nn, 2))
n["dose_summary"]["pct_long_inf_pos1"] = r(100 * n["dose_summary"]["long_inf_pos1"] / n["dose_summary"]["long_inf"], 2)

# ---------------- genomic copies
kc = {(row["junction"], row["kmer_len"]): row for row in K.iter_rows(named=True)}
fr = {(row["junction"], row["L"]): row["frac"] for row in F.filter(pl.col("set") == "core").iter_rows(named=True)}
n["kmer"] = dict(
    canonical={str(k): kc[("RPL22_e2_e3", k)]["n_copies"] for k in (24, 32, 40, 48)},
    nj={str(k): kc[("RPL22_NJ", k)]["n_copies"] for k in (24, 32, 40, 48)},
    j1={str(k): kc[("RPL22_e1_e2", k)]["n_copies"] for k in (24, 32, 40, 48)},
    r7nov_48=kc[("RPL7_novel", 48)]["n_copies"], r7e1_48=kc[("RPL7_e1_e2", 48)]["n_copies"],
    j2_f48_pct=pct(fr[("RPL22_e2_e3", 48)], 0), j2_f76_pct=pct(fr[("RPL22_e2_e3", 76)], 0),
    j2_f100_pct=pct(fr[("RPL22_e2_e3", 100)], 0), r7e1_f76_pct=pct(fr[("RPL7_e1_e2", 76)], 0),
    r7e1_f100_pct=pct(fr[("RPL7_e1_e2", 100)], 0), r7e1_f125_pct=pct(fr[("RPL7_e1_e2", 125)], 0),
    j3_f150_pct=pct(fr[("RPL22_e3_e4", 150)], 0),
    n_rpl22_pseudo_loci=H.filter((pl.col("junction") == "RPL22_e2_e3") & pl.col("genes").str.contains("processed_pseudogene"))
                         .select("hit_chrom", "hit_pos").unique().height)

# ---------------- junction-level extension
ju, js = jl["unc"], jl["stad"]
core = {row["junction"]: row for row in L.filter(pl.col("set") == "core").iter_rows(named=True)}
n["junctions"] = dict(
    n_genes_set=GS.height, n_rp=GS.filter(pl.col("set") != "top_expressed").height,
    n_top=GS.filter(pl.col("set") == "top_expressed").height,
    n_scored=ju["n"], n_genes_scored=ju["n_genes"], n_copy=ju["n_some"], n_free=ju["n_zero"], n_high=ju["n_high"],
    n_genes_copy=ju["n_genes_some"], med_copy=r(ju["median_rel_some"], 1), med_high=r(ju["median_rel_high"], 0),
    rho=r(ju["rho"], 2), p_rho=float(f"{ju['p_rho']:.0e}"), n_copy_ge3=ju["n_some_ge3"], n_free_ge3=ju["n_zero_ge3"],
    pct_copy_ge3=r(100 * ju["n_some_ge3"] / ju["n_some"], 0), pct_free_ge3=r(100 * ju["n_zero_ge3"] / ju["n_zero"], 1),
    n_copy_rp=ju["n_some_ribosomal"], n_copy_top=ju["n_some_top_expressed"],
    genes_copy_rp=ju["genes_some_ribosomal"], genes_copy_top=ju["genes_some_top_expressed"],
    stad_rho=r(js["rho"], 2), stad_med_copy=r(js["median_rel_some"], 1), stad_med_high=r(js["median_rel_high"], 1),
    stad_n=js["n"],
    gene_level_n=ju["gene_level"]["n_genes"], gene_level_rho=r(ju["gene_level"]["rho"], 2),
    gene_level_p=float(f"{ju['gene_level']['p_rho']:.0e}"),
    within_n=jl["within_gene"]["n_genes"], within_pos=jl["within_gene"]["n_pos"],
    within_fold=r(jl["within_gene"]["median_fold"], 1), within_p=float(f"{jl['within_gene']['p']:.0e}"),
    baseline_unc=r(jl["baseline_fold_unc"], 2), baseline_stad=r(jl["baseline_fold_stad"], 2),
    rpl22_j2_rel=r(core["RPL22_e2_e3"]["rel_unc"], 1), rpl22_j1_rel=r(core["RPL22_e1_e2"]["rel_unc"], 2),
    rpl22_j3_rel=r(core["RPL22_e3_e4"]["rel_unc"], 1), rpl22_nj_rel=r(core["RPL22_NJ"]["rel_unc"], 2),
    rpl7_e1_rel=r(core["RPL7_e1_e2"]["rel_unc"], 2), rpl7_e1_rel_stad=r(core["RPL7_e1_e2"]["rel_stad"], 2),
    rpl22_j2_rel_stad=r(core["RPL22_e2_e3"]["rel_stad"], 1), rpl22_j1_rel_stad=r(core["RPL22_e1_e2"]["rel_stad"], 1))
# UNC comparison, junctions copied for at least half of their 48-nt placements, split by whether every 76-nt placement
# is also copied (a copy-driven loss between 48 and 76 nt would spare the first group)
su = L.filter(pl.col("scored_unc") & (pl.col("f48") >= 0.5))
f76_full, f76_low = su.filter(pl.col("f76") == 1), su.filter(pl.col("f76") < 0.5)
n["junctions"].update(n_high_f76_full=f76_full.height, med_high_f76_full=r(f76_full["rel_unc"].median(), 1),
                      n_high_f76_low=f76_low.height, med_high_f76_low=r(f76_low["rel_unc"].median(), 1))
n["parameters"] = dict(inf_min=300, j1_min=100, study_min_runs=5, short_max=52, long_min=75, pos_min_reads=3,
                       pos_psi_pct=5, rule_psi_pct=1, rule_psr_pct=10, min_reads_junction=100, overhang=8,
                       seed=16, flank=150, n_ctrl=100)
write_json(HERE / "numbers.json", n)
print(json.dumps(n, indent=1)[:6000])
