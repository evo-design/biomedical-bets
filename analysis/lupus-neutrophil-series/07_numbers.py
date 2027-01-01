"""Collect every number shown on the page into numbers.json (rounded as displayed), and write the small per-gene table
used by Figure 2 (Wald statistics of the interferon-alpha/beta genes under each labelling)."""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import A, RES

rec = json.load(open(RES / "records.json"))
wr = json.load(open(RES / "wholerun.json"))
cs = json.load(open(RES / "concordance_summary.json"))
rd = json.load(open(RES / "reads_summary.json"))
de = pd.read_csv(RES / "de_summary.tsv", sep="\t").set_index("comparison")
dc = json.load(open(RES / "de_checks.json"))
pc = pd.read_csv(RES / "people_counts.tsv", sep="\t")
N = {}

# ------------------------------------------------------------------ GSE293224 labels
N["gse293224_samples"] = rec["gse293224_samples"]
N["gse293224_conflicts"] = rec["gse293224_n_conflicts"]
N["gse293224_conflicts_reverse"] = rec["gse293224_n_conflicts_title_HC_char_SLE"]
N["adult_title_sle"], N["adult_title_hc"] = rec["adult_title_counts"]["SLE"], rec["adult_title_counts"]["HC"]
N["adult_samples"] = N["adult_title_sle"] + N["adult_title_hc"]
N["adult_char_sle"], N["adult_char_hc"] = rec["adult_char_counts"]["SLE"], rec["adult_char_counts"]["HC"]
N["adult_char_hc_thai"] = rec["adult_char_by_batch"]["HC|Thailand"]
N["adult_char_hc_uk"] = rec["adult_char_by_batch"]["HC|UK"]
N["adult_title_sle_uk"] = rec["adult_title_by_batch"]["SLE|UK"]
N["adult_title_hc_thai"] = rec["adult_title_by_batch"]["HC|Thailand"]
N["paed_sle"], N["paed_hc"] = rec["paed_char_counts"]["SLE"], rec["paed_char_counts"]["HC"]
N["ifn_posctrl_n_sle"], N["ifn_posctrl_n_hc"] = rec["ifn_posctrl_n_sle"], rec["ifn_posctrl_n_hc"]
N["ifn_posctrl_median_sle"] = round(rec["ifn_posctrl_median_sle"], 2)
N["ifn_posctrl_median_hc"] = round(rec["ifn_posctrl_median_hc"], 2)
N["ifn_posctrl_p"] = round(rec["ifn_posctrl_p_one_sided"], 3)
N["ifn_conflicts_max"] = round(max(rec["ifn_conflicts"].values()), 2)
N["ifn_conflicts_min"] = round(min(rec["ifn_conflicts"].values()), 2)
N["ifn_conflicts_below_sle_median"] = int(sum(v < rec["ifn_posctrl_median_sle"] for v in rec["ifn_conflicts"].values()))
N["ifn_g_title"] = round(rec["ifn_adult_g_title"], 2)
N["ifn_g_char"] = round(rec["ifn_adult_g_char"], 2)
cc = rec["corr_conflicts"]
N["corr_thai_hc_min"] = round(min(v["mean_r_thai_adult_hc"] for v in cc.values()), 3)
N["corr_thai_hc_max"] = round(max(v["mean_r_thai_adult_hc"] for v in cc.values()), 3)
N["corr_uk_sle_min"] = round(min(v["mean_r_uk_adult_sle"] for v in cc.values()), 3)
N["corr_uk_sle_max"] = round(max(v["mean_r_uk_adult_sle"] for v in cc.values()), 3)
N["gse293224_top_pair_r"] = round(rec["gse293224_top_pair_r"][2], 3)

# ------------------------------------------------------------------ GSE261866 duplicate
N["dup_genes"] = rec["gse261866_dup_genes"]
N["dup_genes_differ"] = rec["gse261866_dup_genes_differ"]
N["dup_count_sum"] = rec["gse261866_dup_sum"][0]
N["dup_next_pair_r"] = round(rec["gse261866_next_pair_r"][2], 3)
N["gse261866_columns"] = rd["gse261866_columns"]
N["gse261866_sle_columns"] = int(pc[(pc.scope == "GSE261866") & (pc.labels == "corrected") & (pc.group == "SLE")].libraries.iloc[0])
N["gse261866_hc_columns"] = int(pc[(pc.scope == "GSE261866") & (pc.labels == "corrected") & (pc.group == "HC")].libraries.iloc[0])
N["wholerun_spots"] = wr["spots"]
N["wholerun_records"] = wr["records_compared"]
N["wholerun_differ"] = wr["differ_any"]
assert wr["extra_records_A"] == 0 and wr["extra_records_B"] == 0 and wr["sha256_equal"]
N["wholerun_sha256_prefix"] = wr["sha256_A"][:8]
w1 = rd["within_GSE261866"]
N["within_261866_pairs"] = w1["pairs"]
N["within_261866_pairs_sharing"] = len(w1["pairs_sharing_ge_001"])
N["within_326777_pairs"] = rd["within_GSE326777"]["pairs"]
N["within_326777_pairs_sharing"] = len(rd["within_GSE326777"]["pairs_sharing_ge_001"])
N["within_293224_pairs"] = rd["within_GSE293224"]["pairs"]
N["within_293224_pairs_sharing"] = len(rd["within_GSE293224"]["pairs_sharing_ge_001"])
N["within_max_other_pct"] = round(100 * max(rd[f"within_{s}"]["max_other"] for s in ("GSE261866", "GSE326777", "GSE293224")), 2)

# ------------------------------------------------------------------ GSE261866 vs GSE326777
N["x_columns_same_reads"] = rd["gse261866_columns_with_same_reads_in_gse326777"]
# distinct GSE326777 libraries whose reads a GSE261866 column carries (a library deposited twice counts once)
_xs = pd.read_csv(RES / "reads_261866_vs_326777.tsv", sep="\t", dtype={"library_id": str})
_xs = _xs[_xs.best_shared_names >= 0.99]
assert len(_xs) == N["x_columns_same_reads"]
N["x_libraries_same_reads"] = int(_xs.best_gse326777_by_names.nunique())
N["x_count_pairs_r_ge_0995"] = rec["x_pairs_r_ge_0995"]
N["x_count_r_min"] = round(rec["x_r_range"][0], 4)
N["x_count_r_max"] = round(rec["x_r_range"][1], 4)
N["x_count_r_other_max"] = round(rec["x_max_r_other_pairs"], 3)
N["gse326777_libraries"] = rec["gse326777_libraries"]
for g in ("SLE", "RA", "SjS", "HC"):
    N[f"gse326777_{g.lower()}"] = rec["gse326777_groups"][g]
N["gse326777_redeposit_pct"] = round(100 * N["x_libraries_same_reads"] / N["gse326777_libraries"])
u = pc[pc.scope == "GSE261866+GSE326777"].set_index("group")
N["union_sle_libraries"], N["union_sle_people"] = int(u.loc["SLE", "libraries"]), int(u.loc["SLE", "people"])
N["union_hc_libraries"], N["union_hc_people"] = int(u.loc["HC", "libraries"]), int(u.loc["HC", "people"])
p3 = pc[(pc.scope == "GSE326777") & (pc.labels == "corrected")].set_index("group")
N["gse326777_hc_people"] = int(p3.loc["HC", "people"])
p2 = pc[(pc.scope == "GSE293224") & (pc.labels == "corrected")].set_index("group")
N["adult_sle_people"] = int(p2.loc["SLE_adult", "people"])

# ------------------------------------------------------------------ genotype concordance
man = pd.read_csv(RES / "run_manifest.tsv", sep="\t")
N["runs_total"] = len(man)
N["runs_heads_only"] = int((man.genotype == 0).sum())
N["geno_runs"] = cs["runs"]
assert N["geno_runs"] + N["runs_heads_only"] == N["runs_total"]
N["geno_panel_sites"] = cs["panel_sites"]
N["geno_candidates"] = cs["candidate_positions"]
N["geno_pairs"] = cs["pairs"]
assert cs["pairs_evaluable"] == cs["pairs"]
N["geno_shared_median"] = int(round(cs["shared_sites_median"]))
N["geno_shared_min"] = cs["shared_sites_min"]
# the calibration pairs listed in 04_concordance.py must be exactly the genotyped pairs that share reads
_m = man.astype({"library": str})
_geno = set((_m.series + "|" + _m.library)[_m.genotype.astype(int) == 1])
_x = pd.read_csv(RES / "reads_261866_vs_326777.tsv", sep="\t", dtype={"library_id": str})
_x = _x[_x.best_shared_names >= 0.99]
_w = pd.read_csv(RES / "reads_within.tsv", sep="\t", dtype={"a": str, "b": str})
_w = _w[_w.shared_names >= 0.99]
_same = {frozenset(("GSE261866|" + a, "GSE326777|" + b)) for a, b in zip(_x.library_id, _x.best_gse326777_by_names)}
_same |= {frozenset((s_ + "|" + a, s_ + "|" + b)) for s_, a, b in zip(_w.series, _w.a, _w.b)}
_same = {p_ for p_ in _same if p_ <= _geno}
assert _same == {frozenset(x[:2]) for x in cs["calib_same_reads_pairs"]}, "calibration pairs differ from the read scan"
N["calib_same_reads_n"] = len(cs["calib_same_reads_pairs"])
N["calib_same_reads_min"] = round(min(x[2] for x in cs["calib_same_reads_pairs"]), 3)
N["calib_cross_n"] = cs["calib_cross_cohort"]["n"]
N["calib_cross_pct_le_075"] = round(100 * cs["calib_cross_cohort"]["frac_le_075"], 1)
N["calib_cross_median"] = round(cs["calib_cross_cohort"]["median"], 3)
N["calib_cross_max"] = round(cs["calib_cross_cohort"]["max"], 3)
for u_, v in cs["mislabelled"].items():
    N[f"mislabelled_{u_.split('|')[1].replace('-', '').lower()}_max"] = round(v["max_any"], 3)
N["mislabelled_max_min"] = round(min(v["max_any"] for v in cs["mislabelled"].values()), 3)
N["mislabelled_max_max"] = round(max(v["max_any"] for v in cs["mislabelled"].values()), 3)
N["mislabelled_min_shared_sites"] = min(v["min_shared_sites"] for v in cs["mislabelled"].values())
w = cs["others_within_GSE293224"]
N["within_293224_other_median"], N["within_293224_other_max"] = round(w["median"], 3), round(w["max"], 3)
w = cs["others_within_GSE261866_GSE326777"]
N["within_uw_other_median"], N["within_uw_other_max"] = round(w["median"], 3), round(w["max"], 3)
same = {tuple(sorted((a.split("|")[1], b.split("|")[1]))): (c, n) for a, b, c, n in cs["same_person_pairs"]}
k = ("aSLE-UOL-3", "aSLE-UOL-4")
N["asle34_conc"], N["asle34_sites"] = round(same[k][0], 3), int(same[k][1])
k = ("NEU_HC_HC28", "NEU_HC_HC58N")
N["hc28_58_conc"], N["hc28_58_sites"] = round(same[k][0], 3), int(same[k][1])
N["same_person_pairs"] = len(cs["same_person_pairs"])
N["max_other_pair"] = round(cs["max_other_pair"], 3)
N["min_same_pair"] = round(cs["min_same_pair"], 3)
N["hc_pmn12_best"] = round(cs["hc_pmn12_best"][2], 3)

# ------------------------------------------------------------------ differential expression
for key, comp in (("title", "GSE293224_adult_title"), ("char", "GSE293224_adult_char"),
                  ("country", "GSE293224_adult_char_country"), ("country4", "GSE293224_adult_char_country_4people"),
                  ("dep", "GSE261866_deposited"), ("dedup", "GSE261866_dedup"), ("geo2r", "GSE261866_geo2r_ncbi20")):
    r = de.loc[comp]
    N[f"de_{key}_n_sle"], N[f"de_{key}_n_hc"] = int(r.n_SLE), int(r.n_HC)
    N[f"de_{key}_degs"] = int(r.deg_fdr05)
    N[f"de_{key}_ifn_median"] = round(float(r.IFNab_median_stat), 2)
    N[f"de_{key}_ifn_p"] = float(f"{r.IFNab_mw_p:.2g}")
    N[f"de_{key}_ifn_z"] = round(float(r.IFNab_z), 2)
    N[f"de_{key}_ifn_n"] = int(r.IFNab_n)
    N[f"de_{key}_aut_z"] = round(float(r.autophagy_z), 2)
    N[f"de_{key}_aut_p"] = float(f"{r.autophagy_mw_p:.2g}")
N["de_293224_top200_overlap"] = int(de.loc["GSE293224_adult_title", "top200_overlap"])
N["de_261866_top200_overlap"] = int(de.loc["GSE261866_deposited", "top200_overlap"])
N["de_title_country_rank"] = dc["GSE293224_adult_title_country_design_rank"]
N["ncbi_counts_samples"] = len(dc["ncbi_counts_gsms"])
assert dc["ncbi_counts_has_sle_pmn5_GSM8153232"] and not dc["ncbi_counts_has_sle_pmn13_GSM8153240"]
for g, v in dc["named_genes"].items():
    N[f"named_{g.lower()}_p_dep"] = float(f"{v['deposited_p']:.2g}")
    N[f"named_{g.lower()}_p_dedup"] = float(f"{v['dedup_p']:.2g}")
    N[f"named_{g.lower()}_lfc_dep"] = round(v["deposited_log2fc"], 2)
    N[f"named_{g.lower()}_lfc_dedup"] = round(v["dedup_log2fc"], 2)
N["named_max_p_dedup"] = float(f"{max(v['dedup_p'] for v in dc['named_genes'].values()):.2g}")

# per-gene Wald statistics of the interferon-alpha/beta genes (for Figure 2)
sets = pd.read_csv(RES / "reactome_sets.tsv", sep="\t")
ifn = set(sets.loc[sets["set"] == "IFNab", "gene"])
N["ifn_set_genes"] = len(ifn)
rows = []
for comp in ("GSE293224_adult_title", "GSE293224_adult_char", "GSE293224_adult_char_country"):
    g = pd.read_csv(RES / f"de_genes_{comp}.tsv.gz", sep="\t", index_col=0).dropna(subset=["stat"])
    g = g[g.index.isin(ifn)]
    rows += [dict(comparison=comp, gene=i, stat=round(float(s), 4)) for i, s in g.stat.items()]
pd.DataFrame(rows).sort_values(["comparison", "gene"]).to_csv(RES / "fig2_ifn_genes.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ live records
lr = rec["live_records"]
N["access_date"] = rec["access_date_utc"][:10]
assert all(lr[a]["title"].startswith("Blood neutrophil, 0h, adult SLE") for a in ("GSM8878896", "GSM8878897", "GSM8878898"))
assert not lr["GSE326777"]["mentions_GSE261866"]
json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(len(N), "numbers written")
