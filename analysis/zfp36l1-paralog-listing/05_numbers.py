"""Collect the values shown on the page into numbers.json (rounded as displayed)."""
import json

from common import HERE, RES

rec = json.load(open(RES / "records_summary.json"))
cv = json.load(open(RES / "clinvar_summary.json"))
ex = json.load(open(RES / "expression_summary.json"))
sc = json.load(open(RES / "scan_summary.json"))
n = {}

# record trail
n["gencc_rows"] = rec["gencc_rows"]
n["gencc_oomd13_gene_rows"] = rec["gencc_oomd13_gene_rows"]
n["gencc_l1_pmids"] = [int(p) for p in rec["gencc_l1_pmids"]]
n["gencc_panelapp_aus_rows"] = rec["gencc_panelapp_aus_rows"]
n["gencc_panelapp_aus_rows_top_date"] = rec["gencc_panelapp_aus_rows_top_date"]
n["gencc_panelapp_aus_l2_rows"] = rec["gencc_panelapp_aus_l2_rows"]
n["cited_l1_mentions"] = rec["cited_l1_mentions"]
n["cited_l2_mentions"] = rec["cited_l2_mentions"]
n["cited_l2_mentions_by_pmid"] = rec["cited_l2_mentions_by_pmid"]
# per-paper ZFP36L1 name counts (Fig. 1B), from the cited-paper table written by 01_records.py
with open(RES / "cited_papers.tsv") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    cp = {x[0]: dict(zip(hdr, x)) for x in (line.rstrip("\n").split("\t") for line in fh)}
n["cited_l1_mentions_by_pmid"] = {p: int(cp[p]["n_ZFP36L1_names"]) for p in rec["cited_l2_mentions_by_pmid"]}
if sum(n["cited_l1_mentions_by_pmid"].values()) != rec["cited_l1_mentions"]:
    raise SystemExit("cited_papers.tsv ZFP36L1 counts disagree with records_summary.json")
# dates shown in Fig. 1A
n["gencc_panelapp_aus_top_date"] = rec["gencc_panelapp_aus_top_date"]
n["pa_l2_first_activity_mendeliome"] = rec["pa_l2_first_activity_mendeliome"]
adding = [v["date"] for v in rec["pa_l1_reviews"] if any("620154" in ph for ph in v["phenotypes"])]
if len(adding) != 1:
    raise SystemExit(f"expected one PanelApp Australia ZFP36L1 review naming MIM 620154, found {len(adding)}")
n["pa_l1_review_disease_date"] = adding[0]
n["pa_l1_confidence"] = rec["pa_l1_confidence"]
n["pa_mendeliome_version"] = float(rec["pa_mendeliome_version"])
n["pa_mendeliome_activity_entries"] = rec["pa_mendeliome_activity_entries"]
n["independent_resources_checked"] = len(rec["independent_resources_checked"])
n["independent_resources_linking_l1"] = rec["independent_resources_linking_l1"]
n["atp_paper_atp5pb_mentions"] = rec["atp_paper_atp5pb_mentions"]
n["atp_paper_atp5f1b_mentions"] = rec["atp_paper_atp5f1b_mentions"]
n["pa_atp5pb_confidence"] = rec["pa_atp5pb_confidence"]
n["gencc_l1_submitted_date"] = rec["gencc_l1_submitted_date"]
n["clinvar_l1_rows"] = cv["ZFP36L1"]["rows"]
n["clinvar_l1_reproductive_rows"] = cv["ZFP36L1"]["reproductive_rows"]
n["clinvar_l2_rows"] = cv["ZFP36L2"]["rows"]
n["clinvar_l2_reproductive_rows"] = cv["ZFP36L2"]["reproductive_rows"]

# expression
r = lambda x, d: round(float(x), d)
st = ["primordial", "primary", "secondary", "antral", "preovulatory"]
n["gse107746_n_oocytes"] = ex["gse107746_n_oocytes"]
n["gse107746_n_granulosa"] = ex["gse107746_n_granulosa"]
n["gse107746_l1_oocyte_stage_mean"] = {s: r(ex["gse107746_ZFP36L1_oocyte_stage_mean"][s], 2) for s in st}
n["gse107746_l2_oocyte_stage_mean"] = {s: r(ex["gse107746_ZFP36L2_oocyte_stage_mean"][s], 2) for s in st}
n["gse107746_oocyte_stage_n"] = ex["gse107746_ZFP36L1_oocyte_stage_n"]
n["gse107746_l1_oocyte_mean_max"] = r(max(ex["gse107746_ZFP36L1_oocyte_stage_mean"].values()), 2)
n["gse107746_l1_oocytes_ge5"] = ex["gse107746_ZFP36L1_oocytes_ge5"]
n["gse107746_l2_oocytes_ge5"] = ex["gse107746_ZFP36L2_oocytes_ge5"]
n["gse107746_l1_oocyte_max"] = r(ex["gse107746_ZFP36L1_oocyte_max"], 1)
ratios = ex["gse107746_ratio_l2_l1_by_stage"]
n["gse107746_ratio_early_min"] = r(min(ratios[s] for s in st[:4]), 0)
n["gse107746_ratio_early_max"] = r(max(ratios[s] for s in st[:4]), 0)
n["gse107746_ratio_preovulatory"] = r(ratios["preovulatory"], 1)
n["gse107746_l1_granulosa_mean"] = r(ex["gse107746_ZFP36L1_granulosa_all"]["mean_fpkm"], 1)
n["gse107746_l1_granulosa_max"] = r(ex["gse107746_ZFP36L1_granulosa_all"]["max_fpkm"], 1)
n["gse107746_l1_granulosa_stage_min"] = r(min(ex["gse107746_ZFP36L1_granulosa_stage_mean"].values()), 1)
n["gse107746_l1_granulosa_stage_max"] = r(max(ex["gse107746_ZFP36L1_granulosa_stage_mean"].values()), 1)
n["gse95477_n"] = ex["gse95477_n"]
n["gse95477_median_l1"] = r(ex["gse95477_median_l1"], 3)
n["gse95477_median_l2"] = r(ex["gse95477_median_l2"], 3)
n["gse95477_ratio"] = r(ex["gse95477_ratio"], 0)
n["gse95477_l2_gt_l1"] = ex["gse95477_l2_gt_l1"]
n["gse95477_zp3_median"] = r(ex["gse95477_zp3_median"], 0)
n["gse95477_gdf9_median"] = r(ex["gse95477_gdf9_median"], 0)
n["gse95477_zfp36_median"] = r(ex["gse95477_zfp36_median"], 1)
n["gse36552_l1"] = {k: r(v, 2) for k, v in ex["gse36552_ZFP36L1"].items()}
n["gse36552_l2"] = {k: r(v, 2) for k, v in ex["gse36552_ZFP36L2"].items()}
n["gse36552_n"] = ex["gse36552_n"]
n["gse44183_human_l1_8cell"] = r(ex["gse44183_human"]["ZFP36L1|8 cell"], 1)
n["gse44183_human_l1_morula"] = r(ex["gse44183_human"]["ZFP36L1|morula"], 1)
n["gse44183_mouse_early_max"] = {k: r(v, 1) for k, v in ex["gse44183_mouse_early_max"].items()}
n["hpa_oocyte_l1"] = r(ex["hpa_oocyte"]["ZFP36L1"], 1)
n["hpa_oocyte_l2"] = r(ex["hpa_oocyte"]["ZFP36L2"], 1)
n["hpa_ratio"] = r(ex["hpa_ratio_oocyte_l2_l1"], 1)
n["hpa_l1_oocyte_pctile"] = r(ex["hpa_l1_oocyte_pctile"], 0)
n["hpa_oocyte_l1_reads"] = ex["hpa_oocyte_clusters"]["c-20|ZFP36L1"]["reads"]
n["hpa_oocyte_l2_reads"] = ex["hpa_oocyte_clusters"]["c-20|ZFP36L2"]["reads"]
n["hpa_oocyte_zp3_reads"] = ex["hpa_oocyte_clusters"]["c-20|ZP3"]["reads"]
# the second HPA ovary cluster labeled oocytes (c-24)
oc = sorted({k.split("|")[0] for k in ex["hpa_oocyte_clusters"]})
if oc != ["c-20", "c-24"]:
    raise SystemExit(f"HPA ovary oocyte clusters changed: {oc}")
n["hpa_oocyte_clusters_n"] = len(oc)
n["hpa_c24"] = {g: {"nCPM": r(ex["hpa_oocyte_clusters"][f"c-24|{g}"]["nCPM"], 1),
                    "reads": ex["hpa_oocyte_clusters"][f"c-24|{g}"]["reads"]} for g in ("ZFP36L1", "ZFP36L2", "ZP3", "ZFP36")}
n["hpa_c20"] = {g: {"nCPM": r(ex["hpa_oocyte_clusters"][f"c-20|{g}"]["nCPM"], 1),
                    "reads": ex["hpa_oocyte_clusters"][f"c-20|{g}"]["reads"]} for g in ("ZFP36L1", "ZFP36L2", "ZP3", "ZFP36")}
n["hpa_granulosa_l1"] = r(ex["hpa_granulosa"]["ZFP36L1"], 0)
n["hpa_granulosa_l2"] = r(ex["hpa_granulosa"]["ZFP36L2"], 0)
n["hpa_stromal_l1"] = r(ex["hpa_stromal"]["ZFP36L1"], 0)
n["hpa_stromal_l2"] = r(ex["hpa_stromal"]["ZFP36L2"], 0)

# scan
n["scan_universe_rows"] = sc["universe_rows"]
n["scan_unique_pmids"] = sc["unique_pmids"]
n["scan_flagged_ta"] = sc["flagged_ta"]
n["scan_pmids_without_abstract"] = sc["pmids_without_abstract"]
n["scan_pmids_not_returned"] = sc["pmids_not_returned"]
n["scan_rows_all_without_abstract"] = sc["rows_all_pmids_without_abstract"]
n["scan_rows_all_not_returned"] = sc["rows_all_pmids_not_returned"]
n["scan_flagged_citing_without_abstract"] = sc["flagged_citing_pmid_without_abstract"]
n["scan_flagged_t"] = sc["flagged_t"]
n["scan_flagged_pct"] = r(100 * sc["flagged_ta_frac"], 2)
n["scan_sample_n"] = sum(sc["sample_labels"].values())
n["scan_sample_labels"] = sc["sample_labels"]
n["scan_flagged_by_submitter"] = sc["flagged_ta_by_submitter"]
n["scan_flagged_other_than_zfp36l1"] = sc["flagged_ta"] - 1
n["scan_flagged_other_than_both"] = sc["flagged_ta"] - 2
n["gse36552_total_samples"] = sum(ex["gse36552_n"].values())

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
