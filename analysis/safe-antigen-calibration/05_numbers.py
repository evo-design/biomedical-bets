#!/usr/bin/env python3
"""Collect the numbers shown on the page into numbers.json (from results/ only), with display values derived in code."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import GENES, POS, NEG, DOUBTFUL  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
cxg = json.load(open(R / "cxg_summary.json"))
hpa = json.load(open(R / "hpa_summary.json"))
cs = pd.read_csv(R / "cxg_sites.tsv", sep="\t").set_index("gene")
cn = pd.read_csv(R / "cxg_negatives.tsv", sep="\t").set_index("gene")
hs = pd.read_csv(R / "hpa_sites.tsv", sep="\t").set_index("gene")
hn = pd.read_csv(R / "hpa_negatives.tsv", sep="\t").set_index("gene")
sd = pd.read_csv(R / "cxg_site_datasets.tsv", sep="\t")


def pct(x, nd=1):
    return round(100 * float(x), nd)


def pct_auto(x):
    """Percentage with enough decimals to show two significant digits for small values."""
    x = 100 * float(x)
    if x == 0:
        return 0.0
    if x >= 10:
        return round(x, 1)
    if x >= 1:
        return round(x, 1)
    if x >= 0.1:
        return round(x, 2)
    if x >= 0.01:
        return round(x, 3)
    return round(x, 4)


def site_block(df, g, k_col, n_col):
    r = df.loc[g]
    out = {"nnz": int(r[k_col]), "n": int(r[n_col]), "frac": float(r.frac), "pct": pct_auto(r.frac),
           "lb": float(r.lb), "lb_3": round(float(r.lb), 3), "lb_4": round(float(r.lb), 4), "lb_pct": pct_auto(r.lb)}
    for c in ("n_site_clusters", "n_site_ctx", "n_datasets"):
        if c in r.index and pd.notna(r[c]):
            out[c] = int(r[c])
    return out


p = cxg["primary"]
out = {"n_genes": len(GENES), "cellxgene": {
    "threshold_gene": p["threshold_gene"], "threshold_ctx": p["threshold_ctx"], "threshold_nnz": p["threshold_nnz"],
    "threshold_n": p["threshold_n"], "threshold_pct": pct(p["threshold_frac"]), "threshold_lb": p["threshold_lb"],
    "threshold_lb_3": round(p["threshold_lb"], 3), "n_sites": p["n_sites"], "n_miss": p["n_miss"], "misses": p["misses"],
    "n_hit": p["n_sites"] - p["n_miss"],
    "n_miss_without_doubtful": p["n_miss_without_doubtful"], "n_sites_without_doubtful": p["n_sites_without_doubtful"],
    "sites": {g: site_block(cs, g, "nnz", "n_cells") for g in POS},
    "wt1": {"nnz": cxg["wt1"]["nnz"], "n": cxg["wt1"]["n"], "pct": pct(cxg["wt1"]["frac"]),
            "lb_3": round(cxg["wt1"]["lb"], 3), "ctx": cxg["wt1"]["ctx"], "n_datasets": cxg["wt1"]["n_datasets"]},
    "recovered_min_gene": cxg["recovered_min_gene"], "recovered_min_lb_3": round(cxg["recovered_min_lb"], 3),
    "wt1_above_lowest_recovered": cxg["wt1_above_lowest_recovered"],
    "neg_max": {g: {"pct": pct_auto(cxg["max_frac_per_negative"][g]), "lb_4": round(cxg["max_lb_per_negative"][g], 4),
                    "ctx": cxg["max_ctx_per_negative"][g], "n_eligible": cxg["n_eligible_ctx_per_negative"][g],
                    "n_detected": cxg["n_detected_ctx_per_negative"][g]} for g in NEG},
    "adult_normal_cells": cxg["adult_normal_cells"],
    "adult_normal_cells_millions_1": round(cxg["adult_normal_cells"] / 1e6, 1),
    "adult_normal_datasets": cxg["adult_normal_datasets"], "n_datasets_listed": cxg["n_datasets_listed"],
    "n_contexts_eligible_ctag2": cxg["n_contexts_eligible"], "n_neg_ctx": cxg["n_neg_ctx"],
    "tradeoff": cxg["tradeoff"], "site_coverage": cxg["site_coverage"],
    "threshold_datasets": cxg["threshold_datasets"], "threshold_n_donors": cxg["threshold_n_donors"],
    "threshold_n_donors_pos": cxg["threshold_n_donors_pos"],
    "threshold_top_donor_share_pct": pct(cxg["threshold_top_donor_share"]) if cxg["threshold_top_donor_share"] else None,
    "sensitivity": cxg["sensitivity"],
    "dll3_opc_brain": cxg.get("dll3_opc_brain"),
}}
s = cxg["sensitivity"]
out["cellxgene"]["nonheme_threshold_pct"] = pct_auto(s["nonhematopoietic_threshold"]["threshold_frac"])
out["cellxgene"]["nonheme_threshold_lb_3"] = round(s["nonhematopoietic_threshold"]["threshold_lb"], 3)
out["cellxgene"]["replicated_threshold_lb_3"] = round(s["replicated_threshold"]["threshold_lb"], 3)
for key in ("without_threshold_donor", "without_threshold_study", "two_donor_threshold", "nonhematopoietic_threshold",
            "replicated_threshold"):
    out["cellxgene"][f"{key}_lb_pct"] = pct_auto(s[key]["threshold_lb"])
    out["cellxgene"][f"{key}_n_miss"] = s[key]["n_miss"]
for key in ("without_threshold_donor", "without_threshold_study", "nonhematopoietic_threshold"):
    out["cellxgene"][f"{key}_pct"] = pct_auto(s[key]["threshold_frac"])
t2 = s["two_donor_threshold"]
out["cellxgene"]["two_donor"] = {"d1_nnz": t2["donor1"][2], "d1_n": t2["donor1"][3], "d2_nnz": t2["donor2"][2],
                                 "d2_n": t2["donor2"][3], "d1_pct": pct(t2["donor1"][2] / t2["donor1"][3]),
                                 "d2_pct": pct(t2["donor2"][2] / t2["donor2"][3]), "collection": t2["donor1_collection"],
                                 "ctx": t2["threshold_ctx"]}
alt = ["without_threshold_donor", "without_threshold_study", "two_donor_threshold", "nonhematopoietic_threshold",
       "replicated_threshold"]
out["cellxgene"]["alt_threshold_lb_pct_min"] = min(pct_auto(s[k]["threshold_lb"]) for k in alt)
out["cellxgene"]["alt_threshold_lb_pct_max"] = max(pct_auto(s[k]["threshold_lb"]) for k in alt)
out["cellxgene"]["misses_under_all_alt"] = sorted(set.intersection(*[set(s[k]["misses"]) for k in alt]),
                                                  key=POS.index)
out["cellxgene"]["n_alt_thresholds"] = len(alt)
ts = cxg["threshold_study"]
out["cellxgene"]["threshold_study"] = ts
out["cellxgene"]["top_donor_cell_type_pct_min"] = pct(ts["top_donor_cell_types_min_frac"])
out["cellxgene"]["top_donor_cell_type_pct_max"] = pct(ts["top_donor_cell_types_max_frac"])
out["cellxgene"]["top_donor_n_cell_types"] = len(ts["top_donor_cell_types"])
out["cellxgene"]["threshold_study_top_donor"] = {
    t: {"nnz": v[0], "n": v[1], "pct": pct(v[0] / v[1])} for t, v in ts["top_donor_by_tissue"].items()}
out["cellxgene"]["threshold_study_other_donors"] = {
    t: {"nnz": v[0], "n": v[1], "n_donors": v[2], "n_donors_pos": v[3]} for t, v in ts["other_donors_by_tissue"].items()}
out["cellxgene"]["threshold_study_other_donors_detail"] = {
    k: {"nnz": v[0], "n": v[1], "pct": pct(v[0] / v[1])} for k, v in ts["other_donors_detail"].items()}
td = pd.read_csv(R / "cxg_threshold_donors.tsv", sep="\t", dtype={"donor_id": str})
out["cellxgene"]["threshold_donors"] = {r.donor_id: {"nnz": int(r.nnz), "n": int(r.n_cells), "pct": pct(r.nnz / r.n_cells)}
                                        for r in td.itertuples()}
top = td.sort_values("nnz", ascending=False).iloc[0]
out["cellxgene"]["threshold_top_donor"] = {"nnz": int(top.nnz), "n": int(top.n_cells), "pct": pct(top.nnz / top.n_cells)}
out["cellxgene"]["threshold_other_donors_n"] = int(td.n_cells.sum() - top.n_cells)
out["cellxgene"]["threshold_other_donors_nnz"] = int(td.nnz.sum() - top.nnz)
# hard-keratinized cell types (hair shaft, nail, filiform papilla), where GPRC5D toxicity arises: are any sampled?
ctx = pd.read_csv(R / "cxg_contexts.tsv", sep="\t")
hk = ctx[ctx.cell_type.fillna("").str.contains(r"hair|nail|trichocyte|root sheath|filiform", case=False, regex=True)]
out["cellxgene"]["n_hard_keratin_contexts"] = int(hk.cell_type_ontology_term_id.nunique())
hk_cells = hk.groupby(["cell_type", "tissue_general"]).n_cells.max()
out["cellxgene"]["hard_keratin_contexts"] = {f"{c} | {t}": int(n) for (c, t), n in hk_cells.items()}
out["cellxgene"]["hard_keratin_max_datasets"] = int(hk.n_datasets.max())
out["cellxgene"]["gprc5d_measured_in_hard_keratin"] = bool((hk.gene == "GPRC5D").any())
out["cellxgene"]["gprc5d_tongue_site_donors"] = cxg["site_donors"]["GPRC5D"]
out["cellxgene"]["site_donors"] = cxg["site_donors"]
out["cellxgene"]["site_donors_pos"] = cxg["site_donors_pos"]
out["cellxgene"]["dll3_opc_brain_pct"] = pct(cxg["dll3_opc_brain"]["frac"])
out["cellxgene"]["dll3_opc_brain_lb_3"] = round(cxg["dll3_opc_brain"]["lb"], 3)
out["cellxgene"]["dll3_opc_brain_above_lowest_recovered"] = bool(cxg["dll3_opc_brain"]["lb"] > cxg["recovered_min_lb"])
out["cellxgene"]["n_recovered_below_dll3"] = int(sum(
    1 for g in POS if g not in p["misses"] and cs.loc[g].lb < cxg["dll3_opc_brain"]["lb"]))

ev = hs[hs.evaluable.astype(bool)]
out["hpa"] = {
    "threshold_gene": hpa["threshold_gene"], "threshold_ctx": hpa["threshold_ctx"],
    "threshold_nnz": hpa["threshold_n_pos"], "threshold_n": hpa["threshold_n_cells"],
    "threshold_pct": pct(hpa["threshold_n_pos"] / hpa["threshold_n_cells"]),
    "threshold_lb": hpa["threshold_lb"], "threshold_lb_3": round(hpa["threshold_lb"], 3),
    "threshold_tissue_source": hpa["threshold_tissue_source"], "threshold_tissue_pubmed": hpa["threshold_tissue_pubmed"],
    "threshold_ncpm_1": round(hpa["threshold_ncpm"], 1),
    "n_evaluable": hpa["n_evaluable"], "n_miss": hpa["n_miss"], "misses": hpa["misses"],
    "n_miss_ncpm": hpa["n_miss_ncpm"], "misses_ncpm": hpa["misses_ncpm"], "not_evaluable": hpa["not_evaluable"],
    "n_miss_without_doubtful": int(ev[~ev.index.isin(DOUBTFUL)].miss.astype(bool).sum()),
    "n_evaluable_without_doubtful": int((~ev.index.isin(DOUBTFUL)).sum()),
    "sites": {g: site_block(hs, g, "n_pos", "n_cells") for g in ev.index},
    "hit_pct_min": pct(ev[~ev.miss.astype(bool)].frac.min()), "hit_pct_max": pct(ev[~ev.miss.astype(bool)].frac.max()),
    "n_clusters": hpa["n_clusters"], "n_tissues": hpa["n_tissues"], "n_neg_clusters": hpa["n_neg_clusters"],
    "tradeoff": hpa["tradeoff"],
    "wt1": {"nnz": int(hn.loc["WT1"].n_pos), "n": int(hn.loc["WT1"].n_cells), "pct": pct(hn.loc["WT1"].frac),
            "ctx": f"{hn.loc['WT1'].cell_type} | {hn.loc['WT1'].tissue}"},
}
for g in hpa["not_evaluable"]:
    r = hs.loc[g]
    out["hpa"][f"{g}_any_size"] = {"nnz": int(r.any_size_n_pos), "n": int(r.any_size_n_cells),
                                   "pct": pct(r.any_size_frac), "lb_3": round(float(r.any_size_lb), 3),
                                   "above_threshold": bool(r.any_size_lb > hpa["threshold_lb"])}

# GPRC5D site in the later Census release (04b_census_gprc5d.py)
c25 = json.load(open(R / "census2025_gprc5d.json"))


def c25_block(b):
    return {"ctx": b["ctx"], "nnz": b["nnz"], "n": b["n"], "pct": pct(b["frac"]), "lb_pct": pct_auto(b["lb"]),
            "n_donors": b["n_donors"], "n_donors_pos": b["n_donors_pos"], "n_datasets": b["n_datasets"],
            "below_all": all(b["below"].values()), "above_all": not any(b["below"].values()),
            "n_neg_ctx_flagged": b["n_neg_ctx_flagged"],
            "in_main_pool": all(d["in_main_pool"] for d in b["datasets"])}


tb = [b for b in c25["site_contexts"] if b["ctx"] == "basal cell | tongue"]
bg = c25["best_site_dataset_background"]
out["census2025"] = {
    "version": c25["census_version"], "tongue": c25_block(c25["tongue_epithelial_best"]),
    "tongue_basal": c25_block(tb[0]) if tb else None, "site_best": c25_block(c25["site_best"]),
    "tongue_keratinocyte_label_present": c25["tongue_keratinocyte_label_present"],
    "tongue_donors": c25["tongue_donors"], "tongue_collections": c25["tongue_collections"],
    "threshold_min_pct": pct_auto(c25["threshold_min"]), "threshold_min_key": c25["threshold_min_key"],
    "tongue_ratio_min_threshold_1": round(c25["tongue_epithelial_best"]["ratio_min_threshold_to_lb"], 1),
    "background": {"nonsite_nnz": bg["nonsite_nnz"], "nonsite_cells": bg["nonsite_cells"],
                   "nonsite_pct": pct(bg["nonsite_frac"]), "n_donors": bg["n_donors"],
                   "in_main_pool": bg["in_main_pool"], "neg_nnz": bg["neg_nnz"], "cells": bg["cells"]},
    "neg_max_lb_pct": {g: pct_auto(v["lb"]) for g, v in c25["neg_max_in_these_tissues"].items()},
    "neg_max_lb_pct_overall": max(pct_auto(v["lb"]) for v in c25["neg_max_in_these_tissues"].values()),
    "adult_normal_cells": c25["adult_normal_cells"], "adult_normal_datasets": c25["adult_normal_datasets"],
    "adult_normal_datasets_new": c25["adult_normal_datasets_new"],
}

# misses common to both collections
both = sorted(set(p["misses"]) & set(hpa["misses"]))
out["both_misses"] = both
out["both_misses_without_doubtful"] = [g for g in both if g not in DOUBTFUL]

# rule matrix for Figure 1E: which sites miss under each rule
rules = [("CELLxGENE", p["misses"], None),
         ("adult per cell", s["adult_rule_cell"]["misses"], None),
         ("without donor", s["without_threshold_donor"]["misses"], None),
         ("without study", s["without_threshold_study"]["misses"], None),
         ("two donors", s["two_donor_threshold"]["misses"], None),
         ("non-blood", s["nonhematopoietic_threshold"]["misses"], None),
         ("two datasets", s["replicated_threshold"]["misses"], None),
         ("HPA", hpa["misses"], hpa["not_evaluable"]),
         ("HPA nCPM", hpa["misses_ncpm"], hpa["not_evaluable"])]
out["rule_matrix"] = {"rules": [r[0] for r in rules],
                      "matrix": {g: [("na" if (na and g in na) else ("miss" if g in m else "hit")) for _, m, na in rules]
                                 for g in POS}}
out["rule_matrix"]["n_miss_per_rule"] = [len(m) for _, m, _ in rules]
out["rule_matrix"]["threshold_lb"] = [p["threshold_lb"], s["adult_rule_cell"]["threshold_lb"],
                                      s["without_threshold_donor"]["threshold_lb"],
                                      s["without_threshold_study"]["threshold_lb"], s["two_donor_threshold"]["threshold_lb"],
                                      s["nonhematopoietic_threshold"]["threshold_lb"],
                                      s["replicated_threshold"]["threshold_lb"], hpa["threshold_lb"], None]
out["rule_matrix"]["gprc5d_miss_all"] = all(v == "miss" for v in out["rule_matrix"]["matrix"]["GPRC5D"])

json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True)[:6000])
