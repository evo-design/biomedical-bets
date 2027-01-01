"""Collect every number shown on the page into numbers.json (rounded in code)."""
import json

import pandas as pd

from common import HERE, RES

co = json.load(open(RES / "coloc_summary.json"))
lo = json.load(open(RES / "locus_summary.json"))
hp = json.load(open(RES / "hpa_coexpression.json"))
mk = pd.read_csv(RES / "marker_rows.tsv", sep="\t").set_index("rsid")
cs = pd.read_csv(RES / "ot_credsets.tsv", sep="\t")
if cs["pubmedId"].isna().any():
    raise RuntimeError("credible sets without a PubMed ID: " + ", ".join(cs.loc[cs["pubmedId"].isna(), "studyId"]))
h4 = pd.read_csv(RES / "coloc_matrix_h4.tsv", sep="\t")
mem = pd.read_csv(RES / "ot_members.tsv", sep="\t")
shin = cs[cs.studyId == "GCST90243619"].set_index("leadVariantId")
SHIN2 = "17_4988661_G_A"  # the weaker, positively signed Shin 2014 signal
cl = pd.read_csv(RES / "coloc_matrix_clpp_all_genes.tsv", sep="\t")
cl["max_other"] = cl.drop(columns=["id", "study", "trait", "lead", "SLC52A1"]).max(axis=1)
cl["set"] = [r.study + ("_signal2" if r.lead == SHIN2 else "") for r in cl.itertuples()]
genes_in_block = pd.read_csv(RES / "locus_genes.tsv", sep="\t")
co_rows = pd.read_csv(RES / "ot_coloc.tsv", sep="\t").merge(cs[["id", "studyId"]], left_on="metab_locus", right_on="id")


def g2(x):
    return float(f"{x:.2g}")


def m(rs):
    r = mk.loc[rs]
    return {"aci_beta": round(r.aci_beta, 3), "aci_p": g2(r.aci_p), "nai_beta": round(r.nai_beta, 3), "nai_p": g2(r.nai_p),
            "eqtl_beta": None if pd.isna(r.eqtl_beta) else round(r.eqtl_beta, 2),
            "eqtl_p": None if pd.isna(r.eqtl_p) else g2(r.eqtl_p), "eaf": round(r.eaf, 2)}


n = {
    "main_set": {"n": co["main"]["n"], "beta": round(co["main"]["beta"], 3), "p": co["main"]["p"],
                 "pip": round(co["main"]["pip"], 3), "n_variants": co["main"]["n_variants"],
                 "max_other_clpp": round(co["main"]["max_other_clpp"], 2), "max_other_gene": co["main"]["max_other_gene"]},
    "gtex_colon": {"h4": round(co["gtex_colon"]["h4"], 3), "clpp": round(co["gtex_colon"]["clpp"], 3)},
    "enterocyte": {"h4": round(co["enterocyte"]["h4"], 3), "clpp": round(co["enterocyte"]["clpp"], 2)},
    "colonocyte_h4": round(co["colonocyte"]["h4"], 3), "ileal_goblet_h4": round(co["ileal_goblet"]["h4"], 3),
    "n_sets": co["n_sets"], "n_studies": co["n_studies"], "n_publications": int(cs["pubmedId"].nunique()),
    "n_sets_slc52a1_top": co["n_sets_slc52a1_top_clpp"],
    "slc52a1_coloc_h4_gt_0_9": co["slc52a1_h4_gt_0_9"], "slc52a1_coloc_signed": co["slc52a1_h4_gt_0_9_signed"],
    "slc52a1_coloc_concordant": co["slc52a1_h4_gt_0_9_concordant"],
    "slc52a1_coloc_discordant": co["slc52a1_h4_gt_0_9_discordant"],
    "shin_camta": {"beta": co["shin_camta"]["beta"], "camta2_clpp": round(co["shin_camta"]["camta2_clpp"], 2),
                   "slc52a1_clpp": round(co["shin_camta"]["slc52a1_clpp"], 3)},
    "shin_main": {"slc52a1_clpp": round(co["shin_main"]["slc52a1_clpp"], 3),
                  "max_other": round(co["shin_main"]["max_other"], 3)},
    "metsim": {"beta": co["metsim"]["beta"], "p": co["metsim"]["p"], "slc52a1_clpp": round(co["metsim"]["slc52a1_clpp"], 2),
               "eno3_clpp": round(co["metsim"]["max_other"], 2)},
    "x12688": {"beta": round(co["x12688"]["beta"], 3), "pip": round(co["x12688"]["pip"], 2)},
    "rs2304445_pip": {k: round(v, 2) for k, v in co["rs2304445_pip"].items()},
    "clsa": {"rs10445262": m("rs10445262"), "rs2304445": m("rs2304445"), "rs34556430": m("rs34556430"),
             "rs34548580": m("rs34548580"),
             "aci_lead_beta": round(lo["aci_lead"]["beta"], 3), "aci_lead_p": g2(lo["aci_lead"]["p"])},
    "locus": {"n_variants": lo["n_variants"], "n_with_eqtl": lo["n_with_eqtl"], "r_z": round(lo["r_z"], 2),
              "eqtl_lead_is_rs10445262": lo["eqtl_lead"]["rsid"] == "rs10445262"},
    "hpa": {"rho_aoc1": round(hp["rho_AOC1"], 2), "p_aoc1": g2(hp["p_AOC1"]), "n_tissues": hp["n_tissues"],
            "aoc1_rank": hp["aoc1_rank"], "n_genes_ranked": hp["n_genes_ranked"],
            "rho_slc52a2": round(hp["rho_SLC52A2"], 2), "rho_paox": round(hp["rho_PAOX"], 2)},
    "sizes": {r.studyId: int(r.nSamples) for r in cs.drop_duplicates("studyId").itertuples()},
    "shin_p": {"signal1": g2(shin.loc["17_5027076_G_C", "lead_pValueMantissa"] * 10.0 ** shin.loc["17_5027076_G_C", "lead_pValueExponent"]),
               "signal2": g2(shin.loc[SHIN2, "lead_pValueMantissa"] * 10.0 ** shin.loc[SHIN2, "lead_pValueExponent"])},
    "slc52a1_h4": {"min_other_sets": round(float(h4.loc[h4.lead != SHIN2, "SLC52A1"].min()), 3),
                   "shin_signal2": round(float(h4.loc[h4.lead == SHIN2, "SLC52A1"].iloc[0]), 2)},
    "clpp_by_set": {r.set: {"slc52a1": round(r.SLC52A1, 2),
                            "max_other": round(float(r.max_other), 2)} for r in cl.itertuples()},
    "set_leads": {r.studyId + ("_signal2" if r.leadVariantId == SHIN2 else ""):
                  {"lead": r.leadVariantId, "pip": round(r.lead_posteriorProbability, 2), "n_variants": int(r.n_variants),
                   "eaf": round(r.lead_effectAlleleFrequency, 2),
                   "beta": round(r.lead_reportedBeta, 3), "p": g2(r.lead_pValueMantissa * 10.0 ** r.lead_pValueExponent)}
                  for r in cs.itertuples()},
    "rs10445262_pip": {r.studyId: round(r.posteriorProbability, 2) for r in
                       mem[mem.variantId == "17_5039881_A_G"].merge(cs[["id", "studyId"]], left_on="credibleSetId",
                                                                    right_on="id").itertuples()},
    "rnf167_max_clpp": round(float(cl.RNF167.max()), 2),
    # credible sets that do not contain rs10445262, and sets in which RNF167 expression also colocalizes above H4 0.9
    "n_sets_without_rs10445262": int((~cs.id.isin(mem.loc[mem.variantId == "17_5039881_A_G", "credibleSetId"])).sum()),
    "n_sets_rnf167_h4_gt_0_9": int((pd.read_csv(RES / "coloc_matrix_h4_all_genes.tsv", sep="\t").RNF167 > 0.9).sum()),
    "hpa_top": {"slc52a1": {k: v for k, v in hp["slc52a1_top_tissues"].items() if k in ("duodenum", "small intestine")},
                "aoc1": {k: v for k, v in hp["aoc1_top_tissues"].items() if k in ("placenta", "small intestine", "duodenum")}},
    "n_block_genes": len(genes_in_block), "n_genes_with_coloc": co["n_genes_with_coloc"],
    "gtex_v8_colon_donors": lo["eqtl_n_donors"],
    "params": {"clpp_show": 0.05, "h4": 0.9, "window_start_mb": 4.7, "window_end_mb": 5.4, "ci": 95},
}
# where the highest SLC52A1 CLPP of the METSIM sets comes from, and the best value in gut tissues and cells
GUT = r"colon|intestin|ileum|ibdverse|rectum"
sl = co_rows[(co_rows.partner_symbol == "SLC52A1") & co_rows.clpp.notna()]
n["metsim_slc52a1_source"] = {}
for sid in ("GCST90139482", "GCST90139526"):
    x = sl[sl.studyId == sid].sort_values("clpp", ascending=False)
    gut = x[x.partner_study.str.contains(GUT, case=False)]
    n["metsim_slc52a1_source"][sid] = {"top_study": x.partner_study.iloc[0], "top_clpp": round(float(x.clpp.iloc[0]), 2),
                                       "best_gut_study": gut.partner_study.iloc[0],
                                       "best_gut_clpp": round(float(gut.clpp.iloc[0]), 2)}
# the SLC52A1 colocalizations above H4 0.9 come from few metabolite sets and QTL datasets
h = sl[sl.h4 > 0.9]
assert len(h) == co["slc52a1_h4_gt_0_9"]
n["slc52a1_coloc_h4_gt_0_9_n_metab_sets"] = int(h.metab_locus.nunique())
n["slc52a1_coloc_h4_gt_0_9_n_qtl_datasets"] = int(h.partner_study.nunique())
n["fine_mapping"] = {r.studyId + ("_signal2" if r.leadVariantId == SHIN2 else ""): r.fineMappingMethod
                     for r in cs.itertuples()}
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
