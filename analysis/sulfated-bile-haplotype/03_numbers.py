"""Collect every number shown on the page into numbers.json (read by the figure scripts and tools/check_numbers.py)."""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import GTEX_GENES, HERE, MODULE, OTHER_EPI, RES, SITES  # noqa: E402

P = pd.read_csv(RES / "protein_effects.tsv", sep="\t")
G = pd.read_csv(RES / "gallstone_effects.tsv", sep="\t")
C = pd.read_csv(RES / "ot_credible_sets.tsv", sep="\t")
K = pd.read_csv(RES / "coloc.tsv", sep="\t")
X = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
S = pd.read_csv(RES / "gtex_significant.tsv", sep="\t")

SITE = "17q11.2"
# short labels of the six sulfated bile acid credible sets that contain rs11656408
BA_LABEL = {"GCST90245229": "GCDCA-3S plasma (Surendran)", "GCST90265282": "GCDCA-3S plasma (Schlosser)",
            "GCST90265283": "GCDCA-3S urine (Schlosser)", "GCST90266036": "TCDCA-3S plasma (Schlosser)",
            "GCST90266037": "TCDCA-3S urine (Schlosser)", "GCST90200242": "TCDCA-3S plasma (Chen)"}


def ci(b, se):
    return {"beta": b, "se": se, "lo": b - 1.96 * se, "hi": b + 1.96 * se}


N = {}
# ---------------------------------------------------------------- plasma proteins at rs11656408-G
q = P[P.site == SITE]
N["n_loya"] = int(q.n.iloc[0])
N["n_module"], N["n_other_epi"] = len(MODULE), len(OTHER_EPI)
N["n_epi_shown"] = len(MODULE) + len(OTHER_EPI)
N["proteins"] = {r.protein: {**ci(r.beta, r.se), "p": r.p, "group": r.group} for r in q.itertuples()}
mod = q[q.group == "module"]
oth = q[q.group == "other"]
N["module_mean_beta"] = float(mod.beta.mean())
N["module_min_beta"], N["module_max_beta"] = float(mod.beta.min()), float(mod.beta.max())
N["module_max_p"] = float(mod.p.max())
N["other_n_p_below_1e5"] = int((oth.p < 1e-5).sum())
N["other_n_abs_beta_below_0.02"] = int((oth.beta.abs() < 0.02).sum())
N["other_max_beta"] = float(oth.beta.max())
if N["proteins"]["BLMH"]["p"] > 1e-300:
    raise RuntimeError("the BLMH cis-pQTL is expected below the floating-point floor")

# ---------------------------------------------------------------- sulfated bile acids
ba = C[C.kind == "cdca_sulfate"].copy()
N["bile_acids"] = {BA_LABEL[r.studyId]: {**ci(r.g_beta, r.g_se), "p": r.g_p, "n": int(r.n), "fluid": r.fluid,
                                         "acid": r.acid, "study": r.studyId, "lead": r.lead_rs,
                                         "pip": r.var_pip, "file_beta": r.gc_beta, "file_p": r.gc_p}
                   for r in ba.itertuples()}
N["n_ba_sets"] = len(ba)
N["n_ba_sets_led_by_variant"] = int((ba.lead_rs == "rs11656408").sum())
N["ba_min_p"], N["ba_max_p"] = float(ba.g_p.min()), float(ba.g_p.max())
N["ba_min_beta"], N["ba_max_beta"] = float(ba.g_beta.min()), float(ba.g_beta.max())
chen = ba[ba.studyId == "GCST90200242"].iloc[0]
N["chen_tcdca3s_lead"] = {"lead": chen.lead_rs, "beta": chen.lead_beta, "p": chen.lead_p}

# ---------------------------------------------------------------- TMIGD1 and BLMH QTLs that contain the variant
tm = C[C.kind == "qtl_TMIGD1"]
N["cedar_tmigd1"] = {r.biosample: {"lead": r.lead_rs, "lead_beta": r.lead_beta, "lead_p": r.lead_p,
                                   "var_beta": r.var_beta, "n": int(r.n)} for r in tm.itertuples()}
bl = C[C.kind == "qtl_BLMH"]
N["blmh_qtl"] = {"n_sets": int(len(bl)), "n_sets_negative": int((bl.var_beta < 0).sum()),
                 "biosamples": sorted(set(bl.biosample)), "min_var_beta": float(bl.var_beta.min()),
                 "max_var_beta": float(bl.var_beta.max())}

# ---------------------------------------------------------------- colocalisation
COLS = {  # column of the coloc matrix -> rows of coloc.tsv
    "TMIGD1 colon": lambda d: d[(d.kind == "qtl_TMIGD1") & (d.other_project == "CEDAR")
                                & (d.other_biosample == "transverse colon")],
    "TMIGD1 rectum": lambda d: d[(d.kind == "qtl_TMIGD1") & (d.other_project == "CEDAR")
                                 & (d.other_biosample == "rectum")],
    "TMIGD1 ileal enterocytes": lambda d: d[(d.kind == "qtl_TMIGD1") & (d.other_type == "sceqtl")],
    "BLMH eQTL": lambda d: d[d.kind == "qtl_BLMH"],
    "BLMH plasma": lambda d: d[(d.kind == "ukbppp_pqtl") & (d.other_target == "BLMH")],
    "EPCAM plasma": lambda d: d[(d.kind == "ukbppp_pqtl") & (d.other_target == "EPCAM")],
    "GPA33 plasma": lambda d: d[(d.kind == "ukbppp_pqtl") & (d.other_target == "GPA33")],
}
sl2study = dict(zip(ba.studyLocusId, ba.studyId))
N["coloc"] = {}
for sl, d in K[K.self_kind == "cdca_sulfate"].groupby("self_studyLocusId"):
    lab = BA_LABEL[sl2study[sl]]
    N["coloc"][lab] = {}
    for col, f in COLS.items():
        x = f(d)
        if len(x):
            top = x.loc[x.h4.idxmax()]
            N["coloc"][lab][col] = {"h4": float(top.h4), "n_pairs": int(len(x)), "project": top.other_project,
                                    "biosample": top.other_biosample, "sign": int(top.beta_ratio_sign)}
        else:
            N["coloc"][lab][col] = None
bq = K[(K.self_kind == "cdca_sulfate") & (K.kind == "qtl_BLMH")]
N["coloc_blmh_eqtl"] = {"n_pairs": int(len(bq)), "n_pairs_ge_0.8": int((bq.h4 >= 0.8).sum()),
                        "max_h4": float(bq.h4.max())}
tq = K[(K.self_kind == "cdca_sulfate") & (K.kind == "qtl_TMIGD1") & (K.other_project == "CEDAR")
       & K.other_biosample.isin(["transverse colon", "rectum"])]
N["coloc_tmigd1_cedar"] = {"n_pairs": int(len(tq)), "max_h4": float(tq.h4.max()), "min_h4": float(tq.h4.min())}
# sign of the effect ratio between the bile acid and each partner: +1 when the G allele moves both the same way
sg = K[(K.self_kind == "cdca_sulfate") & K.kind.isin(["qtl_TMIGD1", "qtl_BLMH", "ukbppp_pqtl"])]
N["coloc_sign_by_partner"] = {k: sorted(set(int(v) for v in x.beta_ratio_sign.dropna()))
                              for k, x in sg.groupby("kind")}
# UKB-PPP protein credible sets that colocalise with the sulfated bile acid sets (best pair per protein)
pq = K[(K.self_kind == "cdca_sulfate") & (K.kind == "ukbppp_pqtl")]
N["coloc_pqtl_by_protein"] = {t: {"max_h4": float(x.h4.max()), "min_h4": float(x.h4.min()), "n_pairs": int(len(x))}
                              for t, x in pq.groupby("other_target")}
mods = [t for t in MODULE if t in N["coloc_pqtl_by_protein"]]
N["coloc_pqtl_module_n_proteins"] = len(mods)
N["coloc_pqtl_module_max_h4"] = max(N["coloc_pqtl_by_protein"][t]["max_h4"] for t in mods)
N["coloc_pqtl_module_min_h4"] = min(N["coloc_pqtl_by_protein"][t]["min_h4"] for t in mods)
# BLMH expression in intestinal epithelial cells (single-cell eQTLs, IBDverse) and elsewhere
gut = bq[bq.other_project == "OTAR2057_IBDverse"]
gut8 = gut[gut.h4 >= 0.8]
N["coloc_blmh_gut_epithelium"] = {"n_pairs_ge_0.8": int(len(gut8)), "max_h4": float(gut8.h4.max()),
                                  "signs": sorted(set(int(v) for v in gut8.beta_ratio_sign)),
                                  "biosamples": sorted(set(gut8.other_biosample))}
rest8 = bq[(bq.other_project != "OTAR2057_IBDverse") & (bq.h4 >= 0.8)]
N["coloc_blmh_elsewhere"] = {"n_pairs_ge_0.8": int(len(rest8)), "n_negative": int((rest8.beta_ratio_sign < 0).sum())}
# gene-level QTLs (eQTL Catalogue "_ge_" and "_microarray_" studies) versus transcript, exon, and splicing QTLs,
# whose signs need not agree with the gene-level effect
lvl = rest8.other_study.str.extract(r"_(ge|microarray|tx|txrev|exon|leafcutter|majiq)_", expand=False)
if lvl.isna().any():
    raise RuntimeError(f"unclassified BLMH QTL studies: {sorted(set(rest8.other_study[lvl.isna()]))}")
gl = rest8[lvl.isin(["ge", "microarray"])]
pos = rest8[rest8.beta_ratio_sign > 0]
pos_lvl = lvl[rest8.beta_ratio_sign > 0]
N["coloc_blmh_elsewhere"].update({
    "n_gene_level": int(len(gl)), "n_gene_level_negative": int((gl.beta_ratio_sign < 0).sum()),
    "n_positive": int(len(pos)),
    "n_positive_transcript_level": int(pos_lvl.isin(["tx", "txrev", "exon", "leafcutter", "majiq"]).sum()),
    "n_positive_stem_cell": int(pos.other_biosample.str.contains("stem cell").sum()),
    "n_stem_cell_negative": int(((rest8.beta_ratio_sign < 0) & rest8.other_biosample.str.contains("stem cell")).sum())})
# pairs count each of the six bile acid credible sets separately; the distinct BLMH QTL credible sets behind them
N["coloc_blmh_distinct_sets"] = {"all": int(bq.other_studyLocusId.nunique()),
                                 "ge_0.8": int(bq[bq.h4 >= 0.8].other_studyLocusId.nunique()),
                                 "gut_ge_0.8": int(gut8.other_studyLocusId.nunique()),
                                 "elsewhere_ge_0.8": int(rest8.other_studyLocusId.nunique()),
                                 "gene_level": int(gl.other_studyLocusId.nunique()),
                                 "positive": int(pos.other_studyLocusId.nunique())}
N["n_bile_acid_sets"] = int(bq.self_studyLocusId.nunique())
pp = {}
for prot in ("EPCAM", "GPA33"):
    d = K[(K.self_kind == "ukbppp_pqtl") & (K.self_target == prot)]
    pp[prot] = {"lead": d.self_trait.iloc[0].split("lead ")[1].rstrip(")"),
                "ba_h4": {r.other_trait: float(r.h4) for r in d.itertuples()},
                "max_cdca_h4": float(d[d.kind == "cdca_sulfate"].h4.max())}
N["ppp_17q"] = pp
N["ppp_17q_lead_beta"] = {}
for prot in ("EPCAM", "GPA33"):
    st = K[(K.kind == "ukbppp_pqtl") & (K.other_target == prot)]
    if len(st):
        N["ppp_17q_lead_beta"][prot] = {"lead": st.other_lead_rs.iloc[0], "beta": float(st.other_beta.iloc[0])}

# Chen et al. plasma GCDCA-3S credible set (GCST90200022): led by rs3794806, it does not contain rs11656408 and so is
# not among the six bile acid sets above; its colocalizations with those sets and with EpCAM
ch = K[K.other_study == "GCST90200022"]
chb = ch[ch.self_kind == "cdca_sulfate"]
N["chen_gcdca3s_set"] = {"lead": ch.other_lead_rs.iloc[0], "n_bile_acid_pairs": len(chb),
                         "h4_min": float(chb.h4.min()), "h4_max": float(chb.h4.max()),
                         "n_bile_acid_pairs_h4_ge_08": int((chb.h4 >= 0.8).sum()),
                         "h4_min_of_those_ge_08": float(chb[chb.h4 >= 0.8].h4.min()),
                         "h4_epcam": float(ch[ch.self_target == "EPCAM"].h4.iloc[0])}
# lead variant of the plasma bleomycin hydrolase (cis) credible set that colocalizes with the bile acids
bl = K[K.other_study.str.startswith("UKB_PPP_EUR_BLMH", na=False)]
N["blmh_pqtl_lead"] = bl.other_lead_rs.iloc[0]

# ---------------------------------------------------------------- GTEx v8
N["gtex_v8"] = {f"{r.gene}_{r.tissue}": {**ci(r.nes, r.se), "p": r.p, "n": int(r.n)} for r in X.itertuples()}
N["gtex_v8_significant"] = {"BLMH_n_tissues": int((S.gene == "BLMH").sum()),
                            "TMIGD1_n_tissues": int((S.gene == "TMIGD1").sum()),
                            "BLMH_all_negative": bool((S[S.gene == "BLMH"].nes < 0).all()),
                            "other_genes": sorted(set(S.gene) - {"BLMH", "TMIGD1"}),
                            "n_other_genes": len(set(S.gene) - {"BLMH", "TMIGD1"}),
                            "BLMH_fibroblasts": S[(S.gene == "BLMH")
                                                  & (S.tissue == "Cells_Cultured_fibroblasts")].iloc[0][
                                ["nes", "p"]].to_dict()}

# ---------------------------------------------------------------- gallstone disease at rs11656408-G
g = G[G.site == SITE]
N["gallstones"] = {r.cohort: {"beta": r.beta, "se": r.se, "p": r.p, "or": math.exp(r.beta)} for r in g.itertuples()}

# ---------------------------------------------------------------- gene positions (GENCODE v26 via GTEx) for the schematic
gpos = pd.read_csv(RES / "gene_positions.tsv", sep="\t").set_index("gene")   # written by 02_tables.py
N["genes"] = {}
for gname in GTEX_GENES:
    r = gpos.loc[gname]
    N["genes"][gname] = {"start": int(r["start"]), "end": int(r["end"]), "strand": r["strand"]}
N["variant_pos"] = SITES[SITE][1]
N["kb_to_tmigd1_3prime"] = (N["genes"]["TMIGD1"]["start"] - N["variant_pos"]) / 1000
N["kb_to_blmh_tss"] = (N["variant_pos"] - N["genes"]["BLMH"]["end"]) / 1000

def no_nan(x):
    """NaN (no value, for example a study without a harmonized file) is written as null, which strict JSON allows."""
    if isinstance(x, dict):
        return {k: no_nan(v) for k, v in x.items()}
    if isinstance(x, list):
        return [no_nan(v) for v in x]
    if isinstance(x, float) and math.isnan(x):
        return None
    return x


(HERE / "numbers.json").write_text(json.dumps(no_nan(N), indent=1, sort_keys=True, default=float, allow_nan=False)
                                   + "\n")
print(json.dumps({k: N[k] for k in ("bile_acids", "coloc", "ppp_17q", "cedar_tmigd1", "gtex_v8_significant")},
                 indent=1, default=float))
