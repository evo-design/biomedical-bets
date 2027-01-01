#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (reads results/ only)."""
import json

import numpy as np
import pandas as pd

from common import AN, RES


def p2(p):
    return float(f"{p:.2g}")


def r(x, k=4):
    return round(float(x), k)


N = {}
lead = pd.read_csv(RES / "finngen_lead.tsv", sep="\t").set_index("endpoint")
key = {"K11_HERING": "inguinal", "K11_HERNIA": "anyhernia", "K11_UMBHER": "umbilical", "K11_VENTHER": "ventral",
       "K11_FEMHER": "femoral", "O15_PREG_PROLONGED": "prolonged", "O15_PRETERM": "preterm"}
for ph, k in key.items():
    x = lead.loc[ph]
    N.update({f"fg_{k}_beta": r(x.beta), f"fg_{k}_se": r(x.se), f"fg_{k}_p": p2(x.p), f"fg_{k}_or": r(x["or"]),
              f"fg_{k}_or_lo": r(x.or_lo), f"fg_{k}_or_hi": r(x.or_hi), f"fg_{k}_cases": int(x.n_cases),
              f"fg_{k}_controls": int(x.n_controls)})
N["fg_lead_af_g"] = r(lead.loc["K11_HERING", "af_alt"], 3)
N["fg_lead_af_g_pct"] = round(100 * float(lead.loc["K11_HERING", "af_alt"]))

eqt = pd.read_csv(RES / "eqtl_lead.tsv", sep="\t").set_index("tissue")
for t in ["uterus", "adrenal"]:
    N.update({f"eqtl_{t}_beta": r(eqt.loc[t, "beta"], 3), f"eqtl_{t}_p": p2(eqt.loc[t, "p"]),
              f"eqtl_{t}_median_tpm": r(eqt.loc[t, "median_tpm"], 2)})

sx = pd.read_csv(RES / "choquet_sex.tsv", sep="\t").set_index("sex")
for s in ["men", "women"]:
    N.update({f"choquet_{s}_or": r(sx.loc[s, "or"], 3), f"choquet_{s}_or_lo": r(sx.loc[s, "or_lo"], 3),
              f"choquet_{s}_or_hi": r(sx.loc[s, "or_hi"], 3), f"choquet_{s}_p": p2(sx.loc[s, "p"])})
N["choquet_sex_z"] = r(abs(sx.z_difference.iloc[0]), 2)
N["choquet_sex_p_two_sided"] = p2(sx.p_difference_two_sided.iloc[0])

c = pd.read_csv(RES / "coloc_abf.tsv", sep="\t")
ag = c[c.kind == "AGTR2 eQTL"].set_index(["trait1", "trait2"])
tk = {"K11_HERING": "inguinal", "K11_HERNIA": "anyhernia", "O15_PREG_PROLONGED": "prolonged", "O15_PRETERM": "preterm"}
for (t1, t2), x in ag.iterrows():
    N[f"abf_{t1.split(':')[0]}_{tk[t2]}_h4"] = r(x.PP_H4, 3)
    N[f"abf_{t1.split(':')[0]}_{tk[t2]}_nsnps"] = int(x.n_snps)
oth = c[c.kind == "other gene eQTL"]
N["abf_other_h4_min"] = r(oth.PP_H4.min(), 2)
N["abf_other_h4_max"] = r(oth.PP_H4.max(), 2)
N["abf_other_n_genes"] = int(oth.trait1.str.split(":").str[1].nunique())
N["abf_agtr2_h4_min"] = r(ag.PP_H4.min(), 3)
N["abf_agtr2_h4_max"] = r(ag.PP_H4.max(), 3)
N["abf_posctrl_h4"] = r(c[c.kind == "positive control"].PP_H4.iloc[0], 3)
tp = c[c.kind == "trait pair"].iloc[0]
N["abf_traitpair_h4"] = r(tp.PP_H4, 3)
N["abf_traitpair_nsnps"] = int(tp.n_snps)

hv = pd.read_csv(RES / "hernia_vs_prolonged.tsv", sep="\t")
s = hv[(hv.p_hernia < 1e-5) | (hv.p_prolonged < 1e-5)]
N["zz_n_variants"] = len(hv)
N["zz_n_assoc"] = len(s)
N["zz_n_assoc_opposite"] = int((np.sign(s.z_hernia) != np.sign(s.z_prolonged)).sum())
N["zz_spearman_assoc"] = r(s[["z_hernia", "z_prolonged"]].corr(method="spearman").iloc[0, 1], 2)

pls3 = oth[oth.trait1.str.endswith(":PLS3")]
N["abf_pls3_h4_min"] = r(pls3.PP_H4.min(), 2)
N["abf_pls3_h4_max"] = r(pls3.PP_H4.max(), 2)

# extent of the hernia association block: variants within one log10 unit of the strongest FinnGen hernia P
reg = pd.read_csv(RES / "region_finngen.tsv", sep="\t")
hh = reg[reg.endpoint == "K11_HERING"].copy()
hh["ml"] = -np.log10(hh.p)
blk = hh[hh.ml >= hh.ml.max() - 1]
N["block_n_within_1log"] = len(blk)
N["block_start_mb"] = round(blk.pos.min() / 1e6, 3)
N["block_end_mb"] = round(blk.pos.max() / 1e6, 3)
N["block_span_kb"] = round((blk.pos.max() - blk.pos.min()) / 1e3)

# database lookups (02b_lookups.py): Open Targets colocalization and Zhang et al. rows; MGI Agtr2 phenotype terms
ot = pd.read_csv(RES / "opentargets_lookup.tsv", sep="\t").iloc[0]
N["ot_h4_hernia_gestation"] = r(ot.h4, 3)
oz = pd.read_csv(RES / "opentargets_zhang.tsv", sep="\t")
N["ot_zhang_n_rows"] = len(oz)
N["ot_zhang_n_rows_reversed"] = int((~oz.sign_agrees.astype(bool)).sum())
mg = pd.read_csv(RES / "mgi_agtr2_terms.tsv", sep="\t")
N["mgi_agtr2_n_genotypes"] = int(mg.n_agtr2_genotypes.iloc[0])
N["mgi_agtr2_n_terms"] = len(mg)
N["mgi_agtr2_n_terms_keyword"] = int(mg.keyword_match.astype(bool).sum())

json.dump(dict(sorted(N.items())), open(AN / "numbers.json", "w"), indent=1)
print(json.dumps(dict(sorted(N.items())), indent=1))
