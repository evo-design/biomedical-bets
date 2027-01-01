"""UK Biobank exomes (Genebass): STK10 predicted loss-of-function (pLoF) burden and allelic series.

Inputs (dl/genebass/): gene PheWAS for the pLoF burden set, variant QC (LOFTEE calls) and variant-level
associations with lymphocyte count (field 30120, inverse-rank-normalised, both sexes).
Outputs (results/):
  ukb_burden_blood_traits.tsv     pLoF burden beta and P for the blood-count traits
  ukb_hc_plof_variants.tsv        every LOFTEE high-confidence pLoF variant with an association, protein position
  ukb_allelic_series.json         direction counts, inverse-variance-weighted per-allele effects, leave-top-out
"""
import json

import numpy as np
import pandas as pd

from common import DL, RES, codon_from_hgvs, dump, ivw, se_from_p

# ------------------------------------------------------------------ gene-level burden, blood-count traits
TRAITS = {  # UK Biobank field: label (inverse-rank-normalised where Genebass provides it)
    "30120": "Lymphocyte count", "30180": "Lymphocyte percentage", "30000": "White cell count",
    "30140": "Neutrophil count", "30200": "Neutrophil percentage", "30130": "Monocyte count",
    "30150": "Eosinophil count", "30160": "Basophil count",
}
ph = pd.DataFrame(json.load(open(DL / "genebass" / "phewas_STK10_pLoF.json"))["phewas"])
ph = ph[(ph.trait_type == "continuous") & (ph.pheno_sex == "both_sexes") & ph.phenocode.astype(str).isin(TRAITS)].copy()
ph["phenocode"] = ph.phenocode.astype(str)
# One row per trait: the inverse-rank-normalised analysis where it exists (basophil count has only the raw one).
ph["pref"] = (ph.modifier == "irnt").astype(int)
ph = ph.sort_values(["phenocode", "pref"], ascending=[True, False]).drop_duplicates("phenocode")
if set(ph.phenocode) != set(TRAITS):
    raise SystemExit(f"missing Genebass traits: {set(TRAITS) - set(ph.phenocode)}")
ph["trait"] = ph.phenocode.map(TRAITS)
bur = ph[["phenocode", "trait", "modifier", "BETA_Burden", "Pvalue_Burden", "total_variants"]].copy()
bur["order"] = bur.phenocode.map({k: i for i, k in enumerate(TRAITS)})
bur = bur.sort_values("order").drop(columns="order")
bur.to_csv(RES / "ukb_burden_blood_traits.tsv", sep="\t", index=False)
print(bur.to_string(), flush=True)

# ------------------------------------------------------------------ variant-level allelic series
vq = pd.DataFrame(json.load(open(DL / "genebass" / "variant_qc_STK10.json")))
va = pd.DataFrame(json.load(open(DL / "genebass" / "variant_assoc_STK10_30120.json")))
hc = vq[vq.lof == "HC"][["variant_id", "consequence", "hgvs", "hgvsp", "hgvsc", "allele_count"]]
v = hc.merge(va, on="variant_id", how="inner")
v = v[v.Pvalue.notna() & v.BETA.notna()].copy()
v["se"] = se_from_p(v.BETA, v.Pvalue)
v["protein_pos"] = [codon_from_hgvs(p, c) for p, c in zip(v.hgvsp, v.hgvsc)]
v = v.sort_values(["protein_pos", "variant_id"]).reset_index(drop=True)
v.to_csv(RES / "ukb_hc_plof_variants.tsv", sep="\t", index=False)
print(f"LOFTEE-HC pLoF variants in QC {len(hc)}, with an association {len(v)}, total carriers' alleles {v.AC.sum():.0f}", flush=True)

out = dict(n_hc_qc=int(len(hc)), n_hc_assoc=int(len(v)), total_ac=float(v.AC.sum()))
for label, d in [("all", v), ("ac3", v[v.AC >= 3])]:
    s = d[d.Pvalue < 0.05]
    out[f"n_{label}"] = int(len(d))
    out[f"neg_p05_{label}"] = int((s.BETA < 0).sum())
    out[f"pos_p05_{label}"] = int((s.BETA > 0).sum())
    out[f"neg_any_{label}"] = int((d.BETA < 0).sum())
    out[f"pos_any_{label}"] = int((d.BETA > 0).sum())
v3 = v[v.AC >= 3]
top = v3.sort_values("Pvalue").iloc[0]
out["top_variant"] = dict(variant_id=top.variant_id, hgvs=top.hgvs, AC=float(top.AC), beta=float(top.BETA), p=float(top.Pvalue))
out["ivw_all"] = ivw(v.BETA, v.se)
out["ivw_ac3"] = ivw(v3.BETA, v3.se)
out["ivw_ac3_leave_top_out"] = ivw(v3[v3.variant_id != top.variant_id].BETA, v3[v3.variant_id != top.variant_id].se)
opp = v[(v.Pvalue < 0.05) & (v.BETA > 0)]
out["opposite_variants"] = [dict(variant_id=r.variant_id, hgvs=r.hgvs, AC=float(r.AC), beta=float(r.BETA), p=float(r.Pvalue))
                            for r in opp.itertuples()]
fs = v[v.variant_id == "5-172093772-AG-A"]
if len(fs) != 1:
    raise SystemExit("the FinnGen frameshift is not among the UK Biobank HC pLoF variants")
out["finngen_frameshift_in_ukb"] = dict(AC=float(fs.AC.iloc[0]), beta=float(fs.BETA.iloc[0]), se=float(fs.se.iloc[0]),
                                        p=float(fs.Pvalue.iloc[0]), hgvs=fs.hgvs.iloc[0])
dump(out, "ukb_allelic_series.json")
print(json.dumps(out, indent=1), flush=True)
