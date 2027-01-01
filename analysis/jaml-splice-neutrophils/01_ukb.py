"""Step 1. UK Biobank exomes (Genebass): JAML predicted loss-of-function (pLoF) burden across blood traits, the
missense|LC burden for neutrophils, and the single-variant results behind the pLoF burden, including the share carried
by the splice-acceptor allele rs141143931 and the count-raising missense Arg119His.

Outputs (results/):
  ukb_burden.tsv         gene-level burden rows (pLoF for the traits in common.TRAITS; missense|LC for neutrophils)
  ukb_plof_variants.tsv  one row per LOFTEE high-confidence pLoF variant with neutrophil and white-cell results
  ukb_ivw.tsv            inverse-variance weighted per-allele effects: all pLoF, the splice allele alone, the other
                         pLoF variants, variants seen at least 3 times and leave-top-out among them
  ukb_named_variants.tsv the splice allele, Arg119His and the FinnGen frameshift as recorded by Genebass
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ENSG, FG_FS, GB, R119H, RES, SPLICE, TRAITS, VA_TRAITS, ivw, write_tsv, z_from_p  # noqa: E402

# ------------------------------------------------------------------ gene-level burden rows
rows = []
for mask, fn, codes in (("pLoF", "phewas_JAML_pLoF.json", list(TRAITS)),
                        ("missense|LC", "phewas_JAML_missenseLC.json", ["30140", "30000"])):
    pw = pd.DataFrame(json.load(open(GB / fn))["phewas"])
    pw["phenocode"] = pw.phenocode.astype(str)
    for code in codes:
        s = pw[(pw.phenocode == code) & (pw.trait_type == "continuous") & (pw.pheno_sex == "both_sexes")
               & (pw.modifier.fillna("") == "irnt") & (pw.annotation == mask) & (pw.gene_id == ENSG)]
        if len(s) != 1:
            raise RuntimeError(f"{len(s)} Genebass {mask} rows for {code}")
        s = s.iloc[0]
        rows.append(dict(mask=mask, phenocode=code, trait=TRAITS[code], beta_burden=float(s.BETA_Burden),
                         p_burden=float(s.Pvalue_Burden),
                         z_burden=float(z_from_p(float(s.BETA_Burden), float(s.Pvalue_Burden))),
                         p_skato=float(s.Pvalue), n_variants_tested=int(s.total_variants)))
burden = pd.DataFrame(rows)
write_tsv(burden, RES / "ukb_burden.tsv")

# ------------------------------------------------------------------ variants
vq = pd.DataFrame(json.load(open(GB / "variant-qc_JAML.json")))
if vq.variant_id.duplicated().any():
    raise RuntimeError("duplicated variant ids in Genebass variant QC")
va = {}
for code, short in VA_TRAITS.items():
    t = pd.DataFrame(json.load(open(GB / f"variant-associations_JAML_continuous-{code}-both_sexes--irnt.json")))
    if t.empty:
        raise RuntimeError(f"no variant associations for {code}")
    va[short] = t[["variant_id", "AC", "AF", "BETA", "Pvalue"]].rename(
        columns={"AC": f"AC_{short}", "AF": f"AF_{short}", "BETA": f"beta_{short}", "Pvalue": f"p_{short}"})

named = vq[vq.variant_id.isin([SPLICE, R119H, FG_FS])][
    ["variant_id", "rsid", "consequence", "hgvsc", "hgvsp", "lof", "lof_filter", "allele_count"]]
for short, t in va.items():
    named = named.merge(t, on="variant_id", how="left")
named = named.sort_values("variant_id").reset_index(drop=True)
if set(named.variant_id) != {SPLICE, R119H, FG_FS}:
    raise RuntimeError("a named variant is missing from the Genebass variant QC")
for short in VA_TRAITS.values():
    named[f"se_{short}"] = np.abs(named[f"beta_{short}"] / z_from_p(named[f"beta_{short}"], named[f"p_{short}"]))
write_tsv(named, RES / "ukb_named_variants.tsv")

hc = vq[vq.lof == "HC"][["variant_id", "rsid", "consequence", "hgvsc", "hgvsp"]].copy()
print(f"{len(hc)} LOFTEE high-confidence pLoF variants in variant QC", flush=True)
for short, t in va.items():
    hc = hc.merge(t, on="variant_id", how="left")
n_missing = int(hc.beta_neut.isna().sum())
print(f"{n_missing} high-confidence variants have no single-variant result (not tested); dropped", flush=True)
hc = hc[hc.beta_neut.notna()].copy()
for short in VA_TRAITS.values():
    hc[f"se_{short}"] = np.abs(hc[f"beta_{short}"] / z_from_p(hc[f"beta_{short}"], hc[f"p_{short}"]))
hc["AC"] = hc.AC_neut
hc["pos"] = hc.variant_id.str.split("-").str[1].astype(int)
hc = hc.sort_values("pos").reset_index(drop=True)
write_tsv(hc, RES / "ukb_plof_variants.tsv")

# ------------------------------------------------------------------ IVW subsets
rows = []
for short in VA_TRAITS.values():
    v = hc[np.isfinite(hc[f"se_{short}"]) & (hc[f"se_{short}"] > 0)]
    if len(v) < len(hc):
        print(f"WARN {short}: {len(hc) - len(v)} variants with P = 1 (SE undefined) left out of IVW", flush=True)
    a = v.AC.round()
    top3 = v[a >= 3].sort_values(f"p_{short}").iloc[0].variant_id
    subsets = {"all": v, "splice_only": v[v.variant_id == SPLICE], "without_splice": v[v.variant_id != SPLICE],
               "AC3plus": v[a >= 3], "AC3plus_minus_top": v[(a >= 3) & (v.variant_id != top3)]}
    for label, s in subsets.items():
        b, se, z = ivw(s[f"beta_{short}"], s[f"se_{short}"])
        rows.append(dict(trait=short, subset=label, n_variants=len(s), sum_AC=float(s.AC.sum()), beta=b, se=se, z=z,
                         p_two_sided=float(2 * norm.sf(abs(z))), p_one_sided_lower=float(norm.cdf(z)),
                         top_variant_removed=top3 if label == "AC3plus_minus_top" else ""))
ivwt = pd.DataFrame(rows)
write_tsv(ivwt, RES / "ukb_ivw.tsv")
print(ivwt.drop(columns="top_variant_removed").round(5).to_string(), flush=True)
print(burden.round(5).to_string(), flush=True)
print(named.T.to_string(), flush=True)
