#!/usr/bin/env python3
"""Genebass gene-burden rows and the allelic series of ATP13A1 predicted loss-of-function (pLoF) variants.

Inputs (DL/genebass/, from 00_fetch_api.py): gene PheWAS for the pLoF, missense|LC and synonymous burden sets, the
pLoF gene QC table (genomic control lambda of every gene), the phenotype list, per-variant QC (LOFTEE annotation) and per-variant association results for four platelet traits.

Outputs (results/):
  burden_rows.tsv          burden beta, P, z, approximate SE and per-allele effect (25 x beta, SD units) for the
                           traits in common.TRAITS and the three burden sets
  variants_<field>.tsv     high-confidence (HC) pLoF variants with their single-variant results, by trait
  reference_genes.tsv      the same pLoF burden rows (platelet count, plateletcrit, mean platelet volume) for ATP13A1
                           and two reference genes of inherited macrothrombocytopenia
  allelic_series.tsv       inverse-variance weighted (IVW) per-allele effect, top variant, leave-top-out, and the
                           variants with at least 3 alleles, by trait
  numbers_burden.json      values used in the text
"""
import numpy as np
import pandas as pd
from scipy.stats import norm, binomtest

from common import (DL, RES, ENSG, GENE, TRAITS, VA_TRAITS, BURDEN_WEIGHT, REF_GENES, load_json, z_from_p, ivw,
                    write_json, phewas_rows)

RES.mkdir(parents=True, exist_ok=True)
THRESH = 6.7e-7          # Genebass exome-wide burden threshold
AC_MIN = 3               # variants with at least this many alleles enter the per-variant tests

# ------------------------------------------------------------------ gene-level burden rows
ph = pd.DataFrame(load_json(DL / "genebass" / "phenotypes.json"))
ph["key"] = (ph.trait_type + "-" + ph.phenocode.astype(str) + "-" + ph.pheno_sex + "-" + ph.coding.fillna("").astype(str)
             + "-" + ph.modifier.fillna("").astype(str))
nmap = dict(zip(ph.key, ph.n_cases))
rows, allp = [], {}
for s in ["pLoF", "missenseLC", "synonymous"]:
    pw = phewas_rows(s)
    allp[s] = pw
    for code, name in TRAITS.items():
        key = f"continuous-{code}-both_sexes--irnt"
        r = pw[pw.key == key]
        if len(r) != 1:
            raise RuntimeError(f"{s}: expected one row for {key}, found {len(r)}")
        r = r.iloc[0]
        z = float(z_from_p(r.BETA_Burden, r.Pvalue_Burden))
        se = abs(r.BETA_Burden / z)
        rows.append(dict(burden_set=s, field=code, trait=name, n=int(nmap[key]), beta=float(r.BETA_Burden), se=se, z=z,
                         p_burden=float(r.Pvalue_Burden), p_skato=float(r.Pvalue), p_skat=float(r.Pvalue_SKAT),
                         total_variants=int(r.total_variants),
                         per_allele=BURDEN_WEIGHT * float(r.BETA_Burden),
                         per_allele_lo=BURDEN_WEIGHT * (float(r.BETA_Burden) - 1.96 * se),
                         per_allele_hi=BURDEN_WEIGHT * (float(r.BETA_Burden) + 1.96 * se)))
B = pd.DataFrame(rows).sort_values(["burden_set", "field"]).reset_index(drop=True)
B.to_csv(RES / "burden_rows.tsv", sep="\t", index=False, float_format="%.6g")

# reference genes (positive controls): pLoF burden for the three platelet traits, same derivation
ref = []
for sym, ens in [(GENE, ENSG)] + list(REF_GENES.items()):
    pw = phewas_rows("pLoF", ens)
    for code in ["30080", "30090", "30100"]:
        r = pw[pw.key == f"continuous-{code}-both_sexes--irnt"]
        if len(r) != 1:
            raise RuntimeError(f"{sym}: expected one pLoF row for {code}, found {len(r)}")
        r = r.iloc[0]
        z = float(z_from_p(r.BETA_Burden, r.Pvalue_Burden))
        se = abs(r.BETA_Burden / z)
        ref.append(dict(gene=sym, field=code, beta=float(r.BETA_Burden), p_burden=float(r.Pvalue_Burden),
                        total_variants=int(r.total_variants), per_allele=BURDEN_WEIGHT * float(r.BETA_Burden),
                        per_allele_lo=BURDEN_WEIGHT * (float(r.BETA_Burden) - 1.96 * se),
                        per_allele_hi=BURDEN_WEIGHT * (float(r.BETA_Burden) + 1.96 * se)))
R = pd.DataFrame(ref)
R.to_csv(RES / "reference_genes.tsv", sep="\t", index=False, float_format="%.6g")
print(R.to_string())

pl = allp["pLoF"]
n_pheno = int(pl.Pvalue_Burden.notna().sum())
passing = pl[pl.Pvalue_Burden < THRESH].copy()
passing = passing.merge(ph[["key", "description"]], on="key", how="left")
print(f"pLoF burden: {n_pheno} phenotypes tested; {len(passing)} pass {THRESH:g}:")
print(passing[["key", "description", "BETA_Burden", "Pvalue_Burden"]].to_string())

# ------------------------------------------------------------------ gene QC: genomic control lambda of the pLoF burden
# Lambda across phenotypes is Genebass's value (gene QC table); the percentile among genes is computed here, over the
# genes that pass the three Genebass gene filters (burden, coverage, number of variants) and have a lambda.
gq = pd.DataFrame(load_json(DL / "genebass" / "geneqc_pLoF.json"))
g = gq[gq.gene_id == ENSG]
if len(g) != 1:
    raise RuntimeError(f"gene QC rows for {ENSG}: {len(g)}")
g = g.iloc[0]
keep = gq[gq.keep_gene_burden.astype(bool) & gq.keep_gene_coverage.astype(bool) & gq.keep_gene_n_var.astype(bool)]
keep = keep[keep.annotation_lambda_gc_burden.notna()]
geneqc = {"lambda_burden": float(g.annotation_lambda_gc_burden),
          "lambda_burden_synonymous": float(g.synonymous_lambda_gc_burden),
          "gene_passes_qc": bool(g.keep_gene_burden and g.keep_gene_coverage and g.keep_gene_n_var),
          "lambda_n_genes": int(len(keep)),
          "lambda_percentile": float(100 * (keep.annotation_lambda_gc_burden < g.annotation_lambda_gc_burden).mean())}
print("gene QC:", geneqc)

# ------------------------------------------------------------------ per-variant allelic series
vq = pd.DataFrame(load_json(DL / "genebass" / f"variantqc_{ENSG}.json"))
hc = vq[vq.lof == "HC"][["variant_id", "rsid", "consequence", "hgvsp", "hgvsc", "homozygote_count"]]
summ = []
for code in VA_TRAITS:
    va = pd.DataFrame(load_json(DL / "genebass" / f"va_{ENSG}_{code}.json"))
    m = va.merge(hc, on="variant_id", how="inner")
    m = m[(m.AC > 0) & m.Pvalue.notna() & m.BETA.notna()].copy()
    if m.empty:
        raise RuntimeError(f"no HC pLoF variants with results for {code}")
    m["z"] = z_from_p(m.BETA, m.Pvalue)
    if (m.z == 0).any():
        print(f"WARNING {code}: {(m.z == 0).sum()} variants with z = 0 dropped (P = 1)")
        m = m[m.z != 0].copy()
    m["se"] = (m.BETA / m.z).abs()
    m["chi2"] = m.z ** 2
    m["protein"] = m.hgvsp.fillna("").str.split(":").str[-1]
    m["ac_round"] = m.AC.round().astype(int)
    m = m.sort_values(["Pvalue", "variant_id"]).reset_index(drop=True)
    m.drop(columns=["chi2"]).to_csv(RES / f"variants_{code}.tsv", sep="\t", index=False, float_format="%.6g")
    b, s, z = ivw(m.BETA, m.se)
    sign = np.sign(b)

    def lto(sub):
        top = sub.loc[sub.chi2.idxmax()]
        rest = sub.drop(index=top.name)
        bl, sl, zl = ivw(rest.BETA, rest.se)
        return top, float(top.chi2 / sub.chi2.sum()), bl, sl, zl, float(norm.sf(zl * sign))

    top, share, lb, ls_, lz, lp = lto(m)
    a3 = m[m.AC >= AC_MIN]
    top3, share3, lb3, ls3, lz3, lp3 = lto(a3)
    b3, s3, z3 = ivw(a3.BETA, a3.se)
    b_rest, s_rest, z_rest = ivw(m[m.AC < AC_MIN].BETA, m[m.AC < AC_MIN].se)
    n_neg = int((np.sign(m.BETA) == sign).sum())
    summ.append(dict(
        field=code, trait=TRAITS[code], n_variants=len(m), total_ac=float(m.AC.sum()), caf=float(m.AF.sum()),
        max_homozygote_count=float(m.homozygote_count.max()), n_homozygote_count_missing=int(m.homozygote_count.isna().sum()),
        ivw_beta=b, ivw_se=s, ivw_z=z, ivw_p=float(2 * norm.sf(abs(z))),
        n_same_sign=n_neg, sign_test_p=float(binomtest(n_neg, len(m), 0.5).pvalue),
        top_variant=top.variant_id, top_protein=top.protein, top_ac=float(top.AC), top_beta=float(top.BETA),
        top_p=float(top.Pvalue), top_chi2_share=share, lto_beta=lb, lto_se=ls_, lto_z=lz, lto_p1=lp,
        n_ac3=len(a3), ac3_alleles=float(a3.AC.sum()), ac3_ivw_beta=b3, ac3_ivw_se=s3, ac3_ivw_z=z3,
        ac3_n_same_sign=int((np.sign(a3.BETA) == sign).sum()),
        ac3_same_p05=int(((np.sign(a3.BETA) == sign) & (a3.Pvalue < 0.05)).sum()),
        ac3_opp_p05=int(((np.sign(a3.BETA) != sign) & (a3.Pvalue < 0.05)).sum()),
        ac3_top_variant=top3.variant_id, ac3_top_protein=top3.protein, ac3_top_ac=float(top3.AC),
        ac3_top_beta=float(top3.BETA), ac3_top_p=float(top3.Pvalue), ac3_top_chi2_share=share3,
        ac3_lto_beta=lb3, ac3_lto_se=ls3, ac3_lto_z=lz3, ac3_lto_p1=lp3,
        lt3_n=int((m.AC < AC_MIN).sum()), lt3_alleles=float(m[m.AC < AC_MIN].AC.sum()), lt3_ivw_beta=b_rest,
        lt3_ivw_se=s_rest, lt3_ivw_z=z_rest))
S = pd.DataFrame(summ)
S.to_csv(RES / "allelic_series.tsv", sep="\t", index=False, float_format="%.6g")
print(S.T.to_string())

# ------------------------------------------------------------------ numbers
def row(s, code):
    r = B[(B.burden_set == s) & (B.field == code)].iloc[0]
    return {k: (float(r[k]) if k not in ("n", "total_variants") else int(r[k]))
            for k in ["beta", "se", "z", "p_burden", "p_skato", "n", "per_allele", "per_allele_lo", "per_allele_hi",
                      "total_variants"]}


out = {"burden": {s: {code: row(s, code) for code in TRAITS} for s in ["pLoF", "missenseLC", "synonymous"]},
       "n_phenotypes_tested": n_pheno, "n_phenotypes_pass": int(len(passing)),
       "phenotypes_pass": sorted(passing.key.tolist()), "threshold": THRESH, "ac_min": AC_MIN, "geneqc": geneqc,
       "reference": {f"{r['gene']}_{r['field']}": {k: v for k, v in r.items() if k not in ("gene", "field")} for r in ref},
       "allelic": {r["field"]: {k: v for k, v in r.items() if k not in ("field", "trait")} for r in summ}}
write_json(out, RES / "numbers_burden.json")
print("01_burden.py: done")
