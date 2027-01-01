#!/usr/bin/env python3
"""UGGT2 outside Genebass: the main truncating allele (rs143508056, p.Arg941Ter) in the Million Veteran Program (MVP)
and FinnGen, the regional common-variant context in both, FinnGen's loss-of-function list, IMPC knockout lengths and
the canonical protein length. IMPC results carry female and male P values and the genotype-by-sex interaction flag.

Outputs (results/):
  mvp_plof_matches.tsv  Genebass high-confidence pLoF variants found in the MVP file (matched on position and alleles)
  region_signals.tsv    genome-wide significant (P < 5e-8) common (AF 1-99%) height variants within the MVP and
                        FinnGen windows
  mvp_rare_signals.tsv  genome-wide significant rare (minor allele frequency below 1%) height variants in the MVP window,
                        other than rs143508056 itself, with the linkage bound capped by allele frequency
  external.json         summaries
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import DL, RES, CANONICAL, ENSG, GENE_SPAN, TOP, TOP_RSID

RES.mkdir(exist_ok=True)
out = {}
al = json.load(open(RES / "allelic_series.json"))["height"]
ukb_beta, ukb_se = al["top_beta"], al["top_se"]
chrom, pos, ref, alt = TOP.split("-")
pos = int(pos)
GW = 5e-8

# ---------------------------------------------------------------- MVP (GWAS Catalog harmonised, GRCh38)
mvp = pd.read_csv(DL / "mvp" / "GCST90475362_UGGT2_1Mb.tsv", sep="\t", na_values=["NA"], dtype={"chromosome": str})
hc = pd.read_csv(RES / "plof_variants.tsv", sep="\t")
hits = []
for r in hc.itertuples():
    _, p_, ref_, alt_ = r.variant_id.split("-")
    h = mvp[mvp.base_pair_location == int(p_)]
    for q in h.itertuples():
        if q.effect_allele == alt_ and q.other_allele == ref_:
            b, f = q.beta, q.effect_allele_frequency
        elif q.effect_allele == ref_ and q.other_allele == alt_:
            b, f = -q.beta, 1 - q.effect_allele_frequency
        else:
            continue
        hits.append(dict(variant_id=r.variant_id, hgvsp=r.hgvsp, ukb_ac=r.AC, ukb_beta=r.BETA, ukb_p=r.Pvalue,
                         rsid=q.rsid, mvp_beta=b, mvp_se=q.standard_error, mvp_p=q.p_value, mvp_af=f, mvp_r2=q.r2,
                         mvp_n=q.n))
hits = pd.DataFrame(hits).sort_values("variant_id")
hits.to_csv(RES / "mvp_plof_matches.tsv", sep="\t", index=False, float_format="%.6g")
t = hits[hits.variant_id == TOP]
if len(t) != 1 or t.rsid.iloc[0] != TOP_RSID:
    raise RuntimeError(f"{TOP_RSID} not found once in the MVP file")
t = t.iloc[0]
out["mvp"] = dict(n_plof_matched=int(len(hits)), n_plof=int(len(hc)), rsid=t.rsid, beta=float(t.mvp_beta),
                  se=float(t.mvp_se), p=float(t.mvp_p), af=float(t.mvp_af), r2=float(t.mvp_r2), n=int(t.mvp_n),
                  z=float(t.mvp_beta / t.mvp_se),
                  ci=[float(t.mvp_beta - 1.959964 * t.mvp_se), float(t.mvp_beta + 1.959964 * t.mvp_se)],
                  ratio_to_ukb=float(t.mvp_beta / ukb_beta))


def ceiling(df, beta, af, p, q):
    """Largest same-sign (positive) per-allele effect a rare allele (frequency q) could borrow from one genome-wide
    significant common variant through linkage. The marginal slope on the rare allele is beta * (share - f) / (1 - q),
    where share is the fraction of its haplotypes carrying the effect allele: beta*(1-f)/(1-q) if it sits only on
    effect-allele haplotypes, -beta*f/(1-q) if only on the others. Returns the significant common variants and the
    ceiling."""
    d = df.copy()
    d["maf"] = np.minimum(d[af], 1 - d[af])
    s = d[(d.maf >= 0.01) & (d[p] < GW)].copy()
    s["borrow_max"] = np.maximum(s[beta] * (1 - s[af]), -s[beta] * s[af]) / (1 - q)
    return s, float(s.borrow_max.max()) if len(s) else 0.0


def ceiling_rare(df, beta, af, p, q, exclude_pos):
    """The same bound for genome-wide significant rare variants (minor allele frequency below 1%), which can share
    only part of the rare allele's haplotypes: with the rare allele at frequency q, the share of its haplotypes that
    carry a variant's effect allele lies between max(0, 1 - (1 - f)/q) and min(1, f/q), and the inherited effect is
    beta * (share - f) / (1 - q), taken at whichever limit is larger. The rare allele itself (exclude_pos) is left
    out."""
    d = df.copy()
    d["maf"] = np.minimum(d[af], 1 - d[af])
    s = d[(d.maf < 0.01) & (d[p] < GW) & (d.base_pair_location != exclude_pos)].copy()
    f, b = s[af], s[beta]
    s["borrow_max"] = np.maximum(b * (np.minimum(1, f / q) - f), b * (np.maximum(0, 1 - (1 - f) / q) - f)) / (1 - q)
    return s


sm, cm = ceiling(mvp, "beta", "effect_allele_frequency", "p_value", float(t.mvp_af))
# points of the regional panel (Fig. 1E), so that the figure step needs no data/ input
pts = mvp.dropna(subset=["p_value"])
pts = pts[pts.effect_allele_frequency.between(0.001, 0.999)]
pd.DataFrame({"base_pair_location": pts.base_pair_location, "p_value": pts.p_value,
              "top": (pts.rsid == TOP_RSID).astype(int)}).to_csv(RES / "mvp_region_points.tsv.gz", sep="\t",
                                                                index=False)
lead = sm.sort_values("p_value").iloc[0]
out["mvp"].update(n_common_sig=int(len(sm)), lead_rsid=lead.rsid, lead_beta=float(lead.beta),
                  lead_af=float(lead.effect_allele_frequency), lead_p=float(lead.p_value),
                  lead_kb=float((lead.base_pair_location - pos) / 1000), max_abs_beta_common_sig=float(sm.beta.abs().max()),
                  ld_ceiling=cm)
cv = sm.sort_values("borrow_max", ascending=False).iloc[0]
out["mvp"].update(ceiling_rsid=cv.rsid, ceiling_pos=int(cv.base_pair_location), ceiling_beta=float(cv.beta),
                  ceiling_af=float(cv.effect_allele_frequency), ceiling_p=float(cv.p_value),
                  ceiling_in_gene=bool(GENE_SPAN[1] <= cv.base_pair_location <= GENE_SPAN[2]),
                  ld_ceiling_share=cm / float(t.mvp_beta))
sr = ceiling_rare(mvp, "beta", "effect_allele_frequency", "p_value", float(t.mvp_af), pos)
sr["in_gene"] = sr.base_pair_location.between(GENE_SPAN[1], GENE_SPAN[2])
sr["kb"] = (sr.base_pair_location - pos) / 1000
sr[["rsid", "base_pair_location", "kb", "in_gene", "effect_allele", "other_allele", "effect_allele_frequency", "beta",
    "p_value", "borrow_max"]].sort_values("base_pair_location").to_csv(RES / "mvp_rare_signals.tsv", sep="\t",
                                                                       index=False, float_format="%.6g")
rv = sr.sort_values(["borrow_max", "rsid"], ascending=[False, True]).iloc[0]
rg = sr[sr.in_gene].sort_values(["borrow_max", "rsid"], ascending=[False, True]).iloc[0]
out["mvp"].update(n_rare_sig=int(len(sr)), n_rare_sig_in_gene=int(sr.in_gene.sum()),
                  rare_ceiling=float(rv.borrow_max), rare_ceiling_rsid=rv.rsid, rare_ceiling_kb=float(rv.kb),
                  rare_ceiling_af=float(rv.effect_allele_frequency), rare_ceiling_beta=float(rv.beta),
                  rare_ceiling_p=float(rv.p_value), rare_ceiling_share=float(rv.borrow_max / t.mvp_beta),
                  rare_ceiling_in_gene=float(rg.borrow_max), rare_ceiling_in_gene_rsid=rg.rsid,
                  rare_ceiling_in_gene_kb=float(rg.kb), rare_ceiling_in_gene_af=float(rg.effect_allele_frequency),
                  rare_ceiling_in_gene_beta=float(rg.beta), rare_ceiling_in_gene_p=float(rg.p_value))

# ---------------------------------------------------------------- FinnGen R12
fg = pd.read_csv(DL / "finngen" / "HEIGHT_IRN_UGGT2_1Mb.tsv", sep="\t")
fg.columns = [c.lstrip("#") for c in fg.columns]
r = fg[(fg.pos == pos) & (fg.ref == ref) & (fg.alt == alt)]
if len(r) != 1:
    raise RuntimeError(f"{TOP} not found once in FinnGen")
r = r.iloc[0]
lof = pd.read_csv(DL / "finngen" / "finngen_R12_lof_variants.txt", sep="\t", header=None, names=["gene", "variants"])
lv = lof[lof.gene == "UGGT2"].variants
lv = sorted(v for x in lv for v in x.split(","))
out["finngen"] = dict(rsid=r.rsids, af=float(r.af_alt), beta=float(r.beta), se=float(r.sebeta), p=float(r.pval),
                      ci=[float(r.beta - 1.959964 * r.sebeta), float(r.beta + 1.959964 * r.sebeta)],
                      lof_list=lv, n_lof_list=len(lv),
                      expected_z_at_ukb_beta=float(ukb_beta / r.sebeta),
                      power_onesided_05_at_ukb_beta=float(stats.norm.sf(1.644854 - ukb_beta / r.sebeta)),
                      af_ratio_to_ukb=float(r.af_alt / al["top_af"]))
sf, cf = ceiling(fg, "beta", "af_alt", "pval", float(r.af_alt))
out["finngen"].update(n_common_sig=int(len(sf)), ld_ceiling=cf)
reg = pd.concat([
    sm.assign(cohort="MVP")[["cohort", "rsid", "base_pair_location", "effect_allele_frequency", "beta", "p_value",
                             "borrow_max"]].set_axis(["cohort", "rsid", "pos", "af", "beta", "p", "borrow_max"], axis=1),
    sf.assign(cohort="FinnGen")[["cohort", "rsids", "pos", "af_alt", "beta", "pval", "borrow_max"]]
      .set_axis(["cohort", "rsid", "pos", "af", "beta", "p", "borrow_max"], axis=1)])
reg.sort_values(["cohort", "pos"]).to_csv(RES / "region_signals.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- inverse-variance combination of the allele
w = np.array([1 / ukb_se ** 2, 1 / t.mvp_se ** 2])
out["ukb_mvp_heterogeneity"] = dict(diff=float(t.mvp_beta - ukb_beta),
                                    z=float((t.mvp_beta - ukb_beta) / np.sqrt(ukb_se ** 2 + t.mvp_se ** 2)))
out["ukb_mvp_heterogeneity"]["p"] = float(2 * stats.norm.sf(abs(out["ukb_mvp_heterogeneity"]["z"])))

# ---------------------------------------------------------------- IMPC and protein length
docs = json.load(open(DL / "impc" / "uggt2_length.json"))["response"]["docs"]
out["impc"] = sorted([dict(parameter=d["parameter_name"], pipeline=d["pipeline_stable_id"], zygosity=d["zygosity"],
                           estimate=d["genotype_effect_parameter_estimate"], p=d["p_value"])
                      for d in docs if d["status"] == "Successful"], key=lambda x: (x["parameter"], x["pipeline"]))
if not out["impc"]:
    raise RuntimeError("no IMPC results")
# Sex-specific P values: when IMPC flags a genotype-by-sex interaction, the headline P is that of one sex.
sx = {(d["parameter_name"], d["pipeline_stable_id"], d["zygosity"]): d
      for d in json.load(open(DL / "impc" / "uggt2_length_by_sex.json"))["response"]["docs"]
      if d["status"] == "Successful"}
for r in out["impc"]:
    d = sx[(r["parameter"], r["pipeline"], r["zygosity"])]
    if d["p_value"] != r["p"]:
        raise RuntimeError(f"IMPC P values differ between the two queries for {r['parameter']} {r['pipeline']}")
    r["interaction_significant"] = bool(d.get("interaction_significant", False))
    r["p_female"], r["p_male"] = d["female_ko_effect_p_value"], d["male_ko_effect_p_value"]
sex_p = [r[k] for r in out["impc"] for k in ("p_female", "p_male")]
out["impc_by_sex"] = dict(n_interaction=sum(r["interaction_significant"] for r in out["impc"]),
                          p_min=min(sex_p), p_max=max(sex_p))
g = json.load(open(DL / "ensembl" / "gene_UGGT2.json"))
if g["id"] != ENSG:
    raise RuntimeError("wrong gene record")
out["protein_length"] = [x for x in g["Transcript"] if x["id"] == CANONICAL][0]["Translation"]["length"]
json.dump(out, open(RES / "external.json", "w"), indent=1, sort_keys=True)
print(hits.to_string(index=False))
print(json.dumps(out, indent=1, sort_keys=True))
