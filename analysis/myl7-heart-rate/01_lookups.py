"""G118S (rs117678382 T, MYL7 p.Gly118Ser) in every heart-rate and glycaemic dataset, the replication tests, the
variant's annotation, and the locus layout used in Figure 1.

Writes results/g118s_heart_rate.tsv, g118s_glycaemic.tsv, region_mvp.tsv, genes.tsv, mvp_hr_top.tsv and
lookups.json. Light (login node).
"""
import gzip
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import D, PUBLIC, RES, G118S, N99S, LOADERS, variant_row, ivw, load_json

RES.mkdir(exist_ok=True)
A = D / "api"
out = {}


def aou_row(fname, vid="chr7-44139807-C-T"):
    rows = [x for x in load_json(A / fname)["data"] if x["variant_id"] == vid]
    if len(rows) != 1:
        raise SystemExit(f"{vid}: {len(rows)} rows in {fname}")
    x = rows[0]
    return dict(beta=x["beta"], se=x["se"], p=x["pvalue"], eaf=x["af"], n=np.nan)


# ---------------------------------------------------------------- heart rate
hr = []
for cohort, anc, trait, role, src in [
        ("MVP", "European", "heart rate", "discovery", lambda: variant_row(LOADERS["mvp_hr"]())),
        ("UK Biobank", "European", "pulse rate", "replication", lambda: variant_row(LOADERS["ukb_pulse"]())),
        ("All of Us", "European", "heart rate", "replication", lambda: aou_row("aou_heart-rate-mean_EUR_exome.json")),
        ("MVP", "African American", "heart rate", "other ancestry", lambda: variant_row(LOADERS["mvp_hr_afr"]())),
        ("MVP", "Hispanic", "heart rate", "other ancestry", lambda: variant_row(LOADERS["mvp_hr_amr"]())),
        ("All of Us", "African", "heart rate", "other ancestry", lambda: aou_row("aou_heart-rate-mean_AFR_exome.json")),
        ("All of Us", "Admixed American", "heart rate", "other ancestry", lambda: aou_row("aou_heart-rate-mean_AMR_exome.json")),
        ("All of Us", "all (meta-analysis)", "heart rate", "other ancestry", lambda: aou_row("aou_heart-rate-mean_meta_exome.json"))]:
    r = src()
    r.update(cohort=cohort, ancestry=anc, trait=trait, role=role)
    hr.append(r)
hr = pd.DataFrame(hr)[["cohort", "ancestry", "trait", "role", "beta", "se", "p", "eaf", "n"]]
hr.to_csv(RES / "g118s_heart_rate.tsv", sep="\t", index=False, float_format="%.6g")
mvp, ukb, aou = hr.iloc[0], hr.iloc[1], hr.iloc[2]

rep = ivw([ukb.beta, aou.beta], [ukb.se, aou.se])
all3 = ivw([mvp.beta, ukb.beta, aou.beta], [mvp.se, ukb.se, aou.se])
q = sum(((b - all3["beta"]) / s) ** 2 for b, s in zip([mvp.beta, ukb.beta, aou.beta], [mvp.se, ukb.se, aou.se]))
from scipy.stats import chi2  # noqa: E402
two = ivw([mvp.beta, ukb.beta], [mvp.se, ukb.se])
q2 = sum(((b - two["beta"]) / s) ** 2 for b, s in zip([mvp.beta, ukb.beta], [mvp.se, ukb.se]))
out["replication"] = dict(
    pooled_ukb_aou=rep, pooled_all3=all3, het_p_all3=float(chi2.sf(q, 2)), het_p_mvp_ukb=float(chi2.sf(q2, 1)),
    ukb_over_mvp=float(ukb.beta / mvp.beta), aou_over_mvp=float(aou.beta / mvp.beta),
    ukb_power_for_mvp_effect_two_sided_0p05=float(norm.cdf(abs(mvp.beta) / ukb.se - norm.isf(0.025))),
    aou_one_sided_p=float(norm.cdf(aou.beta / aou.se)))

# Power of the All of Us test (it counts only with power of at least 0.8): E = -0.061 SD (the UK Biobank estimate),
# expected SE from N and the gnomAD European allele frequency, one-sided alpha 0.05.
vep = load_json(A / "vep_rs117678382.json")[0]
freqs = [c for c in vep["colocated_variants"] if c.get("id") == "rs117678382"][0]["frequencies"]["T"]
an = [x for x in load_json(A / "aou_analyses_eur.json") if x["analysis_id"] == "heart-rate-mean" and x["ancestry_group"] == "EUR"][0]
f = freqs["gnomade_nfe"]
se_exp = 1 / np.sqrt(2 * f * (1 - f) * an["n_cases"])
out["aou_power"] = dict(n=an["n_cases"], af_gnomad_nfe=f, effect=-0.061, expected_se=float(se_exp),
                        power_one_sided_0p05=float(norm.cdf(0.061 / se_exp - norm.isf(0.05))),
                        lambda_gc_exome=an["lambda_gc_exome"],
                        one_sided_p_after_gc=float(norm.cdf((aou.beta / aou.se) / np.sqrt(an["lambda_gc_exome"]))))

# Power of each smaller group of other ancestry to detect the UK Biobank effect (-0.061 SD) at one-sided alpha 0.05,
# from its observed SE.
out["other_ancestry_power"] = {f"{r.cohort}|{r.ancestry}": float(norm.cdf(0.061 / r.se - norm.isf(0.05)))
                               for r in hr[(hr.role == "other ancestry") & ~hr.ancestry.str.startswith("all")].itertuples()}

# ---------------------------------------------------------------- rhythm diagnoses at G118S (European ancestry)
# MVP phecode GWAS (GWAS Catalog harmonised files give odds ratios and P, no SE) and All of Us exome results.
MVP_RHYTHM = [("mvp_af_eur", "GCST90475970", "atrial fibrillation (427.21)"),
              ("mvp_afl_eur", "GCST90475967", "atrial fibrillation and flutter (427.2)"),
              ("mvp_sand_eur", "GCST90475980", "sinoatrial node dysfunction (427.8)"),
              ("mvp_pm_eur", "GCST90475960", "cardiac pacemaker in situ (426.91)"),
              ("mvp_pmdev_eur", "GCST90475959", "cardiac pacemaker or device in situ (426.9)"),
              ("mvp_avb_eur", "GCST90475953", "atrioventricular block (426.2)")]
AOU_RHYTHM = ["CV_416.21", "836828", "CV_416.7", "CV_416.71", "CV_417.3", "CV_419.1", "CV_416.4", "CV_416.411"]
rh = []
for name, acc, label in MVP_RHYTHM:
    d = pd.read_csv(D / "regions" / f"{name}.tsv", sep="\t", dtype=str)
    x = d[(d.base_pair_location.astype(int) == G118S["pos38"]) &
          (((d.effect_allele == "T") & (d.other_allele == "C")) | ((d.effect_allele == "C") & (d.other_allele == "T")))]
    if len(x) != 1:
        raise SystemExit(f"G118S: {len(x)} rows in {name}")
    x = x.iloc[0]
    s = 1 if x.effect_allele == "T" else -1
    rh.append(dict(cohort="MVP", code=acc, phenotype=label, log_or=s * float(np.log(float(x.odds_ratio))), se=np.nan,
                   p=float(x.p_value), cases=int(float(x.num_cases))))
aou_meta = {x["analysis_id"]: x for x in load_json(A / "aou_analyses_eur.json") if x["ancestry_group"] == "EUR"}
for code in AOU_RHYTHM:
    r = aou_row(f"aou_{code}_EUR_MYL7.json")
    rh.append(dict(cohort="All of Us", code=code, phenotype=aou_meta[code]["description"], log_or=r["beta"], se=r["se"],
                   p=r["p"], cases=int(aou_meta[code]["n_cases"])))
rh = pd.DataFrame(rh)
rh.to_csv(RES / "g118s_rhythm.tsv", sep="\t", index=False, float_format="%.6g")
nom = rh[rh.p < 0.05]
out["rhythm"] = dict(n_tests=len(rh), n_mvp=int((rh.cohort == "MVP").sum()), n_aou=int((rh.cohort == "All of Us").sum()),
                     n_nominal=len(nom), n_positive=int((rh.log_or > 0).sum()), n_negative=int((rh.log_or < 0).sum()),
                     min_p=float(rh.p.min()), min_p_phenotype=rh.loc[rh.p.idxmin(), "phenotype"],
                     min_p_cohort=rh.loc[rh.p.idxmin(), "cohort"], min_p_log_or=float(rh.loc[rh.p.idxmin(), "log_or"]))

# ---------------------------------------------------------------- glycaemic traits at G118S
gl = []
for cohort, trait, key in [("MVP", "glucose", "mvp_glu"), ("MVP", "HbA1c", "mvp_a1c"), ("UK Biobank", "glucose", "ukb_glu"),
                           ("UK Biobank", "HbA1c", "ukb_a1c"), ("MAGIC", "fasting glucose", "magic_fg"), ("MAGIC", "HbA1c", "magic_a1c")]:
    r = variant_row(LOADERS[key]())
    r.update(cohort=cohort, trait=trait, dataset=key)
    gl.append(r)
for trait, fn in [("glucose", "aou_3004501_EUR_MYL7.json"), ("HbA1c", "aou_3004410_EUR_MYL7.json")]:
    r = aou_row(fn)
    r.update(cohort="All of Us", trait=trait, dataset="aou_" + trait)
    gl.append(r)
gl = pd.DataFrame(gl)[["cohort", "trait", "dataset", "beta", "se", "p", "eaf", "n"]]
gl.to_csv(RES / "g118s_glycaemic.tsv", sep="\t", index=False, float_format="%.6g")

# MAGIC: power for the glucose effect seen in MVP and All of Us (E = -0.047 SD, the inverse-variance pooled MVP and
# All of Us glucose estimate computed below as glucose_effect_mvp_aou_pooled, rounded) at the variant's effective N, and
# the allele-coding control rs4607517-A (raises fasting glucose).
magic = {}
for key in ["magic_fg", "magic_a1c"]:
    d = LOADERS[key]()
    common = d[(d.eaf > 0.05) & (d.eaf < 0.95)]
    sdy = float(np.sqrt(np.median((common.se ** 2) * 2 * common.eaf * (1 - common.eaf) * common.n)))
    g = variant_row(d)
    c = d[d.rsid == "rs4607517"].iloc[0]
    s = 1 if c.alt == "A" else -1
    magic[key] = dict(sdY=sdy, G118S_beta_SD=g["beta"] / sdy, G118S_se_SD=g["se"] / sdy,
                      power_E_m0p047_one_sided=float(norm.cdf(0.047 / (g["se"] / sdy) - norm.isf(0.05))),
                      n_eff=float(sdy ** 2 / (g["se"] ** 2 * 2 * g["eaf"] * (1 - g["eaf"]))),
                      control_rs4607517_A_beta=float(s * c.beta), control_rs4607517_A_p=float(c.p))
out["magic"] = magic
glu_pool = ivw([gl.beta[0], gl.beta[6]], [gl.se[0], gl.se[6]])   # MVP + All of Us glucose
out["glucose_effect_mvp_aou_pooled"] = glu_pool

# ---------------------------------------------------------------- variant annotation
tc = [t for t in vep["transcript_consequences"] if t["transcript_id"] == "ENST00000223364"][0]
out["vep_G118S"] = dict(protein=f"{tc['amino_acids'][0]}{tc['protein_start']}{tc['amino_acids'][-1]}", alphamissense=tc["alphamissense"]["am_pathogenicity"],
                        alphamissense_class=tc["alphamissense"]["am_class"], polyphen=tc["polyphen_score"],
                        polyphen_prediction=tc["polyphen_prediction"], sift=tc["sift_score"], sift_prediction=tc["sift_prediction"],
                        revel=tc["revel"], cadd_phred=tc["cadd_phred"], gnomad_exomes_af=freqs["gnomade"], gnomad_exomes_nfe_af=f,
                        carrier_frequency_nfe=float(1 - (1 - f) ** 2))
vn = load_json(A / "vep_N99S.json")[0]
tn = [t for t in vn["transcript_consequences"] if t["transcript_id"] == "ENST00000223364"][0]
out["vep_N99S"] = dict(consequences=tn["consequence_terms"], alphamissense=tn["alphamissense"]["am_pathogenicity"],
                       revel=tn["revel"], polyphen_prediction=tn["polyphen_prediction"], protein_start=tn["protein_start"])

# ---------------------------------------------------------------- fine-mapping (Open Targets, SuSiE-inf on MVP heart rate)
cs = load_json(A / "ot_credsets_G118S.json")["data"]["variant"]["credibleSets"]["rows"]
cs = [x for x in cs if x["studyId"] == "GCST90476338"]
if len(cs) != 1:
    raise SystemExit("expected one MVP heart-rate credible set containing G118S")
pip = cs[0]["locus"]["rows"][0]["posteriorProbability"]
cc = [x for x in load_json(A / "ot_credsets_CAMK2B_rs35452727.json")["data"]["variant"]["credibleSets"]["rows"]
      if x["studyId"] == "GCST90476338"][0]
in_camk2b = [r["variant"]["id"] for r in cc["locus"]["rows"]]
out["finemapping"] = dict(G118S_pip=pip, G118S_method=cs[0]["finemappingMethod"], G118S_set_lead=cs[0]["variant"]["id"],
                          camk2b_lead=cc["variant"]["id"], camk2b_lead_pip=[r["posteriorProbability"] for r in cc["locus"]["rows"]
                                                                            if r["variant"]["id"] == "7_44226585_C_T"][0],
                          camk2b_p=cc["pValueMantissa"] * 10 ** cc["pValueExponent"], G118S_in_camk2b_set="7_44139807_C_T" in in_camk2b,
                          distance_bp=44226585 - G118S["pos38"],
                          ot_release="%s.%s" % tuple(load_json(A / "ot_meta.json")["data"]["meta"]["dataVersion"].values()))

# ---------------------------------------------------------------- locus layout (GENCODE v44) and the MVP regional plot
lo, hi = 44040000, 44300000
genes, exons = [], []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if not line.startswith("chr7\t"):
            continue
        c = line.split("\t", 9)
        s, e = int(c[3]), int(c[4])
        if e < lo or s > hi:
            continue
        name = re.search(r'gene_name "([^"]+)"', c[8]).group(1)
        btype = re.search(r'gene_type "([^"]+)"', c[8]).group(1)
        if c[2] == "gene" and btype == "protein_coding":
            genes.append(dict(feature="gene", gene=name, start=s, end=e, strand=c[6]))
        if c[2] in ("exon", "CDS") and "MANE_Select" in c[8] and btype == "protein_coding":
            exons.append(dict(feature=c[2].lower() if c[2] == "exon" else "CDS", gene=name, start=s, end=e, strand=c[6]))
gtab = pd.DataFrame(genes + exons).sort_values(["feature", "gene", "start"]).reset_index(drop=True)
gtab.to_csv(RES / "genes.tsv", sep="\t", index=False)
gck = gtab[(gtab.feature == "gene") & (gtab.gene == "GCK")].iloc[0]
myl7 = gtab[(gtab.feature == "gene") & (gtab.gene == "MYL7")].iloc[0]
gck_mane_end3 = int(gtab[(gtab.feature == "exon") & (gtab.gene == "GCK")].start.min())    # minus strand: 3' end is the lowest base
cds = gtab[(gtab.feature == "CDS") & (gtab.gene == "MYL7")]
myl7_aa = int((cds.end - cds.start + 1).sum() // 3)              # GENCODE CDS features exclude the stop codon
out["locus"] = dict(MYL7_protein_length=myl7_aa, G118S_to_GCK_gene_bp=int(gck.start - G118S["pos38"]), G118S_to_GCK_MANE_3prime_bp=gck_mane_end3 - G118S["pos38"],
                    MYL7_gene=[int(myl7.start), int(myl7.end)], GCK_gene=[int(gck.start), int(gck.end)])

h = LOADERS["mvp_hr"]()
g = LOADERS["mvp_glu"]()
m = h.merge(g, on=["pos38", "ref", "alt", "rsid"], suffixes=("_hr", "_glu"))
m = m[m.pos38.between(lo, hi)]
reg = pd.DataFrame(dict(pos38=m.pos38, rsid=m.rsid, mlog10p_hr=-np.log10(m.p_hr), mlog10p_glu=-np.log10(m.p_glu)))
reg = reg.sort_values(["pos38", "rsid"]).reset_index(drop=True)
reg.to_csv(RES / "region_mvp.tsv", sep="\t", index=False, float_format="%.5g")
top = h[h.p < 5e-8].sort_values("pos38")[["rsid", "pos38", "ref", "alt", "beta", "se", "p", "eaf"]]
top.to_csv(RES / "mvp_hr_top.tsv", sep="\t", index=False, float_format="%.6g")
gtop = m.sort_values("p_glu").iloc[0]
out["region"] = dict(n_variants=len(reg), hr_genome_wide=[[r.rsid, int(r.pos38)] for r in top.itertuples()],
                     glucose_lead=[gtop.rsid, int(gtop.pos38), float(gtop.p_glu)], G118S_glucose_p=float(variant_row(g)["p"]))

with open(RES / "lookups.json", "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True, default=float)
print(hr.to_string())
print(gl.to_string())
print(json.dumps(out, indent=1, default=float)[:4000])
