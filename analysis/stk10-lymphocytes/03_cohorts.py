"""Cohorts outside UK Biobank: FinnGen (frameshift), Genes & Health and BioBank Japan (stop-gain alleles), and
FinnGen release 13 infection endpoints for carriers of the frameshift.

Outputs (results/):
  finngen_frameshift.json       5:172093772 AG>A on lymphocyte count and percentage (release 12), VEP call, LD
                                partners with their VEP consequences, STK10 loss-of-function variants in the
                                release 13 burden run
  finngen_r13_infections.tsv    the frameshift's burden test on every infection endpoint matching the rule below
  gh_stk10.json, gh_hc_plof.tsv Genes & Health: PCSK9 control, STK10 LOFTEE-HC records, the in-cis pair, p.Arg189Ter
  bbj_stk10.json                BioBank Japan: STK10 loss-of-function variants on lymphocyte count
"""
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import DL, RES, STK10_ENSG, canonical_tc, dump, ivw, vep_table

FS = (172093772, "AG", "A")

# ------------------------------------------------------------------ FinnGen release 12, frameshift
fin = {}
for code, name in [("3019198", "lymphocyte_count"), ("3002030", "lymphocyte_pct")]:
    f = pd.read_csv(DL / "finngen" / f"r12_{code}_{name}_STK10.tsv", sep="\t")
    f.columns = [c.lstrip("#") for c in f.columns]
    r = f[(f.pos == FS[0]) & (f.ref == FS[1]) & (f.alt == FS[2])]
    if len(r) != 1:
        raise SystemExit(f"frameshift not found once in FinnGen {code}")
    r = r.iloc[0]
    fin[name] = dict(beta=float(r.beta), se=float(r.sebeta), p_two_sided=float(r.pval), af=float(r.af_alt),
                     p_one_sided_neg=float(norm.cdf(r.beta / r.sebeta)), n_window=int(len(f)),
                     min_af_window=float(f.af_alt.min()))
    if name == "lymphocyte_count":
        lead = f.sort_values("pval").iloc[0]
        fin["window_lead"] = dict(pos=int(lead.pos), ref=lead.ref, alt=lead.alt, beta=float(lead.beta), p=float(lead.pval),
                                  af=float(lead.af_alt))
t = canonical_tc(json.load(open(DL / "vep" / "finngen_frameshift.json"))[0])
fin["vep"] = dict(consequence=",".join(t["consequence_terms"]), lof=t.get("lof"), protein_start=t.get("protein_start"))
ld = json.load(open(DL / "finngen" / "ld_172093772_sisu42_w200k_r2ge0.5.json"))["ld"]
ld = sorted(ld, key=lambda x: -x["r2"])
fin["ld_top"] = dict(partner=ld[0]["variation2"], r2=ld[0]["r2"], d_prime=ld[0]["d_prime"])
fin["ld_n_r2ge0p5"] = len(ld)
ann_ld = {}
for rec in json.load(open(DL / "vep" / "finngen_ld_partners.json")):
    f_ = rec["input"].split()
    t_ = canonical_tc(rec)
    if t_ is None:
        raise SystemExit(f"no canonical STK10 consequence for LD partner {rec['input']}")
    ann_ld[f"{f_[0]}:{f_[1]}:{f_[3]}:{f_[4]}"] = ",".join(t_["consequence_terms"])
if set(ann_ld) != {x["variation2"] for x in ld}:
    raise SystemExit(f"VEP records {sorted(ann_ld)} do not match the LD partners")
fin["ld_partners"] = [dict(variant=x["variation2"], r2=x["r2"], consequence=ann_ld[x["variation2"]]) for x in ld]
fin["ld_top"]["consequence"] = ann_ld[fin["ld_top"]["partner"]]
lv = pd.read_csv(DL / "finngen" / "r13_lof_variants.txt", sep="\t", header=None, names=["gene", "variants"])
stk = lv[lv.gene == "STK10"]
fin["r13_lof_variants_STK10"] = stk.variants.iloc[0].split(",") if len(stk) else []
dump(fin, "finngen_frameshift.json")
print(json.dumps(fin, indent=1), flush=True)

# ------------------------------------------------------------------ FinnGen release 13, infection endpoints
# Selection rule: every endpoint of the AB1 (infectious disease) chapter whose name contains ZOSTER, HERPES_SIMPLEX,
# BACT, SEPSIS or VIRAL, the pneumonia endpoint J10_PNEUMONIA, and any endpoint naming lymphopenia or leukopenia
# (none exists). Bonferroni over the endpoints found.
r13 = pd.read_csv(DL / "finngen" / "r13_lof_STK10_rows.tsv", sep="\t")
if (r13.ID.str.split(".").str[0] != "STK10").any():
    raise SystemExit("non-STK10 rows in the R13 extract")
pat = re.compile(r"^(AB1_.*(ZOSTER|HERPES_SIMPLEX|BACT|SEPSIS|VIRAL).*|J10_PNEUMONIA|.*LYMPHOPEN.*|.*LEUKOPEN.*)$")
inf = r13[r13.PHENO.str.match(pat)].copy()
inf["p"] = 10 ** (-inf.LOG10P)
inf["OR"] = np.exp(inf.BETA)
inf["OR_lo"] = np.exp(inf.BETA - 1.959964 * inf.SE)
inf["OR_hi"] = np.exp(inf.BETA + 1.959964 * inf.SE)
inf = inf.sort_values("PHENO").reset_index(drop=True)
inf[["PHENO", "A1FREQ", "N", "BETA", "SE", "p", "OR", "OR_lo", "OR_hi"]].to_csv(RES / "finngen_r13_infections.tsv", sep="\t", index=False)
bonf = 0.05 / len(inf)
r13top = r13.sort_values("LOG10P", ascending=False).iloc[0]
inf_sum = dict(n_endpoints_r13=int(r13.PHENO.nunique()), n_infection=int(len(inf)), bonferroni=bonf,
               n_below_bonf=int((inf.p < bonf).sum()), min_p=float(inf.p.min()), min_p_pheno=inf.sort_values("p").PHENO.iloc[0],
               carrier_af=float(inf.A1FREQ.median()),
               phenome_top=dict(pheno=r13top.PHENO, p=float(10 ** -r13top.LOG10P)))
for ph in ["AB1_ZOSTER", "J10_PNEUMONIA", "AB1_HERPES_SIMPLEX_WIDE"]:
    r = inf[inf.PHENO == ph].iloc[0]
    inf_sum[ph] = dict(OR=float(r.OR), lo=float(r.OR_lo), hi=float(r.OR_hi), p=float(r.p))
dump(inf_sum, "finngen_r13_infections.json")
print(json.dumps(inf_sum, indent=1), flush=True)

# ------------------------------------------------------------------ Genes & Health (GWAS Catalog harmonised)
seq_stk = open(DL / "vep" / "ref_5_172042079_172188611.txt").read().strip()
seq_pcs = open(DL / "vep" / "ref_1_55039445_55065052.txt").read().strip()


def gh_table(fn, seq, start, vepfile, gene_id):
    df = pd.read_csv(DL / "gh" / fn, sep="\t", dtype=str)
    for c in ["base_pair_location", "beta", "standard_error", "effect_allele_frequency", "p_value", "n"]:
        df[c] = pd.to_numeric(df[c])
    rows = []
    for r in df.itertuples():
        p, ea, oa = int(r.base_pair_location), r.effect_allele, r.other_allele
        i = p - start
        if seq[i:i + len(oa)] == oa:
            rows.append(dict(pos=p, ref=oa, alt=ea, beta=r.beta, se=r.standard_error, af=r.effect_allele_frequency, n=r.n))
        elif seq[i:i + len(ea)] == ea:
            rows.append(dict(pos=p, ref=ea, alt=oa, beta=-r.beta, se=r.standard_error, af=1 - r.effect_allele_frequency, n=r.n))
        else:
            raise SystemExit(f"{fn}: allele mismatch with GRCh38 at {p}")
    d = pd.DataFrame(rows)
    ann = vep_table(json.load(open(DL / "vep" / vepfile)), gene_id)
    for k in ["consequence", "lof", "protein_start", "amino_acids"]:
        d[k] = [ann.get((p, r, a), {}).get(k) for p, r, a in zip(d.pos, d.ref, d.alt)]
    missing = d.consequence.isna().sum()
    if missing:
        print(f"WARNING {fn}: {missing} variants without a VEP record", flush=True)
    return d


gh = {}
pc = gh_table("GCST90727331_PCSK9.tsv", seq_pcs, 55039445, "gh_PCSK9.json", "ENSG00000169174")
pc_hc = pc[pc.lof == "HC"]
gh["pcsk9_ldl"] = dict(ivw(pc_hc.beta, pc_hc.se), variants=[f"{r.pos}:{r.ref}>{r.alt}" for r in pc_hc.itertuples()])
lym = gh_table("GCST90727334_STK10.tsv", seq_stk, 172042079, "gh_STK10.json", STK10_ENSG)
hc = lym[lym.lof == "HC"].sort_values("pos").reset_index(drop=True)
hc.to_csv(RES / "gh_hc_plof.tsv", sep="\t", index=False)
gh["n_variants"] = int(len(lym))
gh["n_hc"] = int(len(hc))
gh["n_samples"] = int(lym.n.max())
gh["hc_ivw_as_annotated"] = ivw(hc.beta, hc.se)
# The two frameshift records at 172093887 and 172093891: same frequency, beta and SE (the same carriers).
pair = hc[hc.pos.isin([172093887, 172093891])]
if len(pair) != 2:
    raise SystemExit("expected the two in-cis frameshift records in Genes & Health")
gh["pair_identical"] = bool(pair.af.nunique() == 1 and pair.beta.nunique() == 1 and pair.se.nunique() == 1)
gh["pair"] = dict(af=float(pair.af.iloc[0]), beta=float(pair.beta.iloc[0]), se=float(pair.se.iloc[0]))
hap = json.load(open(DL / "vep" / "gh_STK10_pair_haplotype.json"))
t = canonical_tc(hap["vep"][0])
gh["pair_haplotype"] = dict(ref=hap["ref"], alt=hap["alt"], consequence=",".join(t["consequence_terms"]),
                            amino_acids=t.get("amino_acids"), start=t.get("protein_start"), end=t.get("protein_end"), lof=t.get("lof"))
clean = hc[~hc.pos.isin([172093887, 172093891])]
if len(clean) != 1:
    raise SystemExit("expected one clean HC record in Genes & Health")
gh["clean"] = dict(pos=int(clean.pos.iloc[0]), consequence=clean.consequence.iloc[0], aa=clean.amino_acids.iloc[0],
                   protein_start=int(clean.protein_start.iloc[0]), af=float(clean.af.iloc[0]), beta=float(clean.beta.iloc[0]),
                   se=float(clean.se.iloc[0]), p_one_sided_neg=float(norm.cdf(clean.beta.iloc[0] / clean.se.iloc[0])))
for acc, name in [("GCST90727370", "wbc"), ("GCST90727339", "neutrophil")]:
    d = gh_table(f"{acc}_STK10.tsv", seq_stk, 172042079, "gh_STK10.json", STK10_ENSG)
    p = d[d.pos.isin([172093887, 172093891])]
    gh[f"pair_{name}"] = dict(beta=float(p.beta.iloc[0]), se=float(p.se.iloc[0]))
dump(gh, "gh_stk10.json")
print(json.dumps(gh, indent=1), flush=True)

# ------------------------------------------------------------------ BioBank Japan (pheweb.jp, GRCh37)
b = pd.DataFrame(json.load(open(DL / "bbj" / "Lym_STK10_region.json"))["data"])
ann = vep_table(json.load(open(DL / "vep" / "bbj_STK10_grch37.json")), STK10_ENSG)
for k in ["consequence", "lof", "protein_start", "amino_acids"]:
    b[k] = [ann.get((int(p), r, a), {}).get(k) for p, r, a in zip(b.position, b.ref, b.alt)]
bh = b[b.lof == "HC"]
phen = [x for x in json.load(open(DL / "bbj" / "phenotypes.json")) if x["phenocode"] == "Lym"]
bbj = dict(n_variants=int(len(b)), n_hc=int(len(bh)), min_af=float(b.af.min()), n_samples=int(phen[0]["num_samples"]),
           hc=[dict(id=r.id, rsid=r.rsid, af=float(r.af), beta=float(r.beta), se=float(r.sebeta), p=float(r.pvalue),
                    consequence=r.consequence, aa=r.amino_acids, protein_start=int(r.protein_start)) for r in bh.itertuples()])
dump(bbj, "bbj_stk10.json")
print(json.dumps(bbj, indent=1), flush=True)

# ------------------------------------------------------------------ outside-UK Biobank alleles pooled (descriptive)
pool = [(fin["lymphocyte_count"]["beta"], fin["lymphocyte_count"]["se"]), (gh["clean"]["beta"], gh["clean"]["se"])]
pool += [(x["beta"], x["se"]) for x in bbj["hc"]]
dump(dict(three_alleles=ivw([x[0] for x in pool], [x[1] for x in pool]),
          two_new_alleles=ivw([x[0] for x in pool[1:]], [x[1] for x in pool[1:]])), "outside_ukb_pooled.json")
