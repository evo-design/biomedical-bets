#!/usr/bin/env python3
"""Gene-burden results for SLC6A19 and the linkage check with the SLC12A7 variant rs111910553.

1. Genebass (UK Biobank exomes) burden PheWAS rows for RDW (30070), creatinine (30700) and cystatin C (30720), pLoF
   and missense|LC sets. Ratio check: if pLoF alleles acted like D173N, their RDW burden beta would equal their
   creatinine (or cystatin C) burden beta times D173N's own RDW-to-creatinine ratio (Genebass single-variant betas).
   Burden SEs are recovered from beta and P.
2. All of Us gene-burden rows for RDW (3019897) and creatinine (3016723).
3. Linkage: rs111910553 (intronic SLC12A7) in All of Us short-read genome results, its pairwise linkage with D173N in
   1000 Genomes Europeans (Ensembl), and the RDW effect each variant would borrow from the other if only the other
   were causal (complete linkage, D173N on the rs111910553 haplotype):
       D173N borrowed from rs111910553: beta_T (1 - p_T) / (1 - p_D)
       rs111910553 borrowed from D173N: beta_D p_D / p_T
Outputs: results/genebass_burden.tsv, results/aou_burden.tsv, results/linkage.tsv, results/locus_genes.tsv,
results/numbers_03.json.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import norm

from slc_common import API, GENE, LEAD, TAG, RES

num = {}


def load(path):
    j = json.loads((API / path).read_text())
    return j["data"] if isinstance(j, dict) and "data" in j else j


def se_from(beta, p):
    return abs(beta) / norm.isf(p / 2)


# ---------------------------------------------------------------- Genebass burden
TR = {"30070": "rdw", "30700": "creatinine", "30720": "cystatin_c"}
gbrows = []
for bs in ("pLoF", "missense_LC"):
    j = json.loads((API / f"genebass/phewas_{GENE}_{bs}.json").read_text())
    for z in j["phewas"]:
        if str(z.get("phenocode")) in TR and z.get("modifier") == "irnt" and z.get("pheno_sex") == "both_sexes":
            gbrows.append(dict(burden_set=bs, trait=TR[str(z["phenocode"])], phenocode=str(z["phenocode"]),
                               beta=z["BETA_Burden"], p_burden=z["Pvalue_Burden"], p_skat=z["Pvalue_SKAT"],
                               p_skato=z["Pvalue"], n_variants=z["total_variants"]))
gbb = pd.DataFrame(gbrows).sort_values(["burden_set", "trait"]).reset_index(drop=True)
if len(gbb) != 6:
    raise RuntimeError(f"expected 6 Genebass burden rows, found {len(gbb)}")
gbb["se"] = [se_from(b, p) for b, p in zip(gbb.beta, gbb.p_burden)]
gbb.to_csv(RES / "genebass_burden.tsv", sep="\t", index=False)
print(gbb.to_string())
for r in gbb.itertuples():
    for k in ("beta", "se", "p_burden", "p_skat", "p_skato", "n_variants"):
        num[f"genebass_burden_{r.burden_set}_{r.trait}_{k}"] = getattr(r, k)

# ratio check against D173N's own profile (Genebass single-variant results)
gv = pd.read_csv(RES / "genebass_variants.tsv", sep="\t").set_index("vid")
D = gv.loc[LEAD]
pl = gbb[gbb.burden_set == "pLoF"].set_index("trait")
for other in ("creatinine", "cystatin_c"):
    ratio = D["beta_rdw"] / D[f"beta_{other}"]
    exp = ratio * pl.loc[other, "beta"]
    obs = pl.loc["rdw", "beta"]
    se = np.hypot(pl.loc["rdw", "se"], ratio * pl.loc[other, "se"])
    z = (obs - exp) / se
    num[f"genebass_d173n_rdw_to_{other}_ratio"] = float(ratio)
    num[f"genebass_burden_pLoF_rdw_expected_from_{other}"] = float(exp)
    num[f"genebass_burden_pLoF_rdw_minus_expected_from_{other}_z"] = float(z)
    num[f"genebass_burden_pLoF_rdw_minus_expected_from_{other}_p"] = float(2 * norm.sf(abs(z)))
    # sensitivity: add the sampling variance of D173N's ratio (delta method, ignoring the covariance of its two
    # single-variant effects, which are estimated in overlapping people)
    var_ratio = ratio ** 2 * ((D["se_rdw"] / D["beta_rdw"]) ** 2 + (D[f"se_{other}"] / D[f"beta_{other}"]) ** 2)
    z_r = (obs - exp) / np.sqrt(se ** 2 + pl.loc[other, "beta"] ** 2 * var_ratio)
    num[f"genebass_d173n_rdw_to_{other}_ratio_se"] = float(np.sqrt(var_ratio))
    num[f"genebass_burden_pLoF_rdw_minus_expected_from_{other}_z_with_ratio_se"] = float(z_r)
    num[f"genebass_burden_pLoF_rdw_minus_expected_from_{other}_p_with_ratio_se"] = float(2 * norm.sf(abs(z_r)))
    print(f"pLoF burden RDW: observed {obs:.5f}, expected from {other} {exp:.5f}, z {z:.2f}")

# ---------------------------------------------------------------- All of Us gene burden
ab = pd.DataFrame(load(f"aou/gene_burden_{GENE}.json"))
ab = ab[ab.analysis_id.isin(["3019897", "3016723"])].copy()
ab["trait"] = ab.analysis_id.map({"3019897": "rdw", "3016723": "creatinine"})
keep = [c for c in ("trait", "analysis_id", "annotation", "max_maf", "pvalue_burden", "pvalue_skat", "pvalue",
                    "burden_direction", "mac", "beta_burden") if c in ab.columns]
ab = ab[keep].sort_values(["trait", "annotation", "max_maf"]).reset_index(drop=True)
ab.to_csv(RES / "aou_burden.tsv", sep="\t", index=False)
print(ab.to_string())
for r in ab.itertuples():
    key = f"aou_burden_{r.annotation.replace(';', '_')}_{r.max_maf:g}_{r.trait}"
    num[f"{key}_p_burden"] = float(r.pvalue_burden)
    num[f"{key}_p_skat"] = float(r.pvalue_skat)
    num[f"{key}_direction_negative"] = int(r.burden_direction == "negative")
    num[f"{key}_mac"] = int(r.mac)

# ---------------------------------------------------------------- linkage with rs111910553 (SLC12A7)
gen = {}
for v in (TAG, LEAD):
    for z in load(f"aou/phewas/{v}_genome.json"):
        if z.get("phenotype") in ("3019897", "3016723"):
            t = {"3019897": "rdw", "3016723": "creatinine"}[z["phenotype"]]
            gen[(v, t)] = z
lrows = []
for (v, t), z in sorted(gen.items()):
    name = "rs111910553" if v == TAG else "d173n"
    lrows.append(dict(variant=name, vid=v, trait=t, beta=z["beta"], se=z["se"], p=z["pvalue"], af=z["af"], n=z["n"],
                      hq_exp_ac=z["hq_exp_ac"], hq_pheno=z["hq_pheno"]))
    for k in ("beta", "se", "pvalue", "af", "n"):
        num[f"aou_genome_{name}_{t}_{k}"] = z[k]
ld = {}
for pop in ("EUR", "GBR"):
    r = json.loads((API / f"ensembl/ld_rs121434346_rs111910553_{pop}.json").read_text())[0]
    ld[pop] = (float(r["r2"]), float(r["d_prime"]))
    num[f"ld_{pop}_r2"], num[f"ld_{pop}_dprime"] = ld[pop]
var = json.loads((API / "ensembl/variation_rs111910553.json").read_text())
pos38 = [m for m in var["mappings"] if m["assembly_name"] == "GRCh38" and m["seq_region_name"] == "5"][0]["start"]
num["rs111910553_grch38_pos"] = pos38
num["rs111910553_distance_kb"] = (int(LEAD.split("-")[1]) - pos38) / 1000
bT, sT, pT = gen[(TAG, "rdw")]["beta"], gen[(TAG, "rdw")]["se"], gen[(TAG, "rdw")]["af"]
bD, sD, pD = gen[(LEAD, "rdw")]["beta"], gen[(LEAD, "rdw")]["se"], gen[(LEAD, "rdw")]["af"]
c = (1 - pT) / (1 - pD)
borrowed_D = bT * c
z_D = (bD - borrowed_D) / np.hypot(sD, c * sT)
borrowed_T = bD * pD / pT
num["linkage_d173n_borrowed_beta"] = borrowed_D
num["linkage_d173n_observed_minus_borrowed_z"] = z_D
num["linkage_d173n_observed_minus_borrowed_p"] = 2 * norm.sf(abs(z_D))
num["linkage_tag_borrowed_beta"] = borrowed_T
num["linkage_tag_borrowed_fraction_of_observed"] = borrowed_T / bT
print(f"D173N borrowed RDW effect from rs111910553: {borrowed_D:.4f} (observed {bD:.4f}, z {z_D:.2f})")
print(f"rs111910553 borrowed RDW effect from D173N: {borrowed_T:.4f} (observed {bT:.4f})")
pd.DataFrame(lrows).to_csv(RES / "linkage.tsv", sep="\t", index=False)

# protein-coding genes of the window, for the locus schematic
genes = json.loads((API / "ensembl/genes_chr5_1030000_1240000.json").read_text())
gt = pd.DataFrame([dict(gene=g["external_name"], start=g["start"], end=g["end"], strand=g["strand"]) for g in genes])
gt.sort_values("start").to_csv(RES / "locus_genes.tsv", sep="\t", index=False)
num["ensembl_release"] = json.loads((API / "ensembl/software.json").read_text())["release"]
json.dump(num, open(RES / "numbers_03.json", "w"), indent=1, sort_keys=True)
print("03_burden_linkage.py: done")
