#!/usr/bin/env python3
"""Extract the summary statistics used on the page from four public resources.

Writes (results/):
  backman_rows.tsv   UK Biobank exome gene burden (Backman et al. 2021): every mask of the receptor and ligand genes
                     for seven blood-count traits; beta in standard deviations of the rank-normalized trait
  az_rows.tsv        AstraZeneca PheWAS (UK Biobank 500K WGS v2), European ancestry, ptv and syn collapsing models:
                     blood counts and Olink plasma proteins of each receptor and its ligand (only P < 0.1 is released)
  pqtl_rows.tsv      AstraZeneca pQTL browser: associations of each receptor's coding variants with plasma levels of
                     the receptor and its ligand (gene-level collapsing and single-variant ExWAS)
  aou_rows.tsv       All of Us gene burden (pLoF) for blood counts: P value and direction
  aou_csf3r_variants.tsv  All of Us single-variant associations of CSF3R pLoF variants with neutrophil count
  vep.tsv            protein consequence of the two commonest CSF3R stop-gain alleles
"""
import ast
import csv
import gzip
import json

import pandas as pd

from common import AOU_LABS, AZ_COUNTS, BACKMAN, CSF3R_STOPS, DL, GENES, PAIRS, RES

# --- Backman et al. 2021 ---
rows = []
for acc, trait in BACKMAN.items():
    n = 0
    with gzip.open(DL / "backman" / f"{acc}_buildGRCh38.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            n += 1
            gene = r["Name"].split("(")[0]
            if gene not in GENES:
                continue
            rows.append(dict(gene=gene, trait=trait, accession=acc, mask=r["Name"].split(".GENE.")[-1],
                             beta=float(r["beta"]), se=float(r["standard_error"]),
                             aaf=float(r["effect_allele_frequency"]), p=float(r["p_value"])))
    if n < 100000:
        raise ValueError(f"{acc}: only {n} rows")
bk = pd.DataFrame(rows).sort_values(["gene", "trait", "mask"]).reset_index(drop=True)
bk.to_csv(RES / "backman_rows.tsv", sep="\t", index=False)

# --- AstraZeneca PheWAS portal ---
MODELS = {"ptv": "70dd6e49-eed6-41b2-8911-4f85c8bfeaf9", "syn": "1eb77050-d98c-4cdf-a1a7-9dd7b6cf53f8"}
proteins = {g for g in PAIRS} | {lig for lig, _ in PAIRS.values()}
rows = []
for g in PAIRS:
    for m, mid in MODELS.items():
        js = json.load(open(DL / "az" / f"az_{g}_{m}.json"))
        assoc = js["data"]["associations"].get(mid, [])
        if not assoc:
            raise ValueError(f"no AstraZeneca associations returned for {g} {m}")
        for a in assoc:
            if a["ancestry"] != "European":
                continue
            ph = a["phenotype_name"]
            parts = ph.split("#")
            if ph in AZ_COUNTS:
                kind, name = "count", AZ_COUNTS[ph]
            elif a["category_short_name"] == "Proteomics" and len(parts) > 2 and parts[2] in proteins:
                kind, name = "protein", parts[2]
            else:
                continue
            s = a["stats"]
            rows.append(dict(gene=g, model=m, kind=kind, phenotype=name, beta=s["beta"], se=s["beta_std"],
                             n_carriers=int(s["yes_qv"]), n_total=int(a["samples"]), p=a["pvalue"]))
az = pd.DataFrame(rows).drop_duplicates().sort_values(["gene", "model", "kind", "phenotype"]).reset_index(drop=True)
az.to_csv(RES / "az_rows.tsv", sep="\t", index=False)

# --- AstraZeneca pQTL browser network tables ---
csv.field_size_limit(10 ** 9)
FIELDS = ["analysis", "beta", "effect", "maf", "model", "p", "variant"]
rows = []
for g in ["CSF3R", "CSF1R", "EPOR", "FLT3"]:
    targets = {g, PAIRS[g][0]}
    for r in csv.DictReader(open(DL / "pqtl" / f"{g}.txt"), delimiter="\t"):
        if r["source"] != g or r["target"] not in targets:
            continue
        v = {k: ast.literal_eval(r[k]) if r[k].startswith("[") else [r[k]] for k in FIELDS}
        for i in range(len(v["beta"])):
            rows.append(dict(gene=g, protein=r["target"], **{k: v[k][i] if i < len(v[k]) else "" for k in FIELDS}))
pq = pd.DataFrame(rows)
pq["beta"] = pq.beta.astype(float)
pq["p"] = pq.p.astype(float)
pq["variant_id"] = pq.variant.str.split(" ").str[0]
pq["protein_change"] = pq.variant_id.map(CSF3R_STOPS).fillna("")
pq = pq.drop_duplicates().sort_values(["gene", "protein", "analysis", "model", "variant"]).reset_index(drop=True)
pq.to_csv(RES / "pqtl_rows.tsv", sep="\t", index=False)

# --- All of Us ---
rows = []
for g in ["CSF3R", "CSF1R", "MPL"]:
    d = json.load(open(DL / "aou" / f"aou_{g}.json"))["data"]
    for r in d:
        if r["analysis_id"] in AOU_LABS and r["annotation"] == "pLoF" and r["ancestry_group"] == "meta":
            rows.append(dict(gene=g, trait=AOU_LABS[r["analysis_id"]], max_maf=r["max_maf"], mac=r["mac"],
                             p_burden=r["pvalue_burden"], direction=r["burden_direction"]))
aou = pd.DataFrame(rows).sort_values(["gene", "max_maf", "trait"]).reset_index(drop=True)
aou.to_csv(RES / "aou_rows.tsv", sep="\t", index=False)
# single-variant associations of CSF3R predicted loss-of-function variants with neutrophil count (beta in SD units)
PLOF = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant", "start_lost"}
d = json.load(open(DL / "aou" / "aou_CSF3R_variants_neutrophils.json"))["data"]
if not d:
    raise ValueError("no All of Us single-variant associations returned for CSF3R")
rows = [dict(variant_id=r["variant_id"], hgvsp=(r["hgvsp"] or "").split(":")[-1], consequence=r["consequence"],
             beta=r["beta"], se=r["se"], p=r["pvalue"], association_ac=int(r["association_ac"]), af=r["af"])
        for r in d if r["consequence"] in PLOF and r["phenotype"] == "3013650" and r["ancestry"] == "meta"]
pd.DataFrame(rows).sort_values("variant_id").to_csv(RES / "aou_csf3r_variants.tsv", sep="\t", index=False)

# --- VEP check of the allele names ---
rows = []
for pos in ["36468158", "36475398"]:
    js = json.load(open(DL / "vep" / f"vep_1_{pos}.json"))[0]
    tc = [t for t in js["transcript_consequences"] if t.get("gene_symbol") == "CSF3R" and t.get("canonical")]
    hgvsp = tc[0]["hgvsp"].split(":")[1]
    vid = f"1-{pos}-{js['allele_string'].replace('/', '-')}"
    if "p." + CSF3R_STOPS[vid] != hgvsp:
        raise ValueError(f"{vid}: VEP gives {hgvsp}, expected {CSF3R_STOPS[vid]}")
    rows.append(dict(variant_id=vid, hgvsp=hgvsp, consequence=",".join(tc[0]["consequence_terms"])))
pd.DataFrame(rows).to_csv(RES / "vep.tsv", sep="\t", index=False)
print(len(bk), len(az), len(pq), len(aou))
