#!/usr/bin/env python3
"""Step 3: UK Biobank exome burden results (Genebass) for the four genes, and the C2 deletion's disease pattern next to
that of the HLA-DR15 tag.

1. Genebass gene-level pLoF burden (UK Biobank exomes): the closest first-occurrence phenotype to each FinnGen
   endpoint (UK Biobank data-field codes: 131674 = K80 cholelithiasis; 130706 = E10 insulin-dependent diabetes;
   131822 = L90 atrophic disorders of skin, which includes lichen sclerosus; 130814 = E78 disorders of lipoprotein
   metabolism). Burden z is recovered from the burden P and the sign of the burden beta.
2. FinnGen release 12 single-variant log odds of the C2 28-bp deletion and of the minor allele (A) of rs3135388, the
   usual tag of HLA-DRB1*15:01 (DR15), for type 1 diabetes and multiple sclerosis.
Outputs: results/genebass.tsv, results/c2_dr15_pattern.tsv, results/numbers_03.json.
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from common import CASES, DL, FG, RES, read_json, write_json

num = {}
rows = []
for c in CASES:
    j = read_json(DL / "genebass" / f"{c['gene']}_pLoF.json.gz")
    hit = [r for r in j["phewas"] if str(r["phenocode"]) == c["genebass_code"] and r["pheno_sex"] == "both_sexes"
           and r["trait_type"] == "icd_first_occurrence"]
    if len(hit) != 1:
        raise RuntimeError(f"{c['gene']}: Genebass rows for {c['genebass_code']}: {len(hit)}")
    h = hit[0]
    if h["gene_symbol"] != c["gene"] or h["annotation"] != "pLoF":
        raise RuntimeError(f"{c['gene']}: unexpected Genebass row {h}")
    z = np.sign(h["BETA_Burden"]) * norm.isf(h["Pvalue_Burden"] / 2)
    rows.append(dict(gene=c["gene"], phenocode=h["phenocode"], p_burden=h["Pvalue_Burden"], beta_burden=h["BETA_Burden"],
                     z_burden=z, p_skato=h["Pvalue"], n_variants=h["total_variants"]))
GB = pd.DataFrame(rows)
GB.to_csv(RES / "genebass.tsv", sep="\t", index=False)
print(GB.to_string(index=False))
for r in GB.itertuples():
    for k in ("p_burden", "beta_burden", "z_burden", "n_variants"):
        num[f"genebass_{r.gene}_{k}"] = getattr(r, k)

# C2 deletion and the DR15 tag: type 1 diabetes and multiple sclerosis
pat = []
for ep, f in (("T1D", FG / "ss_T1D.tsv"), ("G6_MS", FG / "ss_G6_MS_mhc.tsv")):
    G = pd.read_csv(f, sep="\t", dtype={"chrom": str})
    for name, pos, ref, alt, flip in (("C2 28-bp deletion", 31934288, "ATGGTGGACAGGGTCAGGAATCAGGAGTC", "A", False),
                                      ("rs3135388 A (DR15 tag)", 32445274, "A", "G", True)):
        m = G[(G.pos == pos) & (G.ref == ref) & (G.alt == alt)]
        if len(m) != 1:
            raise RuntimeError(f"{ep}: {name} rows {len(m)}")
        m = m.iloc[0]
        b = -m.beta if flip else m.beta                 # rs3135388: report the minor allele A (alt is G)
        af = 1 - m.af_alt if flip else m.af_alt
        pat.append(dict(endpoint=ep, variant=name, allele_freq=af, log_or=b, se=m.sebeta, OR=float(np.exp(b)),
                        lo=float(np.exp(b - 1.96 * m.sebeta)), hi=float(np.exp(b + 1.96 * m.sebeta)), mlogp=m.mlogp))
P = pd.DataFrame(pat)
P.to_csv(RES / "c2_dr15_pattern.tsv", sep="\t", index=False)
print(P.to_string(index=False))
for r in P.itertuples():
    k = "c2del" if r.variant.startswith("C2") else "dr15"
    num[f"pattern_{k}_{r.endpoint}_OR"] = r.OR
    num[f"pattern_{k}_{r.endpoint}_lo"] = r.lo
    num[f"pattern_{k}_{r.endpoint}_hi"] = r.hi
    num[f"pattern_{k}_{r.endpoint}_mlogp"] = r.mlogp
    num[f"pattern_{k}_af"] = r.allele_freq
write_json(num, RES / "numbers_03.json")

# Gene spans (GENCODE v44) for the locus maps in the figures
import gzip  # noqa: E402
import re  # noqa: E402
from common import PUBLIC  # noqa: E402

WANT = {"THADA", "PLEKHH2", "DYNC2LI1", "ABCG5", "ABCG8", "LRPPRC", "VARS1", "C2", "CFB", "C4A", "C4B", "CYP21A2",
        "BTNL2", "HLA-DRA", "HLA-DRB5", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-B", "TNF", "DHPS", "HOOK2", "LDLR"}
genes = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.split("\t", 9)
        if x[2] != "gene":
            continue
        m = re.search(r'gene_name "([^"]+)"', x[8])
        if m and m.group(1) in WANT and x[0] in ("chr2", "chr6", "chr19"):
            genes.append(dict(gene=m.group(1), chrom=x[0][3:], start=int(x[3]), end=int(x[4]), strand=x[6]))
GN = pd.DataFrame(genes).sort_values(["chrom", "start"])
if set(GN.gene) != WANT:
    raise RuntimeError(f"genes missing from GENCODE: {WANT - set(GN.gene)}")
GN.to_csv(RES / "genes.tsv", sep="\t", index=False)
