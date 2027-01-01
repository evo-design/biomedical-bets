#!/usr/bin/env python3
"""Replication of the reticulocyte rise in FinnGen release 12 (public lab-value GWAS, reticulocyte percentage).

FinnGen rows inside R3HDM4 (GRCh38) are annotated with Ensembl VEP; rare variants (minor allele frequency below 1%)
with a protein-altering consequence in any R3HDM4 transcript are pooled by inverse-variance weighting of their
per-allele betas. Each variant's consequence on the canonical transcript is recorded too.
Writes results/finngen_variants.tsv, results/numbers_03.json.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import DL, FG_PHENO, MAX_MAF, PROTEIN_ALTERING, RES, load, ivw

fg = pd.read_csv(DL / f"finngen_R12_{FG_PHENO}_R3HDM4.tsv", sep="\t", dtype={"chrom": str})
if len(fg) == 0:
    raise RuntimeError("no FinnGen rows")
fg["maf"] = np.minimum(fg.af_alt, 1 - fg.af_alt)
vep = load("vep_R3HDM4.json")
ann = {}
for v in vep:
    c, p, _, ref, alt = v["input"].split()[:5]
    tcs = [t for t in v.get("transcript_consequences", []) if t.get("gene_symbol") == "R3HDM4"]
    any_pa = sorted({c_ for t in tcs for c_ in t["consequence_terms"] if c_ in PROTEIN_ALTERING})
    can = [t for t in tcs if t.get("canonical") == 1]
    can_cons = sorted({c_ for t in can for c_ in t["consequence_terms"]})
    aa = [t.get("amino_acids", "") + "@" + str(t.get("protein_start", "")) for t in can if t.get("protein_start")]
    ann[(c, int(p), ref, alt)] = (";".join(any_pa), ";".join(can_cons), ";".join(aa))
missing = [k for k in zip(fg.chrom, fg.pos, fg.ref, fg.alt) if k not in ann]
if missing:
    raise RuntimeError(f"{len(missing)} FinnGen variants lack VEP output, e.g. {missing[:3]}")
fg["csq_any_protein_altering"] = [ann[k][0] for k in zip(fg.chrom, fg.pos, fg.ref, fg.alt)]
fg["csq_canonical"] = [ann[k][1] for k in zip(fg.chrom, fg.pos, fg.ref, fg.alt)]
fg["aa_canonical"] = [ann[k][2] for k in zip(fg.chrom, fg.pos, fg.ref, fg.alt)]
sel = fg[(fg.maf < MAX_MAF) & (fg.csq_any_protein_altering != "")].sort_values("pos").copy()
if len(sel) == 0:
    raise RuntimeError("no rare protein-altering variants in FinnGen")
sel["z"] = sel.beta / sel.sebeta
sel.to_csv(RES / "finngen_variants.tsv", sep="\t", index=False, float_format="%.6g")
b, se, z = ivw(sel.beta, sel.sebeta)
num = {"fg_n_rows_in_gene": int(len(fg)), "fg_n_rare_protein_altering": int(len(sel)),
       "fg_ivw_beta": b, "fg_ivw_se": se, "fg_ivw_z": z, "fg_ivw_p_one_sided": float(norm.sf(z)),
       "fg_ivw_lo": b - 1.96 * se, "fg_ivw_hi": b + 1.96 * se,
       "fg_sum_maf": float(sel.maf.sum()), "fg_max_single_p": float(sel.pval.min())}
for i, x in enumerate(sel.itertuples()):
    num[f"fg_var{i + 1}_id"] = f"{x.chrom}:{x.pos}:{x.ref}:{x.alt}"
    num[f"fg_var{i + 1}_beta"], num[f"fg_var{i + 1}_se"], num[f"fg_var{i + 1}_p"] = x.beta, x.sebeta, x.pval
    num[f"fg_var{i + 1}_af"] = x.af_alt
    num[f"fg_var{i + 1}_csq"] = x.csq_any_protein_altering
    num[f"fg_var{i + 1}_aa"] = x.aa_canonical
(RES / "numbers_03.json").write_text(json.dumps(num, indent=1, sort_keys=True))
print(sel[["chrom", "pos", "ref", "alt", "af_alt", "beta", "sebeta", "pval", "csq_any_protein_altering",
           "csq_canonical", "aa_canonical"]].to_string())
print({k: num[k] for k in ("fg_ivw_beta", "fg_ivw_se", "fg_ivw_z", "fg_ivw_p_one_sided")})
