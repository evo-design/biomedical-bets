#!/usr/bin/env python3
"""Tidy table of rs855791 (G allele) associations in All of Us, Pan-UK Biobank and FinnGen R12.

Inputs: DL/ (00_fetch_api.py). Output: results/associations.tsv with one row per cohort and phenotype:
beta (log odds ratio for binary traits; normalized units for quantitative traits), se, P, odds ratio per G allele with
95% CI, case and control counts, allele frequency and, for All of Us, the heterogeneity P across ancestry groups.
"""
import csv
import gzip
import io
import json

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import (DL, RES, AOU_OUTCOMES, AOU_IRON_DRUGS, AOU_TRAITS, B37, B38, PANUKB_FILES, FINNGEN_ENDPOINTS)

RES.mkdir(parents=True, exist_ok=True)
rows = []

# ---------------------------------------------------------------- All of Us
ph = json.loads((DL / "aou" / "phewas_chr22-37066896-A-G_genome_meta.json").read_text())
ph = ph["data"] if isinstance(ph, dict) else ph
an = json.loads((DL / "aou" / "analyses_meta.json").read_text())
an = {a["analysis_id"]: a for a in (an["data"] if isinstance(an, dict) else an)}
byid = {x["phenotype"]: x for x in ph}
if {(x["ref"], x["alt"]) for x in ph} != {("A", "G")}:
    raise RuntimeError("All of Us record is not oriented A>G")
want = {}
for grp, lst in (("outcome", AOU_OUTCOMES), ("iron_drug", AOU_IRON_DRUGS), ("trait", AOU_TRAITS)):
    for pid, lab in lst:
        want.setdefault(pid, []).append((grp, lab))
for pid, groups in want.items():
    if pid not in byid:
        raise RuntimeError(f"All of Us PheWAS has no row for {pid}")
    x, a = byid[pid], an[pid]
    for grp, lab in groups:
        rows.append(dict(cohort="All of Us", group=grp, phenotype=pid, label=lab, description=a["description"],
                         trait_type=a["trait_type"], n_cases=int(a["n_cases"]), n_controls=int(a["n_controls"]),
                         n=int(x["n"]), beta=float(x["beta"]), se=float(x["se"]), p=float(x["pvalue"]),
                         af=float(x["af"]),
                         af_controls=float(x["af_controls"]) if x.get("af_controls") is not None else np.nan, p_het=float(x["pvalue_het"]) if x.get("pvalue_het") is not None else np.nan,
                         hq=bool(x["hq_pheno"] and x["hq_exp_ac"]), flag=""))

# ---------------------------------------------------------------- Pan-UK Biobank (European-ancestry columns)
man = pd.read_csv(io.BytesIO(gzip.decompress((DL / "panukb" / "phenotype_manifest.tsv.bgz").read_bytes())), sep="\t",
                  dtype=str, keep_default_na=False)
man = man.set_index(man.filename.str.replace(".tsv.bgz", "", regex=False))
chrom, pos, ref, alt = B37
seen = {}
for f, lab in PANUKB_FILES:
    hdr = (DL / "panukb" / f"{f}.header.tsv").read_text().rstrip("\n").split("\t")
    recs = [dict(zip(hdr, l.split("\t"))) for l in (DL / "panukb" / f"{f}.rs855791.tsv").read_text().splitlines() if l]
    recs = [r for r in recs if r["chr"] == chrom and int(r["pos"]) == pos and r["ref"] == ref and r["alt"] == alt]
    if len(recs) != 1:
        raise RuntimeError(f"Pan-UKB {f}: expected one A>G row at {chrom}:{pos}, got {len(recs)}")
    r = recs[0]
    m = man.loc[f]
    b, s, lp = float(r["beta_EUR"]), float(r["se_EUR"]), float(r["neglog10_pval_EUR"])
    key = (b, s, lp)
    if lab in seen and seen[lab] != key:
        raise RuntimeError(f"Pan-UKB files labelled {lab!r} differ; they were expected to hold the same cases")
    seen[lab] = key
    binary = m.trait_type != "continuous"
    rows.append(dict(cohort="UK Biobank", group="trait" if not binary else "outcome", phenotype=f, label=lab,
                     description=m.description if m.description != "NA" else m.phenocode,
                     trait_type="binary" if binary else "continuous",
                     n_cases=int(m.n_cases_EUR), n_controls=int(m.n_controls_EUR) if binary else 0,
                     n=int(m.n_cases_EUR) + (int(m.n_controls_EUR) if binary else 0), beta=b, se=s, p=10 ** -lp,
                     neglog10p=lp,
                     af=float(r["af_controls_EUR"]) if binary else float(r["af_EUR"]) if "af_EUR" in r else np.nan,
                     p_het=np.nan, hq=r["low_confidence_EUR"] == "false", flag=m.phenotype_qc_EUR))

# ---------------------------------------------------------------- FinnGen R12
fm = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
cols = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp", "beta", "sebeta", "af_alt",
        "af_alt_cases", "af_alt_controls"]
chrom, pos, ref, alt = B38
for ep, lab in FINNGEN_ENDPOINTS:
    recs = [dict(zip(cols, l.split("\t"))) for l in (DL / "finngen" / f"{ep}.rs855791.tsv").read_text().splitlines() if l]
    recs = [r for r in recs if r["chrom"] == chrom and int(r["pos"]) == pos and r["ref"] == ref and r["alt"] == alt]
    if len(recs) != 1:
        raise RuntimeError(f"FinnGen {ep}: expected one A>G row, got {len(recs)}")
    r = recs[0]
    rows.append(dict(cohort="FinnGen", group="outcome", phenotype=ep, label=lab, description=fm.loc[ep, "phenotype"],
                     trait_type="binary", n_cases=int(fm.loc[ep, "num_cases"]), n_controls=int(fm.loc[ep, "num_controls"]),
                     n=int(fm.loc[ep, "num_cases"]) + int(fm.loc[ep, "num_controls"]), beta=float(r["beta"]),
                     se=float(r["sebeta"]), p=float(r["pval"]), af=float(r["af_alt_controls"]), p_het=np.nan, hq=True,
                     flag=""))

df = pd.DataFrame(rows)
df["neglog10p"] = df["neglog10p"].fillna(-np.log10(df.p.clip(lower=1e-300)))
df["z"] = df.beta / df.se
df["p_wald"] = 2 * norm.sf(df.z.abs())
bin_ = df.trait_type == "binary"
df["or_"] = np.where(bin_, np.exp(df.beta), np.nan)
df["or_lo"] = np.where(bin_, np.exp(df.beta - 1.96 * df.se), np.nan)
df["or_hi"] = np.where(bin_, np.exp(df.beta + 1.96 * df.se), np.nan)
df["lo"] = df.beta - 1.96 * df.se
df["hi"] = df.beta + 1.96 * df.se
df.to_csv(RES / "associations.tsv", sep="\t", index=False, quoting=csv.QUOTE_MINIMAL)
print(df[["cohort", "group", "phenotype", "label", "n_cases", "beta", "se", "p", "or_", "p_het", "flag"]].to_string())
print("01_extract.py: done", flush=True)
