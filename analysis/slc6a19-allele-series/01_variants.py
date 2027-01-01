#!/usr/bin/env python3
"""Build per-variant tables for SLC6A19 in All of Us and Genebass (UK Biobank exomes).

Inputs (DL/api, from fetch_data.sh): All of Us gene-endpoint results for RDW and creatinine and per-variant PheWAS
records (quality flags); Genebass per-variant results for RDW, creatinine and cystatin C and the variant QC records.
Outputs: results/aou_variants.tsv, results/genebass_variants.tsv.

Genebass per-variant responses give beta and P but no SE; SE is recovered as |beta| / z, with z the two-sided normal
quantile of P. Variants whose P is 1 or whose beta is 0 have no recoverable SE and are dropped with a warning.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import norm

from slc_common import API, GENE, LEAD, RES, AOU_PHENO, GB_PHENO, classify

RES.mkdir(parents=True, exist_ok=True)


def load(path):
    j = json.loads((API / path).read_text())
    return j["data"] if isinstance(j, dict) and "data" in j else j


# ---------------------------------------------------------------- All of Us
frames = []
for ph, trait in AOU_PHENO.items():
    d = pd.DataFrame(load(f"aou/gene_{GENE}_{ph}_exome.json"))
    d["vid"] = d.variant_id.str.replace("chr", "", regex=False)
    d = d[["vid", "hgvsc", "hgvsp", "af", "association_ac", "beta", "se", "pvalue"]].rename(
        columns={"af": f"af_{trait}", "association_ac": f"ac_{trait}", "beta": f"beta_{trait}", "se": f"se_{trait}",
                 "pvalue": f"p_{trait}"})
    frames.append(d.set_index("vid"))
aou = frames[0].join(frames[1].drop(columns=["hgvsc", "hgvsp"]), how="outer")
aou["hgvsc"] = aou["hgvsc"].fillna(frames[1]["hgvsc"].reindex(aou.index))
aou["hgvsp"] = aou["hgvsp"].fillna(frames[1]["hgvsp"].reindex(aou.index))
aou["cls"] = [classify(c, p) for c, p in zip(aou.hgvsc, aou.hgvsp)]

# quality flags from the per-variant PheWAS records that were fetched (candidates; see 00_fetch_api.py)
flags = {}
for f in sorted((API / "aou" / "phewas").glob("*_exome.json")):
    v = f.name.replace("_exome.json", "")
    recs = load(f"aou/phewas/{f.name}")
    for z in recs:
        if z.get("phenotype") in AOU_PHENO:
            t = AOU_PHENO[z["phenotype"]]
            flags[(v, t)] = (bool(z.get("hq_exp_ac")), bool(z.get("hq_pheno")), z.get("n"))
            if z.get("beta") is not None and v in aou.index and abs(z["beta"] - aou.loc[v, f"beta_{t}"]) > 1e-6:
                raise RuntimeError(f"All of Us endpoints disagree for {v} {t}")
for t in AOU_PHENO.values():
    aou[f"hq_exp_ac_{t}"] = [flags.get((v, t), (np.nan, np.nan, np.nan))[0] for v in aou.index]
    aou[f"hq_pheno_{t}"] = [flags.get((v, t), (np.nan, np.nan, np.nan))[1] for v in aou.index]
    aou[f"n_{t}"] = [flags.get((v, t), (np.nan, np.nan, np.nan))[2] for v in aou.index]
aou["has_flags"] = [(v, "rdw") in flags for v in aou.index]
aou["is_lead"] = aou.index == LEAD
aou = aou.reset_index().sort_values("vid").reset_index(drop=True)
aou.to_csv(RES / "aou_variants.tsv", sep="\t", index=False)
print(f"All of Us: {len(aou)} SLC6A19 variants, {int(aou.has_flags.sum())} with quality flags")
print(aou.cls.value_counts().to_string())

# ---------------------------------------------------------------- Genebass
qc = pd.DataFrame(load(f"genebass/variant_qc_{GENE}.json"))
qc["qc_pass"] = [(len(f) == 0) and not r["fail_interval_qc"] and not r["outside_capture_region"]
                 for f, r in zip(qc.filters, qc.region_flag)]
qc = qc.set_index("variant_id")[["rsid", "hgvsc", "hgvsp", "consequence", "lof", "qc_pass", "allele_frequency"]]
gb = None
for code, trait in GB_PHENO.items():
    d = pd.DataFrame(load(f"genebass/variants_{GENE}_{code}.json")).set_index("variant_id")
    d = d.rename(columns={"BETA": f"beta_{trait}", "Pvalue": f"p_{trait}", "AC": f"ac_{trait}", "AF": f"af_{trait}"})
    p = d[f"p_{trait}"].astype(float)
    z = norm.isf(p / 2)
    se = d[f"beta_{trait}"].abs() / z
    bad = ~np.isfinite(se) | (se <= 0)
    for v in d.index[bad]:
        print(f"WARNING Genebass {trait}: no recoverable SE for {v} (beta {d.loc[v, f'beta_{trait}']}, P {p[v]})")
    d[f"se_{trait}"] = se.where(~bad)
    gb = d if gb is None else gb.join(d, how="outer")
gb = gb.join(qc, how="left")
missing = gb.hgvsc.isna() & gb.consequence.isna()
if missing.any():
    print(f"WARNING Genebass: {int(missing.sum())} variants without a QC record")
gb["cls"] = [classify(c, p) for c, p in zip(gb.hgvsc, gb.hgvsp)]
gb["is_lead"] = gb.index == LEAD
gb = gb.reset_index().rename(columns={"index": "vid", "variant_id": "vid"}).sort_values("vid").reset_index(drop=True)
gb.to_csv(RES / "genebass_variants.tsv", sep="\t", index=False)
print(f"Genebass: {len(gb)} SLC6A19 variants with results, {int(gb.qc_pass.fillna(False).sum())} passing QC")
print(gb.cls.value_counts().to_string())
