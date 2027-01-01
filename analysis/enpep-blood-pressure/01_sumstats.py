#!/usr/bin/env python3
"""Rows for the ENPEP stop-gain rs33966350 (chr4:110510288 G>A, GRCh38) from two full GWAS summary statistics files.

  1. CSF SomaScan pQTL for glutamyl aminopeptidase (ENPEP), Western et al. 2024, GWAS Catalog GCST90422728:
     every variant in the window chr4:110,300,000-110,600,000 around ENPEP, the row for rs33966350, and its rank
     in the window by P value (is the stop-gain the lead CSF signal at the gene?).
  2. Systolic blood pressure in UK Biobank, Teixeira et al. 2024, GCST90310304: the row for rs33966350.

Inputs are the rows that fetch_data.sh read from the harmonised, tabix-indexed public files. Writes
results/csf_enpep_window.tsv, results/sumstats_rows.tsv and results/numbers_sumstats.json.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "enpep-blood-pressure" / "dl" / "sumstats"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
CHROM, POS, REF, ALT = "4", 110510288, "G", "A"
WIN = (110_300_000, 110_600_000)


def read_region(path, start, end):
    df = pd.read_csv(path, sep="\t", dtype={"chromosome": str})
    for c in ("base_pair_location", "beta", "standard_error", "effect_allele_frequency", "neg_log_10_p_value", "p_value", "n"):
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df[(df.chromosome == CHROM) & df.base_pair_location.between(start, end)]
    if df.empty:
        raise RuntimeError(f"no rows in {path} for {CHROM}:{start}-{end}")
    return df


def stop_row(df, label):
    r = df[(df.base_pair_location == POS) & (df.effect_allele == ALT) & (df.other_allele == REF)]
    if len(r) != 1:
        raise RuntimeError(f"{label}: expected one row for {CHROM}:{POS} {REF}>{ALT}, found {len(r)}:\n{df[df.base_pair_location == POS]}")
    r = r.iloc[0]
    z = r.beta / r.standard_error
    out = {"effect_allele": r.effect_allele, "other_allele": r.other_allele, "beta": float(r.beta),
           "se": float(r.standard_error), "eaf": float(r.effect_allele_frequency),
           "z": float(z), "p_from_z": float(2 * stats.norm.sf(abs(z))),
           "ci_lo": float(r.beta - 1.96 * r.standard_error), "ci_hi": float(r.beta + 1.96 * r.standard_error)}
    if "neg_log_10_p_value" in r and not math.isnan(r.neg_log_10_p_value):
        out["p_reported"] = float(10 ** -r.neg_log_10_p_value)
    elif "p_value" in r and not math.isnan(r.p_value):
        out["p_reported"] = float(r.p_value)
    if "n" in r and not math.isnan(r.n):
        out["n"] = int(r.n)
    for c in ("rsid", "rs_id", "hm_rsid"):
        if c in r and isinstance(r[c], str) and r[c].startswith("rs"):
            out["rsid"] = r[c]
    return out


# ---------------------------------------------------------------- CSF pQTL window
csf = read_region(DL / "GCST90422728_enpep_window.tsv", *WIN)
csf = csf[csf.beta.notna() & csf.standard_error.notna()].copy()
csf["z"] = csf.beta / csf.standard_error
csf["mlog10p"] = csf["neg_log_10_p_value"] if "neg_log_10_p_value" in csf else -csf["p_value"].map(math.log10)
csf = csf.sort_values(["base_pair_location", "effect_allele", "other_allele"]).reset_index(drop=True)
s = stop_row(csf, "CSF")
ranked = csf.sort_values(["mlog10p", "base_pair_location"], ascending=[False, True]).reset_index(drop=True)
rank = int(ranked.index[(ranked.base_pair_location == POS) & (ranked.effect_allele == ALT)][0]) + 1
second = ranked.iloc[1] if rank == 1 else ranked.iloc[0]
keep = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
        "effect_allele_frequency", "mlog10p"] + [c for c in ("rsid", "rs_id") if c in csf] + (["n"] if "n" in csf else [])
csf[keep].to_csv(RES / "csf_enpep_window.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- SBP row
sbp = read_region(DL / "GCST90310304_rs33966350.tsv", POS - 5, POS + 5)
b = stop_row(sbp, "SBP")

rows = pd.DataFrame([{"source": "GCST90422728 CSF ENPEP (Western 2024)", **s},
                     {"source": "GCST90310304 SBP mmHg (Teixeira 2024)", **b}])
rows.to_csv(RES / "sumstats_rows.tsv", sep="\t", index=False, float_format="%.6g")

num = {
    "csf_window": f"chr{CHROM}:{WIN[0]}-{WIN[1]}",
    "csf_window_n_variants": int(len(csf)),
    "csf_window_mb": [WIN[0] / 1e6, WIN[1] / 1e6],
    "csf_window_kb": (WIN[1] - WIN[0]) // 1000,
    # rs6818198 (chr4:110434637) is not in the CSF file, so its CSF effect is read through a proxy
    "csf_rs6818198_present": bool((csf.base_pair_location == 110434637).any()),
    "csf_stop": s,
    "csf_stop_rank_in_window": rank,
    "csf_next_best": {"pos": int(second.base_pair_location), "effect_allele": second.effect_allele,
                      "beta": float(second.beta), "mlog10p": float(second.mlog10p),
                      "p": float(10 ** -second.mlog10p)},
    "csf_stop_mlog10p": float(ranked.loc[rank - 1, "mlog10p"]),
    # lead common variant in the window (minor allele frequency above 5%)
    "csf_common_lead": (lambda r: {"pos": int(r.base_pair_location), "rsid": r.rsid, "effect_allele": r.effect_allele,
                                   "other_allele": r.other_allele, "eaf": float(r.effect_allele_frequency),
                                   "beta": float(r.beta), "se": float(r.standard_error),
                                   "p": float(10 ** -r.mlog10p), "n": int(r.n)})(
        ranked[ranked.effect_allele_frequency.between(0.05, 0.95)].iloc[0]),
    "csf_n_variants_p_below_5e-8": int((csf.mlog10p > -math.log10(5e-8)).sum()),
    "sbp_teixeira_stop": b,
}
json.dump(num, open(RES / "numbers_sumstats.json", "w"), indent=1, sort_keys=True)
print(json.dumps(num, indent=1))
