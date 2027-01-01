"""Align every summary-statistic record to the HMTB-raising allele of the KYAT3 haplotype.

Inputs: DATA/kyat3-hmtb/dl/rows/<acc>.tsv (01_fetch_rows.py), dl/catalog/ (00_fetch_catalog.py), cohort_lookups.tsv.
Outputs (results/):
  cohort_panel.tsv   one row per cohort study: the marker read (rs2765527, or the first proxy present), its effect
                     on the trait per HMTB-raising allele (beta, SE, z), p, allele frequency and sample size
  clsa_scan.tsv      z per HMTB-raising allele (rs2765527-T) for every CLSA metabolite study in the scan set
  locus.tsv          every record in the locus window for the window studies (position, rsid, p, z per effect allele)
  leads.tsv          the lead record (smallest p) of each window study and its linkage with rs2765527
"""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ANCHOR, DL, HERE, MARKER_ORDER, MARKERS, RES  # noqa: E402


def read_rows(acc):
    f = DL / "rows" / f"{acc}.tsv"
    if not f.exists():
        raise FileNotFoundError(f"missing rows for {acc}: run fetch_data.sh")
    lines = [l.rstrip("\n").split("\t") for l in open(f) if not l.startswith("#")]
    hdr, recs = lines[0], lines[1:]
    d = pd.DataFrame(recs, columns=hdr) if recs else pd.DataFrame(columns=hdr)
    if "hm_pos" in d:
        # older harmonized format (here Sun et al. 2018): use the harmonized GRCh38 position, alleles, beta, and rsID;
        # the standard error and p value do not depend on allele orientation
        d = d[~d.hm_pos.isin(["NA", ""])].copy()
        for new_c, hm_c in (("base_pair_location", "hm_pos"), ("effect_allele", "hm_effect_allele"),
                            ("other_allele", "hm_other_allele"), ("beta", "hm_beta"), ("rsid", "hm_rsid"),
                            ("effect_allele_frequency", "hm_effect_allele_frequency")):
            d[new_c] = d[hm_c]
    for c in ("base_pair_location", "beta", "standard_error", "p_value", "effect_allele_frequency"):
        if c in d:
            d[c] = pd.to_numeric(d[c].replace({"NA": np.nan, "": np.nan}), errors="coerce")
    for c in ("n", "N", "sample_size"):
        if c in d:
            d["n_rec"] = pd.to_numeric(d[c].replace({"NA": np.nan, "": np.nan}), errors="coerce")
            break
    else:
        d["n_rec"] = np.nan
    if "rsid" not in d:
        d["rsid"] = ""
    return d


def p_value(beta, se, p):
    """p from the file; where the file rounds it to 0, from z (two-sided normal)."""
    if p > 0:
        return float(p)
    return float(2 * norm.sf(abs(beta / se)))


def aligned(d, rs):
    """The record of marker rs aligned to its HMTB-raising allele, or None."""
    pos, up, other = MARKERS[rs]
    s = d[d.base_pair_location == pos]
    for r in s.itertuples():
        alle = {r.effect_allele.upper(), r.other_allele.upper()}
        if alle != {up, other}:
            continue
        sign = 1 if r.effect_allele.upper() == up else -1
        eaf = r.effect_allele_frequency
        return dict(marker=rs, beta=sign * r.beta, se=r.standard_error, z=sign * r.beta / r.standard_error,
                    p=p_value(r.beta, r.standard_error, r.p_value),
                    raise_freq=(eaf if sign == 1 else 1 - eaf) if not math.isnan(eaf) else np.nan, n=r.n_rec)
    return None


def main():
    cohort = list(csv.DictReader(open(HERE / "cohort_lookups.tsv"), delimiter="\t"))
    crec = {r["accession_id"]: r for r in json.load(open(DL / "catalog" / "cohort_studies.json"))}
    ld = {x["variation2"]: float(x["r2"]) for x in json.load(open(DL / "api" / f"ensembl_ld_{ANCHOR}_EUR.json"))}
    ld[ANCHOR] = 1.0

    rows = []
    for r in cohort:
        d = read_rows(r["acc"])
        hit = None
        for rs in MARKER_ORDER:
            hit = aligned(d, rs)
            if hit:
                break
        if hit is None:
            raise RuntimeError(f"{r['acc']}: none of the haplotype markers is present")
        rows.append(dict(acc=r["acc"], study=r["study"], sample_set=r["sample_set"], fluid=r["fluid"], trait=r["trait"],
                         catalog_sample=crec[r["acc"]]["initial_sample_size"], r2_with_anchor=ld.get(hit["marker"]),
                         **hit))
    P = pd.DataFrame(rows)
    P.to_csv(RES / "cohort_panel.tsv", sep="\t", index=False, float_format="%.6g")
    print(P[["sample_set", "trait", "marker", "z", "p", "n"]].to_string())

    scan = pd.read_csv(DL / "catalog" / "clsa_scan.tsv", sep="\t")
    out = []
    for r in scan.itertuples():
        d = read_rows(r.acc)
        hit = aligned(d, ANCHOR)
        if hit is None:
            out.append(dict(acc=r.acc, trait=r.trait, present=False))
            continue
        out.append(dict(acc=r.acc, trait=r.trait, present=True, beta=hit["beta"], se=hit["se"], z=hit["z"], p=hit["p"],
                        n=hit["n"]))
    S = pd.DataFrame(out)
    S["named"] = ~S.trait.str.lower().str.startswith("x-")
    S = S.sort_values("acc").reset_index(drop=True)
    S.to_csv(RES / "clsa_scan.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"CLSA scan: {len(S)} studies, {int(S.present.sum())} with {ANCHOR}")

    loc, leads = [], []
    for r in cohort:
        if r["read"] != "window":
            continue
        d = read_rows(r["acc"])
        d = d[d.standard_error > 0].copy()
        d["z"] = d.beta / d.standard_error
        d["p"] = [p_value(b, s, p) for b, s, p in zip(d.beta, d.standard_error, d.p_value)]
        d["mlog10p"] = [-math.log10(p) if p > 0 else norm.logsf(abs(z)) / -math.log(10) + math.log10(0.5)
                        for p, z in zip(d.p, d.z)]
        d["acc"] = r["acc"]
        d["trait"] = r["trait"]
        d["sample_set"] = r["sample_set"]
        loc.append(d[["acc", "sample_set", "trait", "base_pair_location", "rsid", "effect_allele", "other_allele",
                      "z", "p", "mlog10p"]])
        top = d.sort_values(["p", "base_pair_location"]).iloc[0]
        leads.append(dict(acc=r["acc"], sample_set=r["sample_set"], trait=r["trait"], lead_pos=int(top.base_pair_location),
                          lead_rsid=top.rsid, lead_p=top.p, lead_mlog10p=top.mlog10p, r2_with_anchor=ld.get(top.rsid, np.nan),
                          n_records=len(d)))
    L = pd.concat(loc).sort_values(["acc", "base_pair_location", "effect_allele"]).reset_index(drop=True)
    L.to_csv(RES / "locus.tsv", sep="\t", index=False, float_format="%.6g")
    Ld = pd.DataFrame(leads)
    Ld.to_csv(RES / "leads.tsv", sep="\t", index=False, float_format="%.6g")
    print(Ld.to_string())


if __name__ == "__main__":
    main()
