"""Bulk RNA-seq of sorted microglia, cultured or stem-cell-derived microglia, and blood or liver monocytes and
macrophages (resting and stimulated), from public SRA studies through Snaptron (srav3h).

Inputs (cached by 00_fetch_api.py): Snaptron sample metadata for three study-title searches, junctions overlapping each
gene, Ensembl gene coordinates; bulk_cohorts.tsv defines each cohort by study and by regular expressions on the sample
title and attributes. Counts: reads of annotated junctions that lie inside the gene and on its strand. Runs of the
same BioSample are summed. Three normalisations per sample: per 10^9 sequenced bases, per 10^6 junction reads of the
sample (Snaptron junction_coverage), and per 1,000 housekeeping junction reads (mean of GAPDH and RPL13A).
Outputs: results/bulk_samples.tsv (one row per sample), results/bulk_cohorts.tsv (cohort means and medians).
"""
import json
import re

import numpy as np
import pandas as pd

from common import DL, HERE, RES

API = DL / "api"
GENES = ["RASGEF1C", "TREM2", "CD33", "P2RY12", "CX3CR1", "GAPDH", "RPL13A"]
SHOW = ["RASGEF1C", "TREM2", "CD33", "P2RY12", "CX3CR1"]
QUERIES = ["microglia", "GPBAR1", "SREBP"]


def read_samples(path):
    lines = open(path).read().rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    rows = [line.split("\t") for line in lines[1:]]
    short = sum(len(r) < len(hdr) for r in rows)
    if short:
        raise SystemExit(f"{short} sample rows in {path} have fewer fields than the header")
    # Lucene sample rows can carry extra trailing fields not named in the header; the named fields come first.
    return pd.DataFrame([r[:len(hdr)] for r in rows], columns=hdr)


def main():
    coh = pd.read_csv(HERE / "bulk_cohorts.tsv", sep="\t", dtype=str, keep_default_na=False)
    S = pd.concat([read_samples(API / f"snaptron_samples_{q}.tsv") for q in QUERIES]).drop_duplicates("rail_id")
    S = S[S.study_acc.isin(set(coh.study))].copy()
    S["rail_id"] = S.rail_id.astype(int)
    for c in ["run_total_bases", "junction_coverage"]:
        S[c] = pd.to_numeric(S[c], errors="raise")
    S["cohort"] = ""
    for _, c in coh.iterrows():
        m = S.study_acc == c.study
        if c.title_regex:
            m &= S.sample_title.str.contains(c.title_regex, regex=True)
        if c.attr_regex:
            m &= S.sample_attributes.str.contains(c.attr_regex, regex=True)
        if (S.loc[m, "cohort"] != "").any():
            raise SystemExit(f"cohort {c.cohort} overlaps another cohort")
        if not m.any():
            raise SystemExit(f"cohort {c.cohort} matched no samples")
        S.loc[m, "cohort"] = c.cohort
    S = S[S.cohort != ""].copy()
    rails = set(S.rail_id)

    counts = {}
    for g in GENES:
        d = json.load(open(API / f"ensembl_{g}.json"))
        st, en, strand = int(d["start"]), int(d["end"]), "+" if d["strand"] == 1 else "-"
        acc = dict.fromkeys(rails, 0)
        nj = 0
        with open(API / f"snaptron_junc_{g}.tsv") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            i_st, i_en, i_ann, i_s, i_str = (hdr.index(k) for k in ["start", "end", "annotated", "samples", "strand"])
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[i_ann] == "0" or f[i_str] != strand or int(f[i_st]) < st or int(f[i_en]) > en:
                    continue
                nj += 1
                for tok in f[i_s].strip(",").split(","):
                    rid, cnt = tok.split(":")
                    rid = int(rid)
                    if rid in acc:
                        acc[rid] += int(cnt)
        if nj == 0:
            raise SystemExit(f"no annotated junctions inside {g}")
        print(f"{g}: {nj} annotated same-strand junctions inside the gene", flush=True)
        counts[g] = acc
    for g in GENES:
        S[g] = S.rail_id.map(counts[g])

    # one row per BioSample: sum runs
    agg = {c: "sum" for c in GENES + ["run_total_bases", "junction_coverage"]}
    agg.update({c: "first" for c in ["study_acc", "cohort", "sample_title"]})
    agg["rail_id"] = "count"
    P = S.groupby("sample_acc").agg(agg).rename(columns={"rail_id": "n_runs"}).reset_index()
    hk = (P.GAPDH + P.RPL13A) / 2
    if (hk == 0).any():
        raise SystemExit("a sample has no housekeeping junction reads")
    for g in SHOW:
        P[g + "_per1e9bases"] = 1e9 * P[g] / P.run_total_bases
        P[g + "_perMjunc"] = 1e6 * P[g] / P.junction_coverage
        P[g + "_per1000HK"] = 1000 * P[g] / hk
    P = P.merge(coh[["cohort", "class", "label", "reference"]], on="cohort")
    P = P.sort_values(["cohort", "sample_acc"]).reset_index(drop=True)
    RES.mkdir(exist_ok=True)
    P.to_csv(RES / "bulk_samples.tsv", sep="\t", index=False, float_format="%.6g")

    rows = []
    for c in coh.cohort:
        q = P[P.cohort == c]
        r = dict(cohort=c, n_samples=len(q), study=q.study_acc.iloc[0], cls=q["class"].iloc[0], label=q.label.iloc[0])
        for g in SHOW:
            for k in ["per1e9bases", "perMjunc", "per1000HK"]:
                r[f"{g}_{k}_mean"] = q[f"{g}_{k}"].mean()
                r[f"{g}_{k}_median"] = q[f"{g}_{k}"].median()
        rows.append(r)
    C = pd.DataFrame(rows).rename(columns={"cls": "class"})
    C.to_csv(RES / "bulk_cohorts.tsv", sep="\t", index=False, float_format="%.6g")
    show = ["cohort", "n_samples"] + [f"RASGEF1C_{k}_mean" for k in ["per1e9bases", "perMjunc", "per1000HK"]] + \
        ["P2RY12_perMjunc_mean", "TREM2_perMjunc_mean"]
    print(C[show].round(3).to_string())


if __name__ == "__main__":
    main()
