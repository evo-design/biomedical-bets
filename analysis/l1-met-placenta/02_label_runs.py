#!/usr/bin/env python3
"""Run-level labels for placenta and related SRA runs, from metadata only (no junction counts are read here).

Applies the study labels in placenta_study_labels.tsv (written from SRA metadata by a large language model) (first matching row per run; a row's run_filter is a
case-insensitive regex on the sample title and attributes, empty = all runs of the study). Fields marked 'parse' are
read from each run's metadata with the rules below. Runs that duplicate another run (identical junction coverage and
uniquely mapped read count) are dropped, keeping the first by study and rail_id.
Output: results/placenta_runs.tsv."""
import re
import numpy as np
import pandas as pd
from common import BIG, RES, HERE

lab = pd.read_csv(HERE / "placenta_study_labels.tsv", sep="\t", dtype=str).fillna("")
s = pd.read_csv(BIG / "meta_sra.tsv.gz", sep="\t", dtype=str)
s = s[s.study.isin(lab.study)].copy()
s["rail_id"] = s.rail_id.astype(int)
s["txt"] = (s.sample_title.fillna("") + " | " + s.sample_attributes.fillna("") + " | " +
            s.experiment_title.fillna(""))

TRI = [("first", r"first trimester|\b1T\.|trimester;;1\b|WEEK1[0-3]\b|week ?[5-9]\b|week 1[0-3]\b|"
                 r"embryo, 1[0-3] weeks|gestational age;;([5-9]|1[0-3])\b|6 to 12 weeks"),
       ("second", r"second trimester|\b2T\.|trimester;;2\b|gestational age;;(1[4-9]|2[0-7])\b|week 24\b|day 113|"
                  r"gestational age;;18-22"),
       ("term", r"third trimester|\b3T\.|full[- ]term|\bterm\b|42 weeks|gestational age;;(3[7-9]|4[0-2])")]
# a control sample titled CTR<n> is a control even when its attributes describe the study's complicated group
COMP = [("none", r"^CTR\d+\b"), ("trisomy 21", r"trisomy 21"), ("preeclampsia and IUGR", r"preeclampsia and iugr|PE ?\+ ?IUGR|IUGR and PE"),
        ("preeclampsia", r"preeclampsia|pre-eclampsia"), ("IUGR", r"IUGR|growth restrict"),
        ("gestational diabetes", r"gestational diabetes|\bGDM\b|diabet"),
        ("maternal Chagas", r"seropositive"), ("recurrent miscarriage", r"recurrent|RSA\b|unexplained"),
        ("preterm birth", r"preterm"), ("none", r"control|normal|seronegative|induced abortion|term")]


def parse(text, rules, default):
    for name, rx in rules:
        if re.search(rx, text, re.I):
            return name
    return default


rows = []
for _, r in s.iterrows():
    cand = lab[lab.study == r.study]
    hit = None
    for _, l in cand.iterrows():
        if l.run_filter == "" or re.search(l.run_filter, r.txt, re.I):
            hit = l
            break
    if hit is None:
        continue
    tri = parse(r.txt, TRI, "unknown") if hit.trimester == "parse" else hit.trimester
    comp = parse(r.txt, COMP, "unknown") if hit.complication == "parse" else hit.complication
    rows.append({"rail_id": r.rail_id, "external_id": r.external_id, "study": r.study, "group": hit.group,
                 "compartment": hit.compartment, "trimester": tri, "complication": comp,
                 "library_selection": r.library_selection, "library_layout": r.library_layout,
                 "junction_coverage": pd.to_numeric(r.junction_coverage, errors="coerce"),
                 "intron_sum_pct": pd.to_numeric(r["intron_sum_%"], errors="coerce"),
                 "uniq_reads": pd.to_numeric(r["star.uniquely_mapped_reads_number"], errors="coerce"),
                 "read_length": pd.to_numeric(r["star.average_input_read_length"], errors="coerce"),
                 "sample_title": str(r.sample_title)[:80], "note": hit.note})
d = pd.DataFrame(rows).sort_values(["study", "rail_id"]).reset_index(drop=True)
d = d[d.group != "duplicate"]
key = d.junction_coverage.astype(str) + "_" + d.uniq_reads.astype(str)
dup = key.duplicated(keep="first") & d.junction_coverage.notna()
print("duplicate runs dropped:", int(dup.sum()), d.loc[dup, "study"].value_counts().to_dict(), flush=True)
d = d[~dup]
d.to_csv(RES / "placenta_runs.tsv", sep="\t", index=False)
print(d.groupby("group").agg(runs=("rail_id", "size"), studies=("study", "nunique")).to_string(), flush=True)
t = d[d.group == "tissue"]
print(t.groupby(["compartment", "trimester"]).size().to_string(), flush=True)
print(t.complication.value_counts().to_string(), flush=True)
