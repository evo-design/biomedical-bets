#!/usr/bin/env python3
"""Slim sample tables from the Snaptron metadata and the list of candidate placenta studies in SRA.

Writes DATA/<slug>/meta_{tcga,gtex,sra}.tsv.gz and results/placenta_candidate_studies.tsv. The candidate list holds
every srav3h study with at least one run whose study title, abstract, sample title, sample attributes, experiment
title or sample description mentions placenta, trophoblast, villi, decidua, chorion, amnion, trophectoderm or a
trophoblast cell line. Studies are labelled from this table (placenta_study_labels.tsv, written by a large language
model, Claude Opus 5.5, Anthropic) without the junction counts."""
import re
import pandas as pd
from common import SNAP, BIG, RES

RES.mkdir(parents=True, exist_ok=True)

# TCGA: project, sample type, case
t = pd.read_csv(SNAP / "tcgav2_samples.tsv", sep="\t", low_memory=False,
                usecols=["rail_id", "gdc_cases.project.project_id", "gdc_cases.samples.sample_type", "gdc_cases.case_id",
                         "junction_coverage"])
t = t.rename(columns={"gdc_cases.project.project_id": "project", "gdc_cases.samples.sample_type": "stype",
                      "gdc_cases.case_id": "case"})
t["project"] = t.project.str.replace("TCGA-", "", regex=False)
st = t.stype.fillna("")
tum = st.isin(["Primary Tumor", "Primary solid Tumor"]) | ((t.project == "LAML") & st.str.contains("Primary Blood"))
t["tissue_class"] = "other"
t.loc[tum, "tissue_class"] = "tumour"
t.loc[st == "Solid Tissue Normal", "tissue_class"] = "normal"
t.sort_values("rail_id").to_csv(BIG / "meta_tcga.tsv.gz", sep="\t", index=False)
print("TCGA", len(t), t.tissue_class.value_counts().to_dict(), flush=True)

# GTEx v8: tissue, ischaemic time, RNA integrity, Hardy scale
g = pd.read_csv(SNAP / "gtexv2_samples.tsv", sep="\t", low_memory=False,
                usecols=["rail_id", "SMTSD", "SMTS", "SMTSISCH", "SMRIN", "DTHHRDY", "SUBJID", "junction_coverage"])
g = g.rename(columns={"SMTSD": "tissue"})
g.sort_values("rail_id").to_csv(BIG / "meta_gtex.tsv.gz", sep="\t", index=False)
print("GTEx", len(g), g.tissue.nunique(), "tissues", flush=True)

# SRA human
cols = ["rail_id", "external_id", "study", "study_title", "study_abstract", "sample_title", "sample_attributes",
        "experiment_title", "sample_description", "library_selection", "library_layout", "library_source",
        "library_strategy", "library_construction_protocol", "platform_model", "junction_coverage", "intron_sum_%",
        "star.uniquely_mapped_reads_number", "star.average_input_read_length"]
chunks = []
for ch in pd.read_csv(SNAP / "srav3h_samples.tsv", sep="\t", usecols=cols, dtype=str, chunksize=50000,
                      on_bad_lines="error"):
    for c in ["study_abstract", "sample_attributes", "library_construction_protocol", "sample_description"]:
        ch[c] = ch[c].str.slice(0, 800)
    chunks.append(ch)
s = pd.concat(chunks, ignore_index=True)
s["rail_id"] = s.rail_id.astype(int)
s = s.sort_values("rail_id")
s.to_csv(BIG / "meta_sra.tsv.gz", sep="\t", index=False)
print("SRA", len(s), s.study.nunique(), "studies", flush=True)

PLAC = re.compile(r"placenta|placental|trophoblast|chorionic vill|villous|villi\b|decidua|chorion|amnion|amniotic|"
                  r"trophectoderm|syncytio|BeWo|JEG-?3|\bJAR\b|HTR-?8|Swan ?71|basal plate|fetal membrane|"
                  r"preeclampsia|pre-eclampsia|umbilical|HUVEC", re.I)
fields = ["study_title", "study_abstract", "sample_title", "sample_attributes", "experiment_title", "sample_description"]
hit = pd.Series(False, index=s.index)
for c in fields:
    hit |= s[c].fillna("").str.contains(PLAC)
s["plac_hit"] = hit
cand = s[s.study.isin(s.loc[hit, "study"].unique())]
rows = []
for st_, x in cand.groupby("study"):
    attrs = x.sample_attributes.fillna("").str.replace(r"\s+", " ", regex=True)
    rows.append({"study": st_, "n_runs": len(x), "n_runs_keyword": int(x.plac_hit.sum()),
                 "study_title": str(x.study_title.iloc[0])[:200],
                 "library_selection": ";".join(sorted(x.library_selection.fillna("NA").unique()))[:60],
                 "median_junction_coverage": float(pd.to_numeric(x.junction_coverage, errors="coerce").median()),
                 "example_sample_titles": " | ".join(x.sample_title.fillna("").drop_duplicates().head(4))[:300],
                 "example_attributes": " | ".join(attrs.drop_duplicates().head(3))[:600],
                 "study_abstract": str(x.study_abstract.iloc[0])[:500]})
out = pd.DataFrame(rows).sort_values("study")
out.to_csv(RES / "placenta_candidate_studies.tsv", sep="\t", index=False)
print(len(out), "candidate studies;", int(out.n_runs.sum()), "runs", flush=True)
