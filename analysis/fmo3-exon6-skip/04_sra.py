#!/usr/bin/env python3
"""Held-out check in public RNA-seq outside GTEx and TCGA (recount3 SRA compilation srav3h, via Snaptron): FMO3 exon 6
skip fraction in non-tumor lung tissue against non-tumor liver tissue.

Samples carrying any exon 5-7 or exon 5-6 read are joined to their SRA metadata (study, sample, and experiment text).
Tissue samples are classified with fixed text rules (below): the organ must be named, the sample must be described as
normal, non-tumor, adjacent, healthy, or control, and cell cultures, sorted cells, organoids, fetal tissue, tumors, and
other non-tissue material are excluded. Four series are set aside: the Human Protein Atlas tissue series (ERP003613) and
three lung-fibrosis series (SRP095361, SRP108496, SRP033095). Samples need at least 5 local reads.
Outputs: results/sra_samples.tsv, sra_studies.tsv, sra_summary.json.
"""
import csv
from scipy.stats import mannwhitneyu
from common import *

csv.field_size_limit(10 ** 9)
cnt = junction_table("srav3h")[["skip", "inc5"]]
cnt = cnt[(cnt.skip + cnt.inc5) > 0]
want = set(cnt.index.astype(int))
keep = ["rail_id", "external_id", "study", "sample_acc", "study_title", "experiment_title", "sample_description",
        "library_source", "library_selection", "library_strategy", "sample_attributes", "sample_title"]
rows = []
with open(SNAP / "srav3h_samples.tsv", newline="", errors="replace") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    idx = [hdr.index(k) for k in keep]
    for line in f:
        a = line.rstrip("\n").split("\t")
        try:
            rid = int(a[0])
        except ValueError:
            continue
        if rid in want:
            rows.append([a[i] if i < len(a) else "" for i in idx])
m = pd.DataFrame(rows, columns=keep)
m["rail_id"] = m.rail_id.astype(int)
print(f"SRA runs with local reads {len(want)}; metadata rows found {len(m)}", flush=True)
if len(m) != len(want):
    raise SystemExit("metadata missing for some runs")
d = m.set_index("rail_id").join(cnt, how="inner").reset_index()
d = add_skip(d)
d = d[~d.study.isin(SRA_SET_ASIDE)].copy()

samp = (d.sample_title.fillna("") + " | " + d.sample_attributes.fillna("") + " | " + d.sample_description.fillna("")).str.lower()
alltxt = (d.study_title.fillna("") + " | " + d.experiment_title.fillna("") + " | " + samp).str.lower()
EXCL = (r"fibroblast|epithelial cell|airway epithel|bronchial epithel|hbec|\bali\b|cultur|organoid|ipsc|pluripotent|\bpdx\b|"
        r"xenograft|sorted|cd8|cd4|t cell|macrophage|smooth muscle|beas|a549|imr-?90|mrc-?5|fetal|embryo|metasta|"
        r"single[- ]cell|carcinoid|basal cell|atii|lymph node|cell line;;(?!na\b|not)|cell_line;;(?!na\b|no\b|not)|"
        r"hepatocyte|heparg|hepg2|huh|primary human|phh|progenitor|laser capture|micro-?dissect|ffpe|ribosom|polysom|"
        r"rip-seq|small rna|exosom|extracellular|circulating|plasma|serum|blood")
NORMAL = r"normal|non-?cancer|non-?tumou?r|non-?neoplastic|adjacent|healthy|control|copd|ntl\b|non-?malignant|uninfected"
TUMOR = r"tumou?r|carcinoma|cancer|nsclc|luad|lusc|\bscc\b|\bhcc\b|hepatoblastoma|cholangio|neoplas|malignan"
NOT_TUMOR = r"adjacent|non-?tumou?r|non-?cancer|non-?neoplastic|normal|ntl\b|non-?malignant"


def classify(organ_re):
    o = alltxt.str.contains(organ_re) & samp.str.contains(organ_re + r"|tissue|biopsy|resect")
    tum = samp.str.contains(TUMOR) & ~samp.str.contains(NOT_TUMOR)
    return o & ~alltxt.str.contains(EXCL) & samp.str.contains(NORMAL) & ~tum


d["organ"] = ""
lung = classify(r"lung|pulmon") & ~alltxt.str.contains(r"liver|hepat")
liver = classify(r"liver|hepat") & ~alltxt.str.contains(r"lung|pulmon")
d.loc[lung, "organ"] = "lung"
d.loc[liver, "organ"] = "liver"
sel = d[(d.organ != "") & (d.local >= MIN_LOCAL)].sort_values(["organ", "study", "external_id"]).reset_index(drop=True)
sel[["organ", "study", "external_id", "skip", "inc5", "local", "frac"]].to_csv(
    RES / "sra_samples.tsv", sep="\t", index=False, float_format="%.6g")
st = (sel.groupby(["organ", "study"])
      .agg(n=("frac", "size"), median=("frac", "median"), skip_sum=("skip", "sum"), local_sum=("local", "sum"),
           title=("study_title", lambda x: str(x.iloc[0])[:90]))
      .reset_index().sort_values(["organ", "n", "study"], ascending=[True, False, True]))
st.to_csv(RES / "sra_studies.tsv", sep="\t", index=False, float_format="%.6g")
L, V = sel[sel.organ == "lung"], sel[sel.organ == "liver"]
u = mannwhitneyu(L.frac, V.frac, alternative="greater")
s3 = st[st.n >= 3]
u2 = mannwhitneyu(s3[s3.organ == "lung"]["median"], s3[s3.organ == "liver"]["median"], alternative="greater")
# lung studies other than single-sample off-tissue entries: per-study medians
res = dict(lung_n=len(L), lung_studies=int(L.study.nunique()), lung_median=float(L.frac.median()),
           lung_q25=float(L.frac.quantile(0.25)), lung_q75=float(L.frac.quantile(0.75)),
           lung_pooled=float(L.skip.sum() / L.local.sum()),
           liver_n=len(V), liver_studies=int(V.study.nunique()), liver_median=float(V.frac.median()),
           liver_pooled=float(V.skip.sum() / V.local.sum()),
           mw_p=float(u.pvalue), study3_lung=int((s3.organ == "lung").sum()), study3_liver=int((s3.organ == "liver").sum()),
           study3_p=float(u2.pvalue),
           lung_study_median_min_n3=float(s3[s3.organ == "lung"]["median"].min()),
           liver_study_median_max_n3=float(s3[s3.organ == "liver"]["median"].max()))
dump(res, RES / "sra_summary.json")
print(json.dumps(res, indent=1))
with pd.option_context("display.width", 250, "display.max_colwidth", 70):
    print(st.to_string(index=False))
