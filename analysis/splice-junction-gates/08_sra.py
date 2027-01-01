#!/usr/bin/env python3
"""Normal states outside GTEx, and pure cancer cells, in recount3 SRA human (srav3h; 316,449 runs).

For each neojunction (RAC1, and SEPTIN9 as a secondary candidate), every run gets its junction and host counts.
Runs are well-powered at the TCGA thresholds (s_T and R from results/power_summary.tsv). Because few runs reach R,
each label also gets the GTEx test of 06_tcga_gtex.py over all its runs: expected positives = sum over runs of
P(>= 2 junction reads) at s_T given the run's host reads, observed = runs with >= 2 reads, O/E with an exact Poisson
interval on the observed count (runs of one study are not independent, so that interval is optimistic). Runs are
labelled by keyword rules (CANCER, LINES, KEYWORDS, GUT below) applied to the study title and abstract and to the
run's sample title and attributes, with "fetal bovine serum" and similar phrases removed first:
  ccle (SRP186687, the Cancer Cell Line Encyclopedia); cancer (any cancer or tumor word, a named cancer cell line,
  or ccle); cell_line (non-cancer cell lines, immortalized cells, stem cell lines); primary_noncancer (neither), and
  within it fetal,
  inflamed (inflammatory disease, infection, wounds), inflamed_gut (inflamed and a bowel word), primary_culture
  (primary cells or organoids in culture), immune (blood and immune cells) and placenta. A run can carry several
  labels. The rules guard against two mislabelling patterns found by spot-checking runs (cancer and cell-line runs
  read as primary tissue, "fetal bovine serum" read as fetal).
Pooled shares get 95% bootstrap intervals resampling studies (runs of a study move together; CCLE, a single study
of distinct lines, resamples lines).
Outputs: results/sra_categories.tsv (per label: runs, well-powered runs, positives, pooled shares, observed and
expected positives), results/sra_studies.tsv (every study with >= 10 well-powered runs or >= 10 expected positives
for a target; a study is labelled by the majority of its runs), results/ccle_by_lineage.tsv, and
numbers_sra.json. CCLE lineage is the part of the CCLE name after the first underscore."""
import re

import numpy as np
import pandas as pd
from sjg import INTER, MIN_READS, RES, meta, p_detect, poisson_ci, wide, write_json

M = meta("srav3h")
FBS = r"fetal (bovine|calf) serum|foetal (bovine|calf) serum|\bfbs\b|\bfcs\b"
txt = (M.study_title.fillna("") + " " + M.study_abstract.fillna("")).str.lower().str.replace("_", " ") \
    .str.replace(FBS, " ", regex=True)
stxt = (M.sample_title.fillna("") + " " + M.sample_attributes.fillna("")).str.lower().str.replace("_", " ") \
    .str.replace(FBS, " ", regex=True)
CANCER = (r"cancer|tumou?r|carcinom|cacinoma|leukaemia|leukemia|lymphoma|melanoma|glioma|glioblastoma|sarcoma|"
          r"neoplas|myeloma|metasta|oncogen|neuroblastoma|blastoma|adenoma|\bpdac\b|\blusc\b|\bluad\b|\bhcc\b|"
          r"mesotheliom|seminoma|\baml\b|\bdlbcl\b|"
          # cancer-derived cell lines named without a cancer word
          r"hep ?3b|h1299|\bkb cells|\bhela\b|\bmcf-?7\b|\bk562|\bhepg2|\ba549|\bhct-?116|\bu2os|\bjurkat|\blncap|"
          r"\bsh-sy5y|\bcaco-?2|\bt84\b|\bsw480|\bsw620|\bht-?29\b|\bcalu-?3|\bthp-?1\b|"
          r"universal human reference|\buhrr\b")
LINES = (r"cell[ _]lines?\b|immortali[sz]ed|hek ?293|hacat|cfbe|beas-?2b|mcf-?10a|rpe-?1|imr-?90|wi-?38|"
         r"gm[0-9]{4,5}|lymphoblastoid|lcls?\b|ipsc|induced pluripotent|embryonic stem|\bhesc|"
         r"\b293t? cells|\b293t\b|fl[il]?p-?in|-tert[0-9]*\b|\btert-?immortal|immortal\b|mdah041")
KEYWORDS = {
    "fetal": r"(?:fetal|foetal|fetus|foetus|human embryos?\b|prenatal|gestation|post[- ]conception|\bpcw\b)",
    "inflamed": r"(?:colitis|crohn|inflammatory bowel|\bibd\b|ulcerative|coeliac|celiac|psoria|dermatitis|inflamed|"
                r"inflammation|infection|infected|sepsis|septic|helicobacter|wound)",
    "primary_culture": r"(?:primary (?:human )?(?:cells?|cultures?|fibroblasts?|keratinocytes?|epithelial|endothelial|"
                       r"hepatocytes?|myoblasts?|smooth muscle)|huvec|organoids?)",
    "immune": r"(?:pbmc|peripheral blood|whole blood|t[- ]cells?\b|b[- ]cells?\b|monocytes?|macrophages?|neutrophils?|"
              r"dendritic cells?|nk cells?)",
    "placenta": r"(?:placenta|trophoblast)",
}
lab = pd.DataFrame({k: txt.str.contains(v, regex=True) | stxt.str.contains(v, regex=True)
                    for k, v in KEYWORDS.items()})
lab["ccle"] = M.study.eq("SRP186687")
lab["cancer"] = txt.str.contains(CANCER, regex=True) | stxt.str.contains(CANCER, regex=True) | lab["ccle"]
lab["cell_line"] = (txt.str.contains(LINES, regex=True) | stxt.str.contains(LINES, regex=True)) & ~lab["cancer"]
lab["primary_noncancer"] = ~lab["cancer"] & ~lab["cell_line"]
for k in KEYWORDS:
    lab[k] = lab[k] & lab["primary_noncancer"]
GUT = r"colon|colonic|intestin|ileum|ileal|rectal|rectum|duoden|gut mucosa|bowel"
lab["inflamed_gut"] = lab["inflamed"] & (txt.str.contains(GUT, regex=True) | stxt.str.contains(GUT, regex=True))
CTX = ["ccle", "cancer", "cell_line", "primary_noncancer"] + list(KEYWORDS) + ["inflamed_gut"]
M = pd.concat([M[["rail_id", "study", "study_title", "sample_title"]], lab], axis=1)

SEED = 20261224


def boot_pooled(j, h, study, n=2000):
    """95% bootstrap interval of the pooled share sum(j) / sum(j + h), resampling studies (runs of a study move
    together); with a single study (CCLE), its runs are resampled."""
    if len(set(study)) > 1:
        g = pd.DataFrame({"j": j, "h": h, "s": study}).groupby("s")[["j", "h"]].sum()
        j, h = g.j.to_numpy(float), g.h.to_numpy(float)
    rng = np.random.default_rng(SEED)
    out = []
    for _ in range(n):
        i = rng.integers(0, len(j), len(j))
        a, b = j[i].sum(), h[i].sum()
        out.append(a / (a + b) if a + b else np.nan)
    return [float(v) for v in np.nanpercentile(out, [2.5, 97.5])]


power = pd.read_csv(RES / "power_summary.tsv", sep="\t")
TGT = {"RAC1_nj": ("RAC1", "e5e6", ["RAC1_e5_e6"], ["RAC1_e3_e3b", (6398678, 6400125)]),
       "SEPTIN9_nj": ("SEPTIN9", "e9e10", ["SEPTIN9_e9_e10"], [])}
num, cats, studies = {}, [], []
for target, (locus, hlab, hj, extra) in TGT.items():
    p = power[(power.target == target) & (power.host == hlab)].iloc[0]
    sT, R = float(p.s_T), int(p.R)
    w = wide("srav3h", locus, [target] + hj + extra, M.rail_id).reset_index()
    w["host"] = w[hj].mean(axis=1)
    d = M.merge(w, on="rail_id")
    d["wp"] = d.host >= R
    d["pos"] = d[target] >= MIN_READS
    d["share"] = d[target] / (d[target] + d.host).replace(0, np.nan)
    d["expected"] = p_detect(d.host.to_numpy(float), sT)
    keep = ["rail_id", "study", "sample_title", target, "host", "wp", "pos", "share"] + list(lab.columns) + \
        [c if isinstance(c, str) else f"{c[0]}-{c[1]}" for c in extra]
    d[keep].to_parquet(INTER / f"sra_{target}.parquet", index=False)
    for c in CTX:
        x = d[d[c]]
        row = dict(target=target, label=c, runs=len(x), studies=x.study.nunique(), n_wp=int(x.wp.sum()),
                   pos_wp=int((x.wp & x.pos).sum()), pos_any=int(x.pos.sum()),
                   pooled=float(x[target].sum() / (x[target].sum() + x.host.sum())))
        row["prev_wp"] = row["pos_wp"] / max(row["n_wp"], 1)
        row["expected"] = float(x.expected.sum())
        row["oe"] = row["pos_any"] / row["expected"]
        lo, hi = poisson_ci(row["pos_any"])
        row["oe_lo"], row["oe_hi"] = lo / row["expected"], hi / row["expected"]
        row["pooled_lo"], row["pooled_hi"] = boot_pooled(x[target].values, x.host.values, x.study.values)
        if target == "RAC1_nj":
            row["nj_per_3b"] = float(x[target].sum() / max(x["RAC1_e3_e3b"].sum(), 1))
            row["rac1b_index"] = float(x["RAC1_e3_e3b"].sum() / max(x.host.sum(), 1))
            dd = x["6398678-6400125"].sum()
            row["pairing"] = float(x[target].sum() / max(x[target].sum() + dd, 1))
        cats.append(row)
    for st, x in d.groupby("study"):
        if x.wp.sum() < 10 and x.expected.sum() < 10:
            continue
        xw = x[x.wp]
        r = dict(target=target, study=st, title=str(x.study_title.iloc[0])[:150], cancer=bool(x.cancer.mean() > 0.5),
                 ccle=bool(x.ccle.iloc[0]), runs=len(x), n_wp=len(xw), pos_wp=int(xw.pos.sum()),
                 prev_wp=float(xw.pos.mean()) if len(xw) else np.nan,
                 median_share_wp=float(xw.share.median()) if len(xw) else np.nan,
                 pos_any=int(x.pos.sum()), expected=float(x.expected.sum()),
                 oe=float(x.pos.sum() / x.expected.sum()),
                 cell_line=bool(x.cell_line.mean() > 0.5),
                 labels=",".join(k for k in KEYWORDS if x[k].mean() > 0.5))
        if target == "RAC1_nj":
            r["nj_per_3b"] = float(x[target].sum() / max(x["RAC1_e3_e3b"].sum(), 1))
            r["rac1b_index"] = float(x["RAC1_e3_e3b"].sum() / max(x.host.sum(), 1))
        studies.append(r)
    num[f"{target}_s_T"] = sT
    num[f"{target}_R"] = R
    if target == "RAC1_nj":
        c = d[d.ccle].copy()
        c["lineage"] = c.sample_title.str.split("_", n=1).str[1].fillna("NA")
        lin = []
        for ln, x in c.groupby("lineage"):
            lin.append(dict(lineage=ln, lines=len(x), n_wp=int(x.wp.sum()), pos_wp=int((x.wp & x.pos).sum()),
                            pos_any=int(x.pos.sum()),
                            pooled=float(x[target].sum() / (x[target].sum() + x.host.sum())),
                            rac1b_index=float(x["RAC1_e3_e3b"].sum() / max(x.host.sum(), 1)),
                            nj_per_3b=float(x[target].sum() / max(x["RAC1_e3_e3b"].sum(), 1))))
        pd.DataFrame(lin).sort_values("lineage").to_csv(RES / "ccle_by_lineage.tsv", sep="\t", index=False,
                                                         float_format="%.6g")
        num["ccle_lines"] = int(len(c))
        num["ccle_pos_any"] = int(c.pos.sum())
        num["ccle_n_wp"] = int(c.wp.sum())
        num["ccle_pos_wp"] = int((c.wp & c.pos).sum())
        num["ccle_median_share_pos"] = float(c.loc[c.pos & (c.host >= 20), "share"].median())
        heme = c.lineage.str.contains("HAEMATOPOIETIC|CENTRAL_NERVOUS", regex=True)
        solid = ~heme & (c.lineage != "FIBROBLAST")   # fibroblast lines are not tumour lines
        num["ccle_solid_nonCNS_lines"] = int(solid.sum())
        num["ccle_solid_nonCNS_pos"] = int(c.loc[solid, "pos"].sum())
        num["ccle_fibroblast_lines"] = int((c.lineage == "FIBROBLAST").sum())
        num["ccle_heme_CNS_lines"] = int(heme.sum())
        num["ccle_heme_CNS_pos"] = int(c.loc[heme, "pos"].sum())
        num["ccle_pooled_share"] = float(c[target].sum() / (c[target].sum() + c.host.sum()))
        num["ccle_nj_per_3b"] = float(c[target].sum() / c["RAC1_e3_e3b"].sum())
cat = pd.DataFrame(cats)
cat.to_csv(RES / "sra_categories.tsv", sep="\t", index=False, float_format="%.6g")
st = pd.DataFrame(studies).sort_values(["target", "cancer", "prev_wp", "study"], ascending=[True, True, False, True])
st.to_csv(RES / "sra_studies.tsv", sep="\t", index=False, float_format="%.6g")
write_json(RES / "numbers_sra.json", num)
print(cat.to_string())
for k, v in num.items():
    print(k, v)
