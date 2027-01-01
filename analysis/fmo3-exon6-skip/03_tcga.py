#!/usr/bin/env python3
"""TCGA (recount3 junctions via Snaptron): FMO3 exon 6 skip fraction in lung and liver, normal tissue adjacent to tumors
(Solid Tissue Normal) and primary tumors. Lung = LUAD + LUSC; liver = LIHC. Samples with at least 5 local reads.
Outputs: results/tcga_samples.tsv, tcga_summary.tsv.
"""
from scipy.stats import mannwhitneyu
from common import *

cols = ["rail_id", "gdc_cases.project.project_id", "gdc_cases.samples.sample_type", "gdc_cases.case_id"]
t = pd.read_csv(SNAP / "tcgav2_samples.tsv", sep="\t", usecols=cols, low_memory=False)
t = t.rename(columns=dict(zip(cols, ["rail_id", "project", "sample_type", "case_id"])))
t = t[t.project.isin(["TCGA-LUAD", "TCGA-LUSC", "TCGA-LIHC"]) &
      t.sample_type.isin(["Solid Tissue Normal", "Primary Tumor"])].copy()
t["organ"] = np.where(t.project == "TCGA-LIHC", "liver", "lung")
t["kind"] = np.where(t.sample_type == "Solid Tissue Normal", "normal", "tumor")
t = t.join(junction_table("tcgav2"), on="rail_id")
t[list(J)] = t[list(J)].fillna(0.0)
t = add_skip(t).sort_values("rail_id").reset_index(drop=True)
t[["rail_id", "project", "kind", "organ", "skip", "inc5", "inc7", "local", "frac"]].to_csv(
    RES / "tcga_samples.tsv", sep="\t", index=False, float_format="%.6g")
rows = []
for kind in ["normal", "tumor"]:
    sub = t[(t.kind == kind) & (t.local >= MIN_LOCAL)]
    lu, li = sub[sub.organ == "lung"], sub[sub.organ == "liver"]
    p = mannwhitneyu(lu.frac, li.frac, alternative="two-sided").pvalue
    for org, g in [("lung", lu), ("liver", li)]:
        rows.append(dict(kind=kind, organ=org, n_all=int(((t.kind == kind) & (t.organ == org)).sum()), n_inf=len(g),
                         median=g.frac.median(), q25=g.frac.quantile(0.25), q75=g.frac.quantile(0.75),
                         pooled=g.skip.sum() / g.local.sum(), skip_sum=int(g.skip.sum()), local_sum=int(g.local.sum()),
                         mw_p_lung_vs_liver=p))
out = pd.DataFrame(rows)
out.to_csv(RES / "tcga_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(out.to_string(index=False))
