"""Collect every number quoted on the web page into numbers.json (reads results/ only)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def f(x):
    """Plain Python number for JSON."""
    x = x.item() if hasattr(x, "item") else x
    return int(x) if isinstance(x, (int, np.integer)) else float(x)


# ------------------------------------------------------------------ Wu atlas: cell-type totals
ct = pd.read_csv(RES / "wu_celltype_totals.tsv", sep="\t", index_col=0)
caf, ce = ct.loc["CAFs"], ct.loc["Cancer Epithelial"]
atlas = {
    "n_cells": f(ct.n_cells.sum()), "n_cell_types": f(len(ct)),
    "counts": {t: {g: f(ct.loc[t, g]) for g in ["CCN1", "CCN2", "ANKRD1", "AMOTL2", "ITGA3"]} for t in ct.index},
    "n_cells_by_type": {t: f(ct.loc[t, "n_cells"]) for t in ct.index},
    "share_total_umi": {t: f(ct.loc[t, "share_total"]) for t in ct.index},
    "share_cells": {t: f(ct.loc[t, "share_cells"]) for t in ct.index},
    "share": {g: {t: f(ct.loc[t, f"share_{g}"]) for t in ct.index}
              for g in ["CCN1", "CCN2", "ANKRD1", "AMOTL2", "ITGA3", "ERBB2", "COL1A1"]},
    "cpm": {g: {t: f(ct.loc[t, f"cpm_{g}"]) for t in ct.index} for g in ["CCN1", "CCN2", "AMOTL2", "ITGA3"]},
    "ankrd1_total": f(ct.ANKRD1.sum()),
    "ccn1_total": f(ct.CCN1.sum()), "ccn2_total": f(ct.CCN2.sum()),
    # expression per unit of captured RNA, fibroblasts relative to cancer cells
    "fold_cpm_caf_vs_cancer_CCN2": f(caf.cpm_CCN2 / ce.cpm_CCN2),
    "fold_cpm_caf_vs_cancer_CCN1": f(caf.cpm_CCN1 / ce.cpm_CCN1),
    "fold_counts_caf_vs_cancer_CCN2": f(caf.CCN2 / ce.CCN2),
}

# ------------------------------------------------------------------ Wu atlas: matched comparison
cor = pd.read_csv(RES / "wu_correlations.tsv", sep="\t").set_index("score")
matched = {}
for s, r in cor.iterrows():
    matched[s] = {k: f(r[k]) for k in ["n", "rho_bulk_malignant", "p_bulk_malignant", "rho_bulk_nonmalignant",
                                       "p_bulk_nonmalignant", "diff", "boot_lo", "boot_hi", "boot_valid",
                                       "rho_malignant_nonmalignant"]}
pb = pd.read_csv(RES / "wu_pseudobulk.tsv", sep="\t")
tum = pd.read_csv(RES / "wu_tumour_scores.tsv", sep="\t", index_col=0)
extra = pd.read_csv(RES / "wu_extra.tsv", sep="\t", index_col=0)["value"]
sh = pd.read_csv(RES / "wu_split_half.tsv", sep="\t").set_index("compartment")
nm = pb[pb.compartment == "malignant"].set_index("patient").n_cells
nr = pb[pb.compartment == "nonmalignant"].set_index("patient").n_cells
eligible = sorted(set(nm[nm >= 30].index) & set(nr[nr >= 30].index))
cohort = {
    "n_tumours_atlas": f(pb.patient.nunique()),
    "n_tumours_eligible": len(eligible),
    "n_tumours_matched": f(len(tum)),
    "n_cells_matched": f(pb[pb.patient.isin(tum.index)].n_cells.sum()),
    "subtypes_matched": {k: f(v) for k, v in tum.subtype.value_counts().sort_index().items()},
    "min_malignant_cells_matched": f(tum.n_malignant.min()),
    "min_nonmalignant_cells_matched": f(tum.n_nonmalignant.min()),
    "rho_bulk_four_caf_fraction": f(extra["rho_bulk_four_caf_fraction"]),
    "p_bulk_four_caf_fraction": f(extra["p_bulk_four_caf_fraction"]),
    "rho_bulk_four_cancer_fraction": f(extra["rho_bulk_four_cancer_fraction"]),
    "split_half": {c: {k: f(sh.loc[c, k]) for k in ["median_rho", "q025", "q975", "repeats", "n_tumours"]}
                   for c in sh.index},
    # per-tumour shares of captured counts that come from cancer cells
    "median_share_total_umi_cancer": f(tum.share_total_umi_cancer_epithelial.median()),
    "median_share_four_umi_cancer": f(tum.share_four_umi_cancer_epithelial.median()),
    "median_share_four_umi_caf": f(tum.share_four_umi_caf.median()),
    "median_share_ccn2_caf": f(tum.share_ccn2_caf.median()),
    "median_share_ccn2_cancer": f(tum.share_ccn2_cancer_epithelial.median()),
    "n_tumours_four_share_below_total_share": f((tum.share_four_umi_cancer_epithelial
                                                 < tum.share_total_umi_cancer_epithelial).sum()),
    "median_frac_cells_caf": f(tum.frac_cells_caf.median()),
}
# where the tumours with the highest cancer-cell scores fall in the bulk ranking (1 = highest bulk score)
top = tum.sort_values("malignant_four", ascending=False).index[:2]
bulk_rank = tum.bulk_four.rank(ascending=False)
cohort["bulk_rank_of_top2_malignant"] = [f(bulk_rank[p]) for p in top]
cohort["top2_malignant_subtypes"] = [str(tum.loc[p, "subtype"]) for p in top]
cohort["top2_malignant_share_ccn2_cancer"] = [f(tum.loc[p, "share_ccn2_cancer_epithelial"]) for p in top]
cohort["top2_malignant_frac_cells_caf"] = [f(tum.loc[p, "frac_cells_caf"]) for p in top]
leave = {k: matched[k] for k in matched if k.startswith("without_")}
cohort["leave_one_out_diff_min_excl_CCN2"] = f(min(v["diff"] for k, v in leave.items() if k != "without_CCN2"))
cohort["leave_one_out_diff_max_excl_CCN2"] = f(max(v["diff"] for k, v in leave.items() if k != "without_CCN2"))
cohort["leave_one_out_lo_min_excl_CCN2"] = f(min(v["boot_lo"] for k, v in leave.items() if k != "without_CCN2"))

# ------------------------------------------------------------------ TCGA
by = pd.read_csv(RES / "tcga_purity_by_type.tsv", sep="\t").set_index("cancer_type")
meso = pd.read_csv(RES / "tcga_meso_test.tsv", sep="\t").set_index("quantity")["value"]
brca = pd.read_csv(RES / "tcga_brca_samples.tsv", sep="\t", index_col=0)
tcga = {
    "n_types": f(len(by)),
    "n_types_negative": f((by.rho_four < 0).sum()),
    "n_tumours_types": int(by.n.sum()),
    "positive_types": {t: f(by.loc[t, "rho_four"]) for t in by.index[by.rho_four > 0]},
    "by_type": {t: {"n": int(r.n), "rho_four": f(r.rho_four), "rho_COL1A1": f(r.rho_COL1A1), "rho_stroma": f(r.rho_stroma),
                    "rho_ITGA3": f(r.rho_ITGA3), "rho_EPCAM": f(r.rho_EPCAM), "rho_no_ccn": f(r.rho_no_ccn),
                    "rho_CCN1": f(r.rho_CCN1), "rho_CCN2": f(r.rho_CCN2), "rho_ANKRD1": f(r.rho_ANKRD1),
                    "rho_AMOTL2": f(r.rho_AMOTL2), "rho_four_vs_stroma": f(r.rho_four_vs_stroma)}
                for t, r in by.iterrows()},
    "median_rho_four": f(by.rho_four.median()),
    "n_types_four_below_COL1A1": f((by.rho_four < by.rho_COL1A1).sum()),
    "brca_n": f(len(brca)),
    "meso": {k: (int(v) if k.startswith("n_") else f(v)) for k, v in meso.items()},
}

# ------------------------------------------------------------------ FELINE baseline biopsies (no bulk RNA)
fs = pd.read_csv(RES / "feline_summary.tsv", sep="\t").set_index("quantity")["value"]
fp = pd.read_csv(RES / "feline_day0_patients.tsv", sep="\t", index_col=0)
feline = {k: (int(v) if k.startswith("n_") else f(v)) for k, v in fs.items()}
feline["share_ccn2_noncancer"] = f(1 - fs["share_ccn2_cancer"])
feline["share_total_noncancer"] = f(1 - fs["share_total_cancer"])
feline["min_nuclei_cancer"] = f(fp.n_cancer.min())
feline["min_nuclei_other"] = f(fp.n_other.min())
feline["n_nuclei"] = f(fp.n_cancer.sum() + fp.n_other.sum())

out = {"atlas": atlas, "matched": matched, "cohort": cohort, "tcga": tcga, "feline": feline}
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({"four": matched["four"], "cohort": {k: v for k, v in cohort.items() if not isinstance(v, dict)},
                  "tcga_brca": tcga["by_type"]["BRCA"], "meso": tcga["meso"]}, indent=1))
