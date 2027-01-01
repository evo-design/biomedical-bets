"""Step 5: collect every number shown on the page into numbers.json (reads results/ only)."""
import numpy as np
import pandas as pd

from common import CALIBRATORS, HERE, RES, write_json

r = lambda x, d=3: float(round(float(x), d))  # noqa: E731

hpa = pd.read_csv(RES / "hpa_surface_ranking.tsv", sep="\t").set_index("gene")
emont = pd.read_csv(RES / "emont_surface_ranking.tsv", sep="\t").set_index("gene")
cl = pd.read_csv(RES / "hpa_acvr1c_clusters.tsv", sep="\t")
sens = pd.read_csv(RES / "hpa_sensitivity.tsv", sep="\t").set_index("variant")
ctrl = pd.read_csv(RES / "hpa_positive_controls.tsv", sep="\t").set_index("gene")
tg = pd.read_csv(RES / "targeting_markers.tsv", sep="\t").set_index("gene")
dep = pd.read_csv(RES / "emont_depots.tsv", sep="\t")
ps = pd.read_csv(RES / "emont_per_sample.tsv", sep="\t")
ct = pd.read_csv(RES / "emont_cell_types.tsv", sep="\t").set_index("cell_type")
named = pd.read_csv(RES / "emont_named_type_means.tsv", sep="\t").set_index("gene")
ms = pd.read_csv(RES / "hpa_ms_detection.tsv", sep="\t").set_index("gene")
dvp = pd.read_csv(RES / "hpa_dvp_detection.tsv", sep="\t").set_index("gene")
ihc = pd.read_csv(RES / "hpa_ihc_acvr1c.tsv", sep="\t")
surf = pd.read_csv(RES / "surface_genes.tsv", sep="\t").set_index("gene")
uni = pd.read_csv(RES / "surface_universe.tsv", sep="\t")


def auroc(score, is_pos):
    rk = pd.Series(score).rank().to_numpy()
    npos = int(is_pos.sum()); nneg = len(is_pos) - npos
    return float((rk[is_pos].sum() - npos * (npos + 1) / 2) / (npos * nneg))


N = {}
# ---------------------------------------------------------------- surface list
N["surface"] = {"n_genes": int(len(surf)), "n_uniprot_entries": int(len(uni)), "n_surfy": int(uni.surfy.sum()),
                "ecd_ALK7": int(surf.loc["ACVR1C", "ecd_len"]), "ecd_TRARG1": int(surf.loc["TRARG1", "ecd_len"])}

# ---------------------------------------------------------------- HPA body-wide
a = cl[cl.adipocyte]
o = cl[~cl.adipocyte]
top_by_type = o.groupby("cell_type").ncpm.max().sort_values(ascending=False)
T = hpa.loc["ACVR1C", "T"]
tissues = pd.read_csv(RES / "hpa_clusters.tsv", sep="\t").tissue.nunique()
H = {"n_surface": int(len(hpa)), "n_surface_rounded": int(round(len(hpa), -2)), "n_tissues": int(tissues), "n_S_pos": int((hpa.S > 0).sum()), "n_S_gt1": int((hpa.S > 1).sum()),
     "n_adipocyte_clusters": int(len(a)), "n_clusters": int(len(cl)),
     "adipocyte_cluster_min": r(a.ncpm.min(), 1), "adipocyte_cluster_max": r(a.ncpm.max(), 1),
     "ACVR1C": {"S": r(hpa.loc["ACVR1C", "S"]), "rank": int(hpa.loc["ACVR1C", "rank"]), "T": r(T, 1),
                "max_other": r(hpa.loc["ACVR1C", "max_other"], 1),
                "fold_over_top": r(T / hpa.loc["ACVR1C", "max_other"], 2)},
     "TRARG1": {"S": r(hpa.loc["TRARG1", "S"]), "rank": int(hpa.loc["TRARG1", "rank"]), "T": r(hpa.loc["TRARG1", "T"], 1),
                "max_other": r(hpa.loc["TRARG1", "max_other"], 1)},
     "third": {"gene": hpa.index[2], "S": r(hpa.S.iloc[2])},
     "ACVR1C_top_types": {k: {"ncpm": r(v, 1), "fold": r(T / v, 1)} for k, v in top_by_type.head(12).items()},
     "adrenal_medulla_reads": int(o[o.cell_type == "adrenal medulla cells"].sort_values("ncpm").reads.iloc[-1]),
     "calibrator_rank": {g: int(hpa.loc[g, "rank"]) for g in CALIBRATORS},
     "calibrator_S": {g: r(hpa.loc[g, "S"]) for g in CALIBRATORS},
     "PTPRC_rank": int(hpa.loc["PTPRC", "rank"]),
     "auroc": r(auroc(hpa.S.to_numpy(), hpa.index.isin(CALIBRATORS)))}
# genes with no reads in any cluster have a margin of exactly 0 and tie just below the genes with a positive margin
z0 = hpa[(hpa["T"] == 0) & (hpa.max_other == 0)]
H["zero_read_ties"] = {"n": int(len(z0)), "rank_min": int(z0["rank"].min()), "rank_max": int(z0["rank"].max())}
H["sensitivity"] = {v: {"S": r(sens.loc[v, "S_ACVR1C"]), "rank": int(sens.loc[v, "rank_ACVR1C"])} for v in sens.index}
H["sensitivity_all_rank2"] = bool((sens.rank_ACVR1C == 2).all())
H["n_sensitivity_variants"] = int(len(sens))
H["controls"] = {g: {"target": ctrl.loc[g, "target"], "S": r(ctrl.loc[g, "S"]), "rank": int(ctrl.loc[g, "rank"]),
                     "T": r(ctrl.loc[g, "T"], 1), "max_other": r(ctrl.loc[g, "max_other"], 1)} for g in ctrl.index}
H["controls_pass"] = int((ctrl.S > 0).sum())
H["n_controls"] = int(len(ctrl))
H["targeting"] = {g: {"protein": tg.loc[g, "protein"], "in_surface_list": bool(tg.loc[g, "in_surface_list"]),
                      "S": r(tg.loc[g, "hpa_S"]),
                      "rank": (int(tg.loc[g, "hpa_rank"]) if np.isfinite(tg.loc[g, "hpa_rank"]) else None)}
                  for g in tg.index}
N["hpa"] = H

# ---------------------------------------------------------------- Emont white adipose tissue
e = emont.loc["ACVR1C"]
comps = [t for t in ct.index if t != "adipocyte" and ct.loc[t, "nuclei"] >= 100]
E = {"n_surface": int(len(emont)), "n_nuclei": int(ct.nuclei.sum()), "n_types": int(len(ct)),
     "n_comparators": int(len(comps)), "adipocyte_nuclei": int(ct.loc["adipocyte", "nuclei"]),
     "ACVR1C": {"S": r(e.S), "rank": int(e["rank"]), "T": r(e["T"], 2), "max_other": r(e.max_other, 2),
                "max_type": e.max_label, "frac_T": r(e.frac_T, 3), "fold_over_top": r(e["T"] / e.max_other, 1)},
     "top_comparator_nuclei": int(ct.loc[e.max_label, "nuclei"]),
     "TRARG1": {"S": r(emont.loc["TRARG1", "S"]), "rank": int(emont.loc["TRARG1", "rank"]),
                "frac_T": r(emont.loc["TRARG1", "frac_T"], 3)},
     "second": {"gene": emont.index[1], "S": r(emont.S.iloc[1])},
     "calibrator_rank": {g: int(emont.loc[g, "rank"]) for g in CALIBRATORS},
     "auroc": r(auroc(emont.S.to_numpy(), emont.index.isin(CALIBRATORS))),
     "ACVR1C_type_means": {t: r(named.loc["ACVR1C", t], 2) for t in named.columns},
     "depot": {d.depot: {"S": r(d.S), "rank": int(d.rank), "adipocyte_nuclei": int(d.adipocyte_nuclei)}
               for d in dep[dep.gene == "ACVR1C"].itertuples()},
     "per_sample": {"n_samples": int(len(ps)), "n_donors": int(ps.donor.nunique()), "n_S_pos": int((ps.S > 0).sum()),
                    "median_rank": r(np.median(ps["rank"]), 1), "n_rank_le10": int((ps["rank"] <= 10).sum()),
                    "n_rank1": int((ps["rank"] == 1).sum()), "min_S": r(ps.S.min()), "median_S": r(ps.S.median()),
                    "max_rank": int(ps["rank"].max()),
                    # donors as listed in the deposited metadata; one donor ID carries several samples
                    "donor_max_samples": int(ps.donor.value_counts().max()),
                    "donor_median_S": r(ps.groupby("donor").S.median().median()),
                    "donor_min_S": r(ps.groupby("donor").S.median().min())}}
E["targeting"] = {g: {"S": r(tg.loc[g, "emont_S"]) if np.isfinite(tg.loc[g, "emont_S"]) else None,
                      "rank": int(tg.loc[g, "emont_rank"]) if np.isfinite(tg.loc[g, "emont_rank"]) else None}
                  for g in tg.index}
N["emont"] = E

# ---------------------------------------------------------------- protein
ad = ihc[ihc.adipocyte]
N["protein"] = {
    "ihc_reliability": sorted(ihc.Reliability.unique().tolist()),
    "ihc_adipocyte_levels": {t: lv for t, lv in zip(ad.Tissue, ad.Level)},
    "ihc_nonadipocyte_high": int(((~ihc.adipocyte) & (ihc.Level == "High")).sum()),
    # the 18 high rows are HPA tissue-cell-type entries; count the distinct tissues they come from
    "ihc_nonadipocyte_high_tissues": int(ihc.loc[(~ihc.adipocyte) & (ihc.Level == "High"), "Tissue"].nunique()),
    "ihc_nonadipocyte_medium": int(((~ihc.adipocyte) & (ihc.Level == "Medium")).sum()),
    "ms_n_tissues": int(ms.n_total.iloc[0]),
    "ms_detected": {g: int(ms.loc[g, "n_detected"]) for g in ms.index},
    "ms_type_I_undetected": int(((ms.group == "type I receptor") & (ms.n_detected == 0)).sum()),
    "n_type_I": int((ms.group == "type I receptor").sum()),
    "dvp_n_cell_types": int(dvp.n_total.iloc[0]),
    "dvp_detected": {g: int(dvp.loc[g, "n_detected"]) for g in dvp.index},
    "dvp_ACVR1C_in": dvp.loc["ACVR1C", "detected_in"],
}
br = pd.read_csv(RES / "hpa_type1_rna_breadth.tsv", sep="\t").set_index("gene")
N["protein"]["rna_frac_clusters_ge10"] = {g: r(br.loc[g, "frac_ge10"], 3) for g in br.index}
N["hpa"]["ASGR1_over_ACVR1C_level"] = r(ctrl.loc["ASGR1", "T"] / hpa.loc["ACVR1C", "T"], 2)
write_json(HERE / "numbers.json", N)
print("wrote numbers.json")
