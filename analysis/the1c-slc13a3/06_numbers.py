#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (rounded in code) from the results/ tables."""
import json

import numpy as np
import pandas as pd

from common import RES, HERE

R = lambda name: pd.read_csv(RES / name, sep="\t")


def num(x, nd=None):
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    x = float(x)
    if nd is None:
        return int(round(x)) if float(x).is_integer() else x
    return round(x, nd)


out = {}

# ---------------- TCGA
g = R("tcga_groups.tsv").set_index(["level", "name"])
T = {}
for key, name in [("primary", "SKCM_primary"), ("metastatic", "SKCM_metastatic"), ("other_tumour", "other_tumour"),
                  ("normal", "normal")]:
    r = g.loc[("group", name)]
    T[key] = dict(n=num(r.n), cases=num(r.n_cases), positive=num(r.n_pos), detected=num(r.n_det),
                  any_read=num(r.n_any), pct_positive=num(100 * r.frac_pos, 1), pct_detected=num(100 * r.frac_det, 1),
                  frac_positive=num(r.frac_pos, 3), max_reads=num(r.max_reads))
    if r.n_pos > 0:
        T[key].update(median_reads_positive=num(r.med_reads_pos, 1), median_share_positive=num(r.med_share_pos, 2))
mel = g.loc[("total", "SKCM_tumour")]
tum = g.loc[("total", "all_tumour")]
T["melanoma"] = dict(n=num(mel.n), positive=num(mel.n_pos), detected=num(mel.n_det), pct_positive=num(100 * mel.frac_pos, 1),
                     median_share_positive=num(mel.med_share_pos, 2), median_share_positive_pct=num(100 * mel.med_share_pos))
T["melanoma"]["pct_positive_about"] = num(round(100 * mel.frac_pos, -1))   # "about 30%" in the title and card
T["all_tumour"] = dict(n=num(tum.n), cases=num(tum.n_cases), positive=num(tum.n_pos))
uvm = g.loc[("tumour_project", "UVM")]   # uveal melanoma (one of the 32 other tumor types)
T["uvm"] = dict(n=num(uvm.n), positive=num(uvm.n_pos), detected=num(uvm.n_det))
proj = g.loc["tumour_project"]
T["n_tumour_types"] = num(len(proj))
T["n_other_tumour_types"] = num(len(proj) - 1)
T["projects_with_positive"] = sorted(proj.index[proj.n_pos > 0].tolist())
s = R("tcga_samples.tsv")
skm = s[s.group.isin(["SKCM_primary", "SKCM_metastatic"]) & s.positive]
T["positive_share_ge_half"] = num((skm.share >= 0.5).sum())
T["positive_share_ge_half_pct"] = num(100 * (skm.share >= 0.5).mean(), 1)
T["melanoma_pooled_share_pct"] = num(100 * s[s.group.isin(["SKCM_primary", "SKCM_metastatic"])].reads.sum()
                                     / s[s.group.isin(["SKCM_primary", "SKCM_metastatic"])].acceptor_total.sum(), 1)
T["positive_pooled_share_pct"] = num(100 * skm.reads.sum() / skm.acceptor_total.sum(), 1)
mq = R("tcga_mlana_quartiles.tsv")
T["mlana_quartiles"] = [dict(q=num(r.MLANA_quartile), n=num(r.n), positive=num(r.n_pos), pct=num(100 * r.frac_pos, 1),
                             ci=[num(100 * r.lo, 1), num(100 * r.hi, 1)], MLANA_median=num(r.MLANA_median))
                        for r in mq.itertuples()]
up = mq[mq.MLANA_quartile > 1]
T["mlana_upper3_pct_range"] = [num(100 * up.frac_pos.min(), 1), num(100 * up.frac_pos.max(), 1)]
T["mlana_upper3_fold_range"] = num(up.MLANA_median.max() / up.MLANA_median.min(), 1)
T["mlana_q1_pct"] = num(100 * mq.frac_pos.iloc[0], 1)
out["tcga"] = T

# ---------------- GTEx
bt = R("gtex_by_tissue.tsv")
top = bt.sort_values(["frac_det", "SMTSD"], ascending=[False, True]).iloc[0]
skin = bt[bt.SMTSD.str.startswith("Skin")]
kid = bt[bt.SMTSD == "Kidney - Cortex"].iloc[0]
out["gtex"] = dict(
    n=num(bt.n.sum()), tissues=num(len(bt)), any_read=num(bt.n_any.sum()), detected=num(bt.n_det.sum()),
    positive=num(bt.n_pos.sum()), max_tissue=top.SMTSD, max_tissue_frac_det=num(top.frac_det, 4),
    max_tissue_pct_det=num(100 * top.frac_det, 2), max_tissue_det=num(top.n_det), max_tissue_n=num(top.n),
    max_reads=num(bt.max_reads.max()),
    skin_n=num(skin.n.sum()), skin_detected=num(skin.n_det.sum()), skin_positive=num(skin.n_pos.sum()), skin_any=num(skin.n_any.sum()),
    skin_reads=num(skin.reads.sum()),
    kidney_cortex_n=num(kid.n), kidney_cortex_exon11_reads=num(kid.acceptor_reads), kidney_cortex_reads=num(kid.reads),
    tissues_with_detection=num((bt.n_det > 0).sum()))
ex = R("gtex_exclusions.tsv").iloc[0]
out["gtex"].update(all_samples=num(ex.all_samples), k562_excluded=num(ex.k562), unlabelled_excluded=num(ex.unlabelled))

# ---------------- skin test
t2 = R("skin_scaled_test.tsv").set_index("reference")
out["skin_test"] = {ref: dict(ratio=num(r.ratio, 5), ratio_per_1000=num(1000 * r.ratio, 1),
                              expected=num(r.expected, 1), expected_int=num(round(r.expected)), observed=num(r.observed),
                              obs_over_exp=num(r.obs_over_exp, 4), skin_samples=num(r.skin_samples),
                              skin_reference_reads=num(r.skin_reference_reads),
                              melanoma_samples=num(r.melanoma_samples), junction=r.junction)
                    for ref, r in t2.iterrows()}

# ---------------- SRA
lt = R("sra_lineage_test.tsv").set_index("set")
S = {}
for k, r in lt.iterrows():
    S[k] = dict(n=num(r.n), studies=num(r.studies), detected=num(r.detected), positive=num(r.positive),
                pct_detected=num(100 * r.frac_det, 1), pct_positive=num(100 * r.frac_pos, 1),
                det_ci=[num(100 * r.det_lo, 1), num(100 * r.det_hi, 1)], pos_ci=[num(100 * r.pos_lo, 1), num(100 * r.pos_hi, 1)],
                det_ci_study=[num(100 * r.det_lo_study, 1), num(100 * r.det_hi_study, 1)],
                pos_ci_study=[num(100 * r.pos_lo_study, 1), num(100 * r.pos_hi_study, 1)],
                studies_with_detection=num(r.studies_with_detection),
                studies_with_positive=num(r.studies_with_positive), max_reads=num(r.max_reads),
                largest_study=r.largest_study, largest_study_runs=num(r.largest_study_runs),
                n_uveal=num(r.n_uveal), uveal_detected=num(r.uveal_detected), uveal_positive=num(r.uveal_positive))
mi, me = lt.loc["melanocyte_informative"], lt.loc["melanoma_informative"]
S["fold_detected"] = num(me.frac_det / mi.frac_det, 1)
S["fold_positive"] = num(me.frac_pos / mi.frac_pos, 1)
stt = R("sra_lineage_study_test.tsv").set_index("outcome")
S["study_test"] = {k: dict(melanocyte_studies=num(r.melanocyte_studies), melanocyte_with=num(r.melanocyte_with),
                           melanoma_studies=num(r.melanoma_studies), melanoma_with=num(r.melanoma_with),
                           fisher_p=float(f"{r.fisher_p:.2g}"))
                   for k, r in stt.iterrows()}
nm = R("sra_named.tsv").set_index("set")
S["named"] = {k: {c: (num(v, 2) if c == "share_at_max" else num(v)) for c, v in r.items()
                  if c != "note" and pd.notna(v)} | ({"note": r.note} if "note" in r and pd.notna(r.note) else {})
              for k, r in nm.iterrows()}
rr = R("sra_runs_with_reads.tsv")
S["runs_any"] = num(len(rr))
S["runs_ge5"] = num((rr.reads >= 5).sum())
S["runs_ge5_melanoma_labelled"] = num(rr[rr.reads >= 5].is_melanoma.sum())
for k in ["ENCODE_melanocyte_SRR3192554", "ENCODE_melanocyte_SRR3192555", "ENCODE_melanocyte_SRR3192558",
          "ENCODE_melanocyte_SRR3192559"]:
    S["named"][k]["donor_age_years"] = num(S["named"][k]["note"].split()[0])
sc = R("sra_counts.tsv").iloc[0]
S["metadata_rows"] = num(sc.metadata_rows)
dr = R("sra_duplicate_runs.tsv")
if int(sc.duplicate_runs_removed) != len(dr):
    raise RuntimeError("sra_counts.tsv and sra_duplicate_runs.tsv disagree on the duplicate count")
S["duplicates_removed"] = dict(
    all=num(len(dr)), melanocyte=num(int(dr.is_melanocyte.sum())),
    melanocyte_informative=num(int((dr.is_melanocyte & dr.informative).sum())),
    melanoma=num(int(dr.is_melanoma.sum())), melanoma_informative=num(int((dr.is_melanoma & dr.informative).sum())),
    myeloid=num(int(dr.is_myeloid.sum())))
out["sra"] = S

cc = R("ccle_lines.tsv")
c5 = cc[cc.reads >= 5].sort_values("reads", ascending=False)
out["ccle"] = dict(runs=num(len(cc)), lines=num(cc.cell_line.nunique()),
                   melanoma_lines=num(cc[cc.melanoma_line].cell_line.nunique()),
                   lines_ge5=num(c5.cell_line.nunique()), melanoma_lines_ge5=num(c5[c5.melanoma_line].cell_line.nunique()),
                   melanoma_lines_detected=num(cc[cc.melanoma_line & (cc.reads >= 2)].cell_line.nunique()),
                   top=[dict(line=r.cell_line, reads=num(r.reads), share=num(r.share, 2), melanoma=bool(r.melanoma_line))
                        for r in c5.itertuples()])

# ---------------- protein and Shah
p = R("protein.tsv").iloc[0]
out["protein"] = {k: (num(v) if isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool) else
                      (bool(v) if isinstance(v, (bool, np.bool_)) else v)) for k, v in p.items()}
sh = R("shah_rows.tsv")
row = sh[sh["Subfam"] == "THE1C"].iloc[0]
sheets = R("shah_sheets.tsv").set_index("sheet").data_rows
out["shah"] = dict(transcript=row["Transcript ID"], skcm_tumour=num(row.SKCM_tumor), tumour_total=num(row["Tumor Total"]),
                   other_tumour=num(row["Tumor Total"] - row.SKCM_tumor), normal_total=num(row["Normal Total"]),
                   gtex_total=num(row["GTEx Total"]), in_table2=bool(row.in_S2), table1_rows=num(sheets["S1"]),
                   table2_rows=num(sheets["S2"]), slc13a3_rows_table1=num(len(sh)),
                   slc13a3_rows_table2=num(sh.in_S2.sum()))

with open(HERE / "numbers.json", "w") as f:
    json.dump(out, f, indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True)[:6000])
