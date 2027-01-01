"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/ackr3-mouse-brain-vessels/06_numbers.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


N = {}

# ---------------------------------------------------------------- microvessel proteome and LCM RNA
pr = rd("proteome_by_sheet.tsv")
pr = pr[pr.gene == "ACKR3"].set_index(["species", "group"])
N["proteome"] = {f"{s}_{g}": {"detected": int(pr.at[(s, g), "detected"]), "n": int(pr.at[(s, g), "n"]),
                              "median_ppm": r(pr.at[(s, g), "median_ppm"], 2)} for s, g in pr.index}
human_cultured_brain = [("human", g) for g in ("prBME", "hCMEC_D3", "HBMEC_cib")]
N["proteome"]["human_cultured_brain_ec"] = {"detected": int(sum(pr.at[k, "detected"] for k in human_cultured_brain)),
                                            "n": int(sum(pr.at[k, "n"] for k in human_cultured_brain))}
bg = rd("proteome_s5_background.tsv").iloc[0]
N["proteome"]["s5"] = {"det_human": int(bg.det_human), "det_mouse": int(bg.det_mouse), "det_monkey": int(bg.det_monkey),
                       "med_mouse_ppm": r(bg.med_mouse_ppm, 2), "n_mouse3_human0": int(bg.n_mouse3_human0),
                       "n_mouse3_human0_as_abundant": int(bg.n_mouse3_human0_as_abundant),
                       "pct_as_abundant": r(100 * bg.n_mouse3_human0_as_abundant / bg.n_mouse3_human0, 1)}
lcm = rd("lcm_tpm.tsv")
lcm = lcm[lcm.gene == "ACKR3"].set_index("species")
hb = [float(x) for x in lcm.at["human", "brain_tpm"].split(";")]
N["lcm"] = {"human_vessel_median": r(lcm.at["human", "vessel_median"], 2),
            "mouse_vessel_median": r(lcm.at["mouse", "vessel_median"], 2),
            "human_brain_median": r(lcm.at["human", "brain_median"], 2),
            "human_brain_min": r(min(hb), 2), "human_brain_max": r(max(hb), 2),
            "mouse_brain_median": r(lcm.at["mouse", "brain_median"], 2),
            "mouse_over_human_vessel": r(lcm.at["mouse", "vessel_median"] / lcm.at["human", "vessel_median"], 0)}
mp = rd("mouse_microvessel_proteome.tsv").set_index("gene")
N["mouse_proteome_pxd038483"] = {"ackr3_psm": int(mp.at["Ackr3", "n_psm"]), "cldn5_psm": int(mp.at["Cldn5", "n_psm"]),
                                 "pecam1_psm": int(mp.at["Pecam1", "n_psm"]), "pdgfrb_psm": int(mp.at["Pdgfrb", "n_psm"]),
                                 "genes_with_psm": int(mp.at["(genes with any PSM)", "n_psm"])}

# ---------------------------------------------------------------- sorted endothelial cells
s = rd("sorted_ec_summary.tsv")
s = s[s.gene == "ACKR3"].set_index("gate")
e = s.loc["EC"]
mv = rd("vanlandewijck_mouse_cpm.tsv")
mv = mv[mv.gene == "ACKR3"].set_index("gate")
N["sorted"] = {"control_median": r(e.control_median, 2), "control_min": r(e.control_min, 2),
               "control_max": r(e.control_max, 2), "n_control": int(e.n_control),
               "control_detected": int(e.control_detected), "control_pct_cells": r(e.control_median_pct_cells, 1),
               "gbm_median": r(e.gbm_median, 2), "n_gbm": int(e.n_gbm), "gbm_pairs": int(e.gbm_gt_control_pairs),
               "n_pairs": int(e.n_pairs), "gbm_over_control": r(e.gbm_over_control, 0),
               "alt_control_median": r(s.at["ECalt", "control_median"], 2), "alt_gbm_median": r(s.at["ECalt", "gbm_median"], 2),
               "alt_gbm_pairs": int(s.at["ECalt", "gbm_gt_control_pairs"]),
               "mouse_ec": r(mv.at["EC", "cpm"], 2), "mouse_ec_alt": r(mv.at["ECalt", "cpm"], 2),
               "mouse_ec_n": int(mv.at["EC", "n_cells"]), "mouse_ec_pct": r(mv.at["EC", "pct_cells"], 1),
               "mouse_pericyte": r(mv.at["pericyte", "cpm"], 1), "mouse_pericyte_n": int(mv.at["pericyte", "n_cells"]),
               "mouse_smc": r(mv.at["SMC", "cpm"], 0), "mouse_smc_n": int(mv.at["SMC", "n_cells"]),
               "mouse_over_human": r(e.mouse_over_human, 0)}
lc = rd("walchli_library_cells.tsv")
N["sorted"]["n_control_libraries"] = int((lc.tissue == "control").sum())
N["sorted"]["n_gbm_libraries"] = int((lc.tissue == "GBM").sum())
sb = rd("sorted_ec_background.tsv").set_index("gene").loc["ACKR3"]
N["sorted"]["background"] = {"log2": r(sb.log2_ratio, 2), "n_as_extreme": int(sb.n_as_extreme),
                             "n_expressed": int(sb.n_expressed), "pct": r(100 * sb.frac_as_extreme, 1)}

# ---------------------------------------------------------------- independent atlases
ap = rd("atlas_pooled.tsv")
ap = ap[ap.gene == "ACKR3"].set_index(["dataset", "cls"])
N["atlas"] = {}
for (ds, c) in ap.index:
    if c in ("EC", "pericyte", "SMC"):
        N["atlas"][f"{ds}_{c}"] = {"cpm": r(ap.at[(ds, c), "cpm"], 2), "pct_cells": r(ap.at[(ds, c), "pct_cells"], 1),
                                   "n_cells": int(ap.at[(ds, c), "n_cells"]), "n_donors": int(ap.at[(ds, c), "n_donors"])}
C = rd("atlas_contrasts.tsv")
C["raw_fold"] = C.mouse / C.human
N["contrast"] = {}
for row in C.itertuples():
    N["contrast"][f"{row.human_dataset}_vs_{row.mouse_dataset}_{row.cls}"] = {
        "raw_fold": r(row.raw_fold, 1), "log2": r(row.log2_ratio, 2), "n_as_extreme": int(row.n_as_extreme),
        "n_expressed": int(row.n_expressed), "pct": r(100 * row.frac_as_extreme, 1)}
human = C[C.human_dataset != "M1_marmoset"]
for c in ("EC", "pericyte", "SMC"):
    h = human[human.cls == c]
    N["contrast"][f"range_{c}"] = {"fold_min": r(h.raw_fold.min(), 1), "fold_max": r(h.raw_fold.max(), 1),
                                   "fold_min_int": r(h.raw_fold.min(), 0), "fold_max_int": r(h.raw_fold.max(), 0),
                                   "log2_min": r(h.log2_ratio.min(), 1), "log2_max": r(h.log2_ratio.max(), 1),
                                   "pct_min": r(100 * h.frac_as_extreme.min(), 1), "pct_max": r(100 * h.frac_as_extreme.max(), 1),
                                   "n_pairs": int(len(h)), "n_4fold": int((h.raw_fold >= 4).sum())}
# endothelial pairs without the motor cortex human dataset (its donors are also in HBCA, and its endothelial
# cluster carries mural-cell RNA)
h = human[(human.cls == "EC") & (human.human_dataset != "M1_human")]
N["contrast"]["range_EC_without_M1_human"] = {"fold_min": r(h.raw_fold.min(), 1), "fold_max": r(h.raw_fold.max(), 1),
                                              "pct_min": r(100 * h.frac_as_extreme.min(), 1),
                                              "pct_max": r(100 * h.frac_as_extreme.max(), 1), "n_pairs": int(len(h))}
apm = rd("atlas_pooled.tsv")
apm = apm[(apm.cls == "EC") & (apm.species == "human") & (apm.gene == "ACTA2")].set_index("dataset")
N["atlas_ec_acta2_cpm"] = {ds: r(v, 1) for ds, v in apm.cpm.items()}
st = rd("atlas_donor_stages.tsv")
m1d = set(st[(st.dataset == "M1_human") & (st.cls == "EC")].donor_id)
N["m1_human_ec_donors_in_hbca"] = len(m1d & set(st[st.dataset == "HBCA"].donor_id))
# percent of cells with a transcript: human EC and pericytes against mouse (pooled, by dataset)
pct = {c: {"human_min": r(min(ap.at[(d, c), "pct_cells"] for d in ("HBCA", "DLPFC", "M1_human") if (d, c) in ap.index), 1),
           "human_max": r(max(ap.at[(d, c), "pct_cells"] for d in ("HBCA", "DLPFC", "M1_human") if (d, c) in ap.index), 1),
           "mouse_min": r(min(ap.at[(d, c), "pct_cells"] for d in ("M1_mouse", "TMS")), 1),
           "mouse_max": r(max(ap.at[(d, c), "pct_cells"] for d in ("M1_mouse", "TMS")), 1)} for c in ("EC", "pericyte")}
N["pct_cells"] = pct
# donor-level pericytes: every mouse donor against every primate donor (donors with at least 10 cells)
dd = rd("atlas_donor_ackr3.tsv")
pe = dd[dd.cls == "pericyte"]
prim = pe[pe.species != "mouse"]
mou = pe[pe.species == "mouse"]
N["donor_pericyte"] = {"n_primate_donors": int(len(prim)), "n_human_donors": int((pe.species == "human").sum()),
                       "n_mouse_donors": int(len(mou)), "primate_max": r(prim.cpm.max(), 1),
                       "mouse_min": r(mou.cpm.min(), 1), "all_mouse_above_all_primate": bool(mou.cpm.min() > prim.cpm.max())}
# development stages of the Tabula Muris Senis pericyte donors (all donors, and those with at least 10 cells)
stg = rd("atlas_donor_stages.tsv")
tp = stg[(stg.dataset == "TMS") & (stg.cls == "pericyte")]
N["tms_pericyte_stages"] = {"all_donors": {k: int(v) for k, v in tp.development_stage.value_counts().items()},
                            "donors_10_cells": {k: int(v) for k, v in tp[tp.n_cells >= 10].development_stage.value_counts().items()},
                            "n_donors": int(len(tp)), "n_cells": int(tp.n_cells.sum())}
months = tp.development_stage.str.extract(r"^(\d+)-month-old stage")[0]
if months.isna().any():
    raise SystemExit(f"unparsed TMS stage labels: {sorted(set(tp.development_stage[months.isna()]))}")
months = months.astype(int)
N["tms_pericyte_stages"].update({"young_months": int(months.min()), "n_young": int((months == months.min()).sum()),
                                 "aged_min_months": int(months[months > months.min()].min()),
                                 "n_aged": int((months > months.min()).sum())})
# ages of the human pericyte donors per dataset (CELLxGENE development_stage labels; "90 year-old and over" -> 90)
hp = stg[(stg.cls == "pericyte") & (stg.species == "human")].copy()
hp["years"] = hp.development_stage.str.extract(r"^(\d+)[- ]year-old")[0]
if hp.years.isna().any():
    raise SystemExit(f"unparsed human stage labels: {sorted(set(hp.development_stage[hp.years.isna()]))}")
hp["years"] = hp.years.astype(int)
N["human_pericyte_donor_ages"] = {ds: {"min_years": int(g.years.min()), "max_years": int(g.years.max()),
                                       "max_is_90_or_over": bool(g.development_stage.str.startswith("90 year-old and over").any()),
                                       "n_donors": int(len(g))}
                                  for ds, g in hp.groupby("dataset")}
ecd = dd[dd.cls == "EC"]
N["donor_ec"] = {"human_max": r(ecd[ecd.species == "human"].cpm.max(), 1), "mouse_min": r(ecd[ecd.species == "mouse"].cpm.min(), 1),
                 "m1_human_donors": [r(x, 1) for x in sorted(ecd[ecd.dataset == "M1_human"].cpm)]}

# ---------------------------------------------------------------- multiple sclerosis white matter
ms = rd("ms_ec_summary.tsv").iloc[0]
N["ms"] = {"n_ms_donors": int(ms.n_ms_donors), "n_control_donors": int(ms.n_control_donors),
           "n_ms_nuclei": int(ms.n_ms_nuclei), "n_control_nuclei": int(ms.n_control_nuclei),
           "ms_pooled": r(ms.ms_pooled_cpm, 1), "control_pooled": r(ms.control_pooled_cpm, 1),
           "ms_donor_median": r(ms.ms_donor_median, 1), "control_donor_median": r(ms.control_donor_median, 1),
           "p": r(ms.mannwhitney_p, 2)}
ml = rd("ms_ec_by_lesion.tsv").set_index("lesion")
N["ms"]["lesion"] = {k: {"cpm": r(ml.at[k, "cpm"], 1), "n_nuclei": int(ml.at[k, "n_nuclei"]),
                         "n_donors": int(ml.at[k, "n_donors"]), "ackr3_counts": int(ml.at[k, "ackr3_counts"])}
                     for k in ml.index}
# ACKR3 counts behind the donor comparison, and control donors with fewer than 10 endothelial nuclei
md = rd("ms_ec_by_donor.tsv")
N["ms"]["ms_ackr3_counts"] = int(md[md.disease == "multiple sclerosis"].ackr3_counts.sum())
N["ms"]["control_ackr3_counts"] = int(md[md.disease == "normal"].ackr3_counts.sum())
small = md[(md.disease == "normal") & (md.n_nuclei < 10)].n_nuclei.sort_values()
N["ms"]["control_donors_under_10_nuclei"] = int(len(small))
N["ms"]["control_donors_under_10_nuclei_counts"] = [int(x) for x in small]

with open(HERE / "numbers.json", "w") as fh:
    json.dump(N, fh, indent=1, sort_keys=True)
    fh.write("\n")
print(json.dumps(N, indent=1, sort_keys=True))
