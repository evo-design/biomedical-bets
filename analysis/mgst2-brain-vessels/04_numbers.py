"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/mgst2-brain-vessels/04_numbers.py
"""
import json

import numpy as np
import pandas as pd

from common import AN, GENE, RES


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


N = {}

# ---- microvessel proteome (ppm of sample intensity) ----
p = rd("proteome_genes.tsv")


def prot(species, gene, group):
    row = p[(p.species == species) & (p.gene == gene) & (p.group == group)].iloc[0]
    vals = [float(v) for v in str(row.values_ppm).split(";")]
    # median of the per-sample values (written to 2 decimals from full precision; n is odd, so the median is one of
    # them), not of median_ppm, which is stored to 6 significant digits and can round twice
    return {"detected": int(row.detected), "n": int(row.n), "median_ppm": r(np.median(vals), 2),
            "median_ppm_0": int(round(row.median_ppm)), "max_ppm": r(max(vals), 2), "values_ppm": [r(v, 2) for v in vals]}


P = {}
for sp, groups in {"human": ["BMV", "brain", "prBME", "hCMEC_D3", "HBMEC_cib", "HUVEC"], "monkey": ["BMV", "brain"],
                   "mouse": ["BMV", "brain", "MBEC4"]}.items():
    for grp in groups:
        for g in ("MGST2", "MGST3", "LTC4S", "MGST1", "CLDN5"):
            P[f"{g.lower()}_{sp}_{grp}"] = prot(sp, g, grp)
P["vessel_over_brain_human"] = r(P["mgst2_human_BMV"]["median_ppm"] / P["mgst2_human_brain"]["median_ppm"], 1)
P["vessel_over_brain_monkey"] = r(P["mgst2_monkey_BMV"]["median_ppm"] / P["mgst2_monkey_brain"]["median_ppm"], 1)
P["mgst2_over_cldn5_human"] = r(P["mgst2_human_BMV"]["median_ppm"] / P["cldn5_human_BMV"]["median_ppm"], 2)
P["mgst3_human_over_mouse"] = r(P["mgst3_human_BMV"]["median_ppm"] / P["mgst3_mouse_BMV"]["median_ppm"], 1)
P["ltc4s_human_over_mouse"] = r(P["ltc4s_human_BMV"]["median_ppm"] / P["ltc4s_mouse_BMV"]["median_ppm"], 1)
b = rd("proteome_background.tsv").set_index("gene").loc[GENE]
P["background"] = {"n_human_detected_all3": int(b.n_human3), "n_human3_mouse0": int(b.n_human3_mouse0),
                   "pct_human3_mouse0": r(100 * b.frac_human3_mouse0, 1),
                   "rank_by_abundance": int(b.n_human3_mouse0_at_least_as_abundant)}
N["proteome"] = P

# ---- laser-capture microvessel RNA ----
lc = rd("lcm_rna.tsv").set_index(["species", "gene"])
hl, ml = lc.loc[("human", GENE)], lc.loc[("mouse", GENE)]
N["lcm"] = {"human_median_tpm": r(hl.vessel_median_tpm, 2), "human_values": [r(v, 2) for v in hl.vessel_values.split(";")],
            "human_detected": int(hl.vessel_detected), "mouse_median_tpm": r(ml.vessel_median_tpm, 2),
            "mouse_values": [r(v, 2) for v in ml.vessel_values.split(";")], "mouse_detected": int(ml.vessel_detected),
            "n_per_species": 3}

# ---- independent proteomes ----
bb = rd("human_bbb_proteome.tsv").set_index("gene")
N["human_bbb"] = {"n_samples": int(bb.loc["MGST3", "n_samples"]), "n_proteins": int(bb.loc["MGST3", "n_proteins"]),
                  "mgst3_detected": int(bb.loc["MGST3", "detected"]),
                  "listed": {g: bool(bb.loc[g, "in_table"]) for g in ("MGST2", "MGST1", "LTC4S", "MGST3")}}
px = rd("mouse_pxd038483.tsv").set_index("gene")
N["mouse_aged_proteome"] = {g.lower() + "_psm": int(px.loc[g, "n_psm"]) for g in px.index}
N["mouse_aged_proteome"]["n_genes_with_psm"] = int(px.n_genes_with_psm.iloc[0])
bt = rd("brain_tissue_proteomes.tsv").set_index(["sheet", "gene"])
N["brain_tissue_proteome"] = {
    "human_cellular_mgst2_peptides": int(bt.loc[("human_cellular", "MGST2"), "unique_peptides"]),
    "human_cellular_mgst2_replicates": int(bt.loc[("human_cellular", "MGST2"), "replicates_detected"]),
    "mouse_mgst2_listed": bool(bt.loc[("mouse_cellular", "MGST2"), "listed"] or bt.loc[("mouse_ECM_enriched", "MGST2"), "listed"]),
    "n_replicates": 3}

# ---- sorted endothelial cells ----
s = rd("sorted_ec_summary.tsv").set_index(["gene", "gate"])
e, a = s.loc[(GENE, "EC")], s.loc[(GENE, "ECalt")]
cells = rd("walchli_library_cells.tsv")
S = {"n_control": int(e.n_control), "control_detected": int(e.control_detected), "control_median": r(e.control_median, 1),
     "control_min": r(e.control_min, 1), "control_max": r(e.control_max, 1), "control_pct_cells": r(e.control_median_pct_cells, 1),
     "n_gbm": int(e.n_gbm), "gbm_median": r(e.gbm_median, 1), "gbm_pairs": int(e.gbm_gt_control_pairs), "n_pairs": int(e.n_pairs),
     "mouse": r(e.mouse, 2), "human_over_mouse": r(e.human_over_mouse, 0), "alt_control_median": r(a.control_median, 1),
     "alt_mouse": r(a.mouse, 2), "n_control_cells": int(cells[cells.tissue == "control"].n_EC.sum()),
     "n_control_libraries": int((cells.tissue == "control").sum())}
for g in ("MGST3", "LTC4S", "ALOX5AP", "ALOX5"):
    S[f"{g.lower()}_control"] = r(s.loc[(g, "EC"), "control_median"], 1)
    S[f"{g.lower()}_mouse"] = r(s.loc[(g, "EC"), "mouse"], 2)
m = rd("vanlandewijck_mouse_cpm.tsv").set_index(["gate", "gene"])
S["mouse_n_cells"] = int(m.loc[("EC", GENE), "n_cells"])
S["mouse_pct_cells"] = r(m.loc[("EC", GENE), "pct_cells"], 1)
S["mouse_pericyte"] = r(m.loc[("pericyte", GENE), "cpm"], 2)
S["mouse_smc"] = r(m.loc[("SMC", GENE), "cpm"], 2)
lu = rd("vanlandewijck_mouse_lung_cpm.tsv").set_index(["gate", "gene"])
S["mouse_lung_ec"] = r(lu.loc[("EC", GENE), "cpm"], 2)
S["mouse_lung_ec_n"] = int(lu.loc[("EC", GENE), "n_cells"])
sb = rd("sorted_ec_background.tsv").set_index("gene").loc[GENE]
S["background"] = {"n_expressed": int(sb.n_expressed), "n_as_extreme": int(sb.n_as_extreme),
                   "pct": r(100 * sb.frac_as_extreme, 1), "log2": r(sb.log2_ratio, 2)}
N["sorted"] = S

# ---- atlases ----
at = rd("atlas_cpm.tsv")
pooled = at[at.donor == "all"].set_index(["dataset", "cls", "gene"])
con = rd("atlas_contrasts.tsv")
con = con[con.gene == GENE].set_index(["contrast", "cls"])
A = {}
for (ds, cls, g), row in pooled.iterrows():
    if g not in (GENE, "LTC4S", "MGST3", "ALOX5AP"):
        continue
    d = {"cpm": r(row.cpm, 2), "cpm_1": r(row.cpm, 1), "n_cells": int(row.n_cells), "n_donors": int(row.n_donors),
         "pct_cells": r(row.pct_cells, 1)}
    if g == GENE and not ds.endswith("_mouse"):
        for mname in ("M1_mouse", "TMS_mouse"):
            k = (f"{ds}_vs_{mname}", cls)
            if k in con.index:
                c = con.loc[k]
                mv = float(pooled.loc[(mname, cls, GENE), "cpm"])
                d[mname] = {"ratio": r(row.cpm / mv, 0) if mv > 0 else None, "log2_pseudo": r(c.log2_ratio, 2),
                            "n_expressed": int(c.n_expressed), "n_as_extreme": int(c.n_as_extreme),
                            "pct_as_extreme": r(100 * c.frac_as_extreme, 1)}
    A[f"{ds}_{cls}_{g}"] = d
N["atlas"] = A
hum = ("M1_human", "HBCA", "DLPFC")
ec = [A[f"{x}_EC_{GENE}"] for x in hum]
N["summary"] = {
    "ec_min": r(min(x["cpm"] for x in ec), 1), "ec_max": r(max(x["cpm"] for x in ec), 1),
    "ec_ratio_m1_min": int(min(x["M1_mouse"]["ratio"] for x in ec)), "ec_ratio_m1_max": int(max(x["M1_mouse"]["ratio"] for x in ec)),
    "ec_ratio_tms_min": int(min(x["TMS_mouse"]["ratio"] for x in ec)), "ec_ratio_tms_max": int(max(x["TMS_mouse"]["ratio"] for x in ec)),
    "ec_top_pct_min": min(min(x[mm]["pct_as_extreme"] for x in ec) for mm in ("M1_mouse", "TMS_mouse")),
    "ec_top_pct_max": max(max(x[mm]["pct_as_extreme"] for x in ec) for mm in ("M1_mouse", "TMS_mouse")),
    "ec_pct_cells_min": min(x["pct_cells"] for x in ec), "ec_pct_cells_max": max(x["pct_cells"] for x in ec),
    "n_human_atlas_ec_donors": int(at[(at.donor != "all") & (at.gene == GENE) & (at.cls == "EC") & at.dataset.isin(hum)].donor.nunique()),
}

with open(AN / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
    f.write("\n")
print(json.dumps(N["summary"]))
