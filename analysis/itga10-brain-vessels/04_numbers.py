"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/itga10-brain-vessels/04_numbers.py
"""
import json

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
    return {"detected": int(row.detected), "n": int(row.n), "median_ppm": r(row.median_ppm, 2),
            "median_ppm_1": r(row.median_ppm, 1), "max_ppm": r(max(vals), 2), "values_ppm": [r(v, 2) for v in vals]}


N["proteome"] = {
    "human_vessels": prot("human", GENE, "BMV"), "monkey_vessels": prot("monkey", GENE, "BMV"),
    "mouse_vessels": prot("mouse", GENE, "BMV"), "human_brain": prot("human", GENE, "brain"),
    "monkey_brain": prot("monkey", GENE, "brain"), "mouse_brain": prot("mouse", GENE, "brain"),
    "hcmec_d3": prot("human", GENE, "hCMEC_D3"), "hbmec": prot("human", GENE, "HBMEC_cib"),
    "primary_bmec": prot("human", GENE, "prBME"), "huvec": prot("human", GENE, "HUVEC"),
    "mbec4": prot("mouse", GENE, "MBEC4"),
    "cldn5_human_vessels": prot("human", "CLDN5", "BMV"), "cldn5_monkey_vessels": prot("monkey", "CLDN5", "BMV"),
    "cldn5_mouse_vessels": prot("mouse", "CLDN5", "BMV"),
    "itgb1_human_vessels": prot("human", "ITGB1", "BMV"), "itgb1_mouse_vessels": prot("mouse", "ITGB1", "BMV"),
    "itga1_mouse_vessels": prot("mouse", "ITGA1", "BMV"),
}
hv, cl = N["proteome"]["human_vessels"]["median_ppm"], N["proteome"]["cldn5_human_vessels"]["median_ppm"]
N["proteome"]["itga10_over_cldn5_pct"] = r(100 * hv / cl, 2)
N["proteome"]["cldn5_over_itga10"] = r(cl / hv, 1)
b = rd("proteome_background.tsv").set_index("gene").loc[GENE]
N["proteome"]["background"] = {"n_human_detected_all3": int(b.n_human3), "n_human3_mouse0": int(b.n_human3_mouse0),
                               "pct_human3_mouse0": r(100 * b.frac_human3_mouse0, 1),
                               "n_at_least_as_abundant": int(b.n_human3_mouse0_at_least_as_abundant)}

# ---- laser-capture microvessel RNA ----
lc = rd("lcm_rna.tsv").set_index(["species", "gene"])
hl, ml = lc.loc[("human", GENE)], lc.loc[("mouse", GENE)]
N["lcm"] = {"human_median_tpm": r(hl.vessel_median_tpm, 2), "human_values": [r(v, 2) for v in hl.vessel_values.split(";")],
            "human_detected": int(hl.vessel_detected), "mouse_median_tpm": r(ml.vessel_median_tpm, 2),
            "mouse_values": [r(v, 2) for v in ml.vessel_values.split(";")], "mouse_detected": int(ml.vessel_detected),
            "mouse_max_tpm": r(max(float(v) for v in ml.vessel_values.split(";")), 2), "n_per_species": 3}

# ---- independent proteomes ----
bb = rd("human_bbb_proteome.tsv").set_index("gene")
N["human_bbb"] = {"n_samples": int(bb.loc[GENE, "n_samples"]), "n_proteins": int(bb.loc[GENE, "n_proteins"]),
                  "itga10_detected": int(bb.loc[GENE, "detected"]), "itga10_median": r(bb.loc[GENE, "median"], 3),
                  "cldn5_detected": int(bb.loc["CLDN5", "detected"]), "itgb1_detected": int(bb.loc["ITGB1", "detected"])}
px = rd("mouse_pxd038483.tsv").set_index("gene")
N["mouse_aged_proteome"] = {g.lower() + "_psm": int(px.loc[g, "n_psm"]) for g in px.index}
N["mouse_aged_proteome"]["n_genes_with_psm"] = int(px.n_genes_with_psm.iloc[0])
N["mouse_aged_proteome"]["n_decoy_psm"] = int(px.n_decoy_psm.iloc[0])

# ---- sorted endothelial cells ----
s = rd("sorted_ec_summary.tsv").set_index(["gene", "gate"])
e, a = s.loc[(GENE, "EC")], s.loc[(GENE, "ECalt")]
cells = rd("walchli_library_cells.tsv")
N["sorted"] = {
    "n_control": int(e.n_control), "control_detected": int(e.control_detected), "control_median": r(e.control_median, 2),
    "control_median_1": r(e.control_median, 1), "control_min": r(e.control_min, 1), "control_max": r(e.control_max, 1),
    "control_pct_cells": r(e.control_median_pct_cells, 1), "n_gbm": int(e.n_gbm), "gbm_median": r(e.gbm_median, 1),
    "gbm_pairs": int(e.gbm_gt_control_pairs), "n_pairs": int(e.n_pairs), "gbm_over_control": r(e.gbm_over_control, 2),
    "mouse": r(e.mouse, 2), "human_over_mouse": r(e.human_over_mouse, 1), "human_over_mouse_int": int(round(e.human_over_mouse)),
    "alt_control_median": r(a.control_median, 1), "alt_mouse": r(a.mouse, 2), "alt_gbm_pairs": int(a.gbm_gt_control_pairs),
    "alt_human_over_mouse": r(a.human_over_mouse, 1),
    "n_control_cells": int(cells[cells.tissue == "control"].n_EC.sum()), "n_gbm_cells": int(cells[cells.tissue == "GBM"].n_EC.sum()),
    "n_control_libraries": int((cells.tissue == "control").sum()),
}
m = rd("vanlandewijck_mouse_cpm.tsv").set_index(["gate", "gene"])
N["sorted"]["mouse_n_cells"] = int(m.loc[("EC", GENE), "n_cells"])
N["sorted"]["mouse_pericyte"] = r(m.loc[("pericyte", GENE), "cpm"], 1)
N["sorted"]["mouse_smc"] = r(m.loc[("SMC", GENE), "cpm"], 1)
sb = rd("sorted_ec_background.tsv").set_index("gene").loc[GENE]
N["sorted"]["background"] = {"n_expressed": int(sb.n_expressed), "n_as_extreme": int(sb.n_as_extreme),
                             "pct": r(100 * sb.frac_as_extreme, 1), "log2": r(sb.log2_ratio, 2)}

# ---- atlases ----
at = rd("atlas_cpm.tsv")
pooled = at[(at.donor == "all") & (at.gene == GENE)].set_index(["dataset", "cls"])
con = rd("atlas_contrasts.tsv")
con = con[con.gene == GENE].set_index(["contrast", "cls"])
mouse = {c: float(pooled.loc[("M1_mouse", c), "cpm"]) for c in ("EC", "pericyte", "SMC")}
N["atlas"] = {}
for (ds, cls), row in pooled.iterrows():
    d = {"cpm": r(row.cpm, 2), "cpm_1": r(row.cpm, 1), "n_cells": int(row.n_cells), "n_donors": int(row.n_donors),
         "pct_cells": r(row.pct_cells, 1)}
    if ds != "M1_mouse" and cls in mouse:
        d["ratio_to_mouse"] = r(row.cpm / mouse[cls], 1)
        d["ratio_to_mouse_int"] = int(round(row.cpm / mouse[cls]))
        k = (f"{ds}_vs_M1_mouse", cls)
        if k in con.index:
            c = con.loc[k]
            d.update({"log2_pseudo": r(c.log2_ratio, 2), "fold_pseudo": r(c.fold, 1), "n_expressed": int(c.n_expressed),
                      "n_as_extreme": int(c.n_as_extreme), "pct_as_extreme": r(100 * c.frac_as_extreme, 1)})
    N["atlas"][f"{ds}_{cls}"] = d
# mural-cell RNA in the published endothelial groups (share of nuclei with ACTA2 or PDGFRB reads)
mur = at[(at.donor == "all") & (at.cls == "EC") & at.gene.str.upper().isin(["ACTA2", "PDGFRB"])]
N["ec_mural_pct"] = {ds: {g.upper(): r(v, 1) for g, v in zip(d.gene, d.pct_cells)} for ds, d in mur.groupby("dataset")}
hum_ec = [N["atlas"][f"{x}_EC"]["ratio_to_mouse"] for x in ("M1_human", "HBCA", "DLPFC")] + [N["sorted"]["human_over_mouse"]]
hum_pc = [N["atlas"][f"{x}_pericyte"]["ratio_to_mouse"] for x in ("HBCA", "DLPFC")]
N["summary"] = {"ec_ratio_approx": int(10 * round(float(pd.Series(hum_ec).median()) / 10)), "ec_ratio_min": int(round(min(hum_ec))), "ec_ratio_max": int(round(max(hum_ec))),
                "pericyte_ratio_min": int(round(min(hum_pc))), "pericyte_ratio_max": int(round(max(hum_pc))),
                "ec_top_pct_min": min(N["atlas"][f"{x}_EC"]["pct_as_extreme"] for x in ("M1_human", "HBCA", "DLPFC")),
                "ec_top_pct_max": max(N["atlas"][f"{x}_EC"]["pct_as_extreme"] for x in ("M1_human", "HBCA", "DLPFC")),
                "n_human_atlas_ec_donors": int(at[(at.donor != "all") & (at.gene == GENE) & (at.cls == "EC")
                                                   & at.dataset.isin(["M1_human", "HBCA", "DLPFC"])].donor.nunique())}

with open(AN / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
    f.write("\n")
print(json.dumps(N["summary"]))
