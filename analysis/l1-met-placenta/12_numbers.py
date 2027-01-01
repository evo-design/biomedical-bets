#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json (keys name the source script) and add derived values used in
the text (percentages and ratios computed from the merged numbers)."""
import json
import pandas as pd
from common import HERE, RES

src = {"power (05_power.py)": "numbers_power.json",
       "cells_noise (06_cells_noise.py)": "numbers_cells_noise.json",
       "controls (07_controls.py)": "numbers_controls.json",
       "null (08_null_scan.py)": "numbers_null.json",
       "mapping (09_mapping.py)": "mapping_checks.json",
       "species (10_species.py)": "numbers_species.json",
       "sra_review (11_sra_review.py)": "numbers_sra_review.json",
       "donors (14_donors.py)": "numbers_donors.json",
       "target_exon (15_target_exon.py)": "numbers_target_exon.json"}
out = {k: json.load(open(RES / f)) for k, f in src.items()}

P = out["power (05_power.py)"]
C = out["cells_noise (06_cells_noise.py)"]
S = out["sra_review (11_sra_review.py)"]
NL = out["null (08_null_scan.py)"]
pct = lambda x, d=1: round(100 * x, d)  # noqa: E731
der = {
    # pooled shares as percentages
    "pool_villi_share_pct": pct(C["pool_villi_tissue"]["share"]),
    "pool_tcga_all_share_pct": pct(C["pool_tcga_tumour_all"]["share"]),
    "pool_tcga_LUSC_share_pct": pct(C["pool_tcga_LUSC"]["share"]),
    "pool_tcga_ESCA_share_pct": pct(C["pool_tcga_ESCA"]["share"]),
    "pool_tcga_HNSC_share_pct": pct(C["pool_tcga_HNSC"]["share"]),
    "pool_gtex_share_pct": pct(C["pool_gtex_all"]["share"], 2),
    "pool_choriocarcinoma_share_pct": pct(C["pool_choriocarcinoma"]["share"]),
    "pool_primary_trophoblast_share_pct": pct(C["pool_primary_trophoblast"]["share"]),
    "pool_decidua_share_pct": pct(C["pool_decidua_tissue"]["share"]),
    "pool_maternal_share_pct": pct(C["pool_maternal_all"]["share"], 2),
    "normal_adult_max_share_pct": pct(S["normal_adult"]["max_pooled_share"], 2),
    "normal_adult_max_share_all_runs_pct": pct(S["normal_adult"]["max_pooled_share_all"], 1),
    "normal_adult_max_share_all_runs_over_tcga_all_pooled": round(S["normal_adult"]["max_pooled_share_all"] /
                                                                 C["pool_tcga_tumour_all"]["share"], 2),
    "s_T_pct": pct(P["s_T"], 2),
    "plac_median_share_pos_wp_pct": pct(P["plac_tissue_median_share_pos_wp"], 1),
    "tumour_median_share_pos_wp_pct": pct(P["tumour_median_share_pos_wp"], 1),
    # ratios
    "villi_over_tcga_all_pooled": round(C["pool_villi_tissue"]["share"] / C["pool_tcga_tumour_all"]["share"], 1),
    "villi_over_maternal_pooled": round(C["pool_villi_tissue"]["share"] / C["pool_maternal_all"]["share"], 0),
    "villi_over_normal_adult_max": round(C["pool_villi_tissue"]["share"] / S["normal_adult"]["max_pooled_share"], 1),
    "gtex_oe_pct": round(100 * P["gtex_obs_over_exp"], 2),
    "gtex_wp_pct_of_all": round(100 * P["gtex_n_wp"] / P["gtex_n"], 1),
    "normal_adult_prev_pct": pct(S["normal_adult"]["pos_wp"] / S["normal_adult"]["n_wp"]),
}
# GTEx: cultured cells versus tissues (results/gtex_by_tissue.tsv from 05_power.py)
gt = pd.read_csv(RES / "gtex_by_tissue.tsv", sep="\t")
cells = gt.tissue.str.startswith("Cells - ")
der["gtex_wp_cultured_fibroblasts"] = int(gt.loc[gt.tissue == "Cells - Cultured fibroblasts", "n_wp"].iloc[0])
der["gtex_wp_tissues_only"] = int(gt.loc[~cells, "n_wp"].sum())
der["gtex_tissues_only_n"] = int(gt.loc[~cells, "n"].sum())
der["gtex_tissues_only_pos"] = int(gt.loc[~cells, "pos"].sum())
der["gtex_tissues_only_expected"] = round(float(gt.loc[~cells, "expected_pos"].sum()), 1)
der["gtex_lung_expected"] = round(float(gt.loc[gt.tissue == "Lung", "expected_pos"].iloc[0]), 1)
der["gtex_lung_n"] = int(gt.loc[gt.tissue == "Lung", "n"].iloc[0])
der["gtex_lung_pos"] = int(gt.loc[gt.tissue == "Lung", "pos"].iloc[0])
# placenta: candidate studies screened, and well-covered villous or whole-placenta runs (decidua excluded)
der["candidate_placenta_studies"] = int(pd.read_csv(RES / "placenta_candidate_studies.tsv", sep="\t").study.nunique())
st = pd.read_csv(RES / "placenta_strata.tsv", sep="\t")
nd = st[(st.stratum == "compartment") & (st.level != "decidua")]
der["plac_nondecidual_n_wp"] = int(nd.n_wp.sum())
der["plac_nondecidual_pos_wp"] = int(nd.pos_wp.sum())
der["plac_nondecidual_prev_wp_pct"] = pct(nd.pos_wp.sum() / nd.n_wp.sum())
nz = C["noise_placenta_tissue"]
der["noise_placenta_non_isoform_n"] = nz["n_noise_junctions"] - nz["n_l1met_isoform_junctions"]
der["null_n_chromosomes"] = len(NL["null_chromosomes"])
# 08_null_scan.py queries Snaptron with rfilter samples_count>:(lo - 1) and <:(hi + 1) in tcgav2 and excludes junctions
# with samples_count>:g_max in gtexv2. Snaptron's >: and <: are inclusive (>= and <=), so the scanned TCGA range is
# lo - 1 to hi + 1 samples and matched junctions have fewer than g_max GTEx samples; checked against the scan output.
lo, hi = NL["tcga_range"]
nm = pd.read_csv(RES / "null_matched_junctions.tsv", sep="\t", usecols=["samples_count"])
if nm.samples_count.min() < lo - 1 or nm.samples_count.max() > hi + 1:
    raise SystemExit("null scan sample counts outside the queried range")
der["null_tcga_samples_inclusive"] = [lo - 1, hi + 1]
der["null_tcga_samples_observed"] = [int(nm.samples_count.min()), int(nm.samples_count.max())]
der["null_gtex_samples_below"] = NL["gtex_max_samples"]
TE = out["target_exon (15_target_exon.py)"]
der["te_villi_L1_fraction_pct"] = pct(TE["te_placental_villi_all_runs"]["L1_fraction"])
der["te_villi_over_gtex"] = round(TE["te_placental_villi_all_runs"]["share_pct"] / TE["te_gtex_all_samples"]["share_pct"], 1)
out["derived (12_numbers.py)"] = der
json.dump(out, open(HERE / "numbers.json", "w"), indent=1)
print("wrote numbers.json;", json.dumps(der, indent=1))
