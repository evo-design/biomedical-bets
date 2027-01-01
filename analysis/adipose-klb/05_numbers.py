#!/usr/bin/env python3
"""Merge the step outputs into analysis/adipose-klb/numbers.json and add the derived values quoted in the web text
(percent changes from log2 medians, ratios, shares). No computation on raw data happens here."""
import json

import numpy as np
import pandas as pd

from common import A, RES, dump

B = pd.read_csv(RES / "bulk_contrasts.tsv", sep="\t")
S = pd.read_csv(RES / "bulk_subsets.tsv", sep="\t")
N1 = json.load(open(RES / "n01.json"))
N3 = json.load(open(RES / "n03.json"))
EM = pd.read_csv(RES / "emont_ratios.tsv", sep="\t").set_index("gene")
LG = pd.read_csv(RES / "loft_genes.tsv", sep="\t").set_index("gene")

SHOW = ["KLB-FGFR1", "KLB", "FGFR1", "KLB-ADI3", "KLB-STRUCT", "KLB-LIPO", "KLB-SLC2A4", "KLB-LPL", "LEP-ADIPOQ",
        "CIDEA", "PTPRC", "CD68", "CD163", "FASN", "SCD", "LEP", "SLC2A4", "ELOVL6", "weight_kg", "weight_pct"]
bulk = {}
for r in B[B.contrast.isin(SHOW)].itertuples(index=False):
    bulk.setdefault(r.cohort, {}).setdefault(r.phase, {})[r.contrast] = {
        "n": int(r.n), "median": r.median, "ci": [r.lo, r.hi], "n_down": int(r.n_down), "n_up": int(r.n_up),
        "p": r.p}
subsets = {}
for r in S.itertuples(index=False):
    subsets.setdefault(r.cohort, {})[r.phase] = {
        "n_genes": int(r.n_genes), "n_subsets": int(r.n_subsets), "n_neg": int(r.n_neg), "n_pos": int(r.n_pos),
        "min": r.min, "max": r.max, "median": r.median, "n_single_neg": int(r.n_single_neg),
        "n_single_pos": int(r.n_single_pos), "frac_pos": r.n_pos / r.n_subsets}


def pct(log2):
    """Percent change for a log2 change."""
    return 100 * (2 ** log2 - 1)


D = {}
k = lambda c, p, x="KLB-FGFR1": bulk[c][p][x]["median"]  # noqa: E731
D["pct_change"] = {
    "GSE65540_3mo": pct(k("GSE65540", "3 months")),
    "GSE77962_loss": pct(k("GSE77962", "weight loss")),
    "GSE77962_stable": pct(k("GSE77962", "weight stable")),
    "GSE77962_VLCD_loss": pct(k("GSE77962 VLCD", "weight loss")),
    "GSE77962_LCD_loss": pct(k("GSE77962 LCD", "weight loss")),
    "GSE60946_restriction_KLB": pct(k("GSE60946", "restriction", "KLB")),
    "GSE60946_maintenance_KLB": pct(k("GSE60946", "maintenance", "KLB")),
    "GSE199063_5y": pct(k("GSE199063", "5 years")),
}
D["emont_klb_over_fgfr1_ratio"] = EM.loc["KLB", "ratio"] / EM.loc["FGFR1", "ratio"]
D["loft_prop_share_pct"] = 100 * N3["klb"]["prop_share"]
D["loft_adipocyte_share_pct"] = {v: 100 * N3[f"adipocyte_rna_share_{v}"] for v in ["visit1", "visit2", "visit3"]}
D["loft_stable_prop_share_pct_range"] = [100 * x for x in N3["stable_prop_share_range"]]
D["GSE199063_5y_subsets_pos_pct"] = 100 * subsets["GSE199063"]["5 years"]["frac_pos"]
D["GSE66921_subsets_pos_pct"] = 100 * subsets["GSE66921"]["2 years"]["frac_pos"]
D["n_diet_people"] = N1["GSE77962"]["n_three_visits"] + N1["GSE60946"]["n_three_visits"] + N1["GSE11975"]["n_people"]
D["n_diet_cohorts"] = 3
D["yoyo_weight_loss_pct_abs"] = -bulk["GSE77962"]["weight loss"]["weight_pct"]["median"]
D["yoyo_weight_stable_pct_abs"] = -bulk["GSE77962"]["weight stable"]["weight_pct"]["median"]

out = {"bulk": bulk, "subsets": subsets, "cohorts": N1, "loft": N3,
       "emont": {g: {"ratio": EM.loc[g, "ratio"], "adipocyte_cpm": EM.loc[g, "adipocyte_cpm"],
                     "other_cpm": EM.loc[g, "other_cpm"]} for g in EM.index},
       "emont_counts": {"n_sat_nuclei": int(EM["n_sat_nuclei"].iloc[0]),
                        "n_adipocyte_nuclei": int(EM["n_adipocyte_nuclei"].iloc[0]),
                        "n_donors": int(EM["n_donors_with_adipocytes"].iloc[0])},
       "loft_genes": {g: {c: LG.loc[g, c] for c in ["total_mean", "prop_mean", "prop_lo", "prop_hi", "within_mean",
                                                    "within_lo", "within_hi", "prop_share"]} for g in LG.index},
       "derived": D}
dump(out, A / "numbers.json")
print("numbers.json written")
