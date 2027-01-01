"""Step 11. Collect every number shown on the site into analysis/littoral-cd8/numbers.json.

Reads the JSON outputs of steps 1-10 and 7b in results/ and adds a few derived values (rounding is left to the text; the
checker compares at the precision shown). No network, no randomness.
"""
import json

import pandas as pd

from common import HERE, RES, write_json

STEPS = {"hpa": "hpa_numbers.json", "gtex": "gtex_numbers.json", "ts": "ts_numbers.json",
         "nhp_mouse": "nhp_mouse_numbers.json", "bgee": "bgee_numbers.json", "ts_percell": "ts_percell_numbers.json",
         "gtex_share": "gtex_share_numbers.json", "hpa_share": "hpa_share_numbers.json", "mibi": "mibi_numbers.json",
         "inventory": "inventory_numbers.json", "gtex_specificity": "gtex_specificity_numbers.json"}


def main():
    out = {k: json.loads((RES / f).read_text()) for k, f in STEPS.items()}
    ts, mibi, inv, bg, mm = out["ts"], out["mibi"], out["inventory"], out["bgee"], out["nhp_mouse"]
    gs = pd.read_csv(RES / "gtex_share.tsv", sep="\t").set_index("model")["share_littoral"]
    out["derived"] = {
        # Littoral-like cells: CD8A against CD8B detection (Tabula Sapiens), as percentages.
        "lc_pct_CD8A": 100 * ts["lc_frac_CD8A"], "lc_pct_CD8B": 100 * ts["lc_frac_CD8B"],
        "cd8t_pct_CD8A": 100 * ts["cd8t_frac_CD8A"], "cd8t_pct_CD8B": 100 * ts["cd8t_frac_CD8B"],
        "ambient_pct_CD8A": 100 * ts["ambient_frac_CD8A"],
        # Protein in situ, spleen against the highest lymphoid control core (CD3-negative CD45-low share).
        "mibi_spleen_cd45low_pct": 100 * mibi["spleen_share_cd3neg_cd45low_median"],
        "mibi_control_max_cd45low_pct": 100 * mibi["control_core_max_share_cd3neg_cd45low"],
        "mibi_spleen_cd3neg_pct": 100 * mibi["spleen_share_cd3neg_median"],
        "mibi_ln_cd3neg_pct": 100 * mibi["lymph_node_share_cd3neg_median"],
        # Species: human and chimpanzee against the highest cynomolgus study.
        "human_over_max_cyno": bg["human_spleen_over_ln"] / bg["cyno_max_spleen_over_ln"],
        "mouse_spleen_ec_cd8a_pct": 100 * mm["mouse_spleen_ec_frac_Cd8a"],
        # GTEx within-spleen littoral share with other littoral genes in place of STAB2 (step 7 sensitivity rows).
        "gtex_share_lc_FHOD1": float(gs["spleen: FHOD1 for STAB2"]),
        "gtex_share_lc_LYVE1": float(gs["spleen: LYVE1 for STAB2"]),
        # GTEx specificity (step 7b): top partial-correlation genes whose highest HPA spleen cluster is littoral.
        "gtex_top_littoral_pct": 100 * out["gtex_specificity"]["top_littoral_frac"],
        "gtex_bg_littoral_pct": 100 * out["gtex_specificity"]["bg_littoral_frac"],
        "gtex_top_endo_pct": 100 * out["gtex_specificity"]["top_endo_frac"],
        "gtex_bg_endo_pct": 100 * out["gtex_specificity"]["bg_endo_frac"],
        "gtex_share_null_frac_ge_stab2_pct": 100 * out["gtex_specificity"]["share_null_frac_ge_STAB2"],
        # Inventory against all CD8 T cells of the body, as percentages.
        "lc_over_body_pct_min": 100 * inv["lc_over_body_min"], "lc_over_body_pct_max": 100 * inv["lc_over_body_max"],
        "lc_over_body_protein_pct_min": 100 * inv["lc_over_body_protein_min"],
        "lc_over_body_protein_pct_max": 100 * inv["lc_over_body_protein_max"],
        "blood_t_pct_of_body": 100 * inv["blood_t_frac_of_body"],
        # Inventory ranges, rounded in the text.
        "lc_over_blood_min": inv["lc_over_blood_min"], "lc_over_blood_max": inv["lc_over_blood_max"],
        "lc_share_pct_min": 100 * inv["lc_share_min"], "lc_share_pct_max": 100 * inv["lc_share_max"],
    }
    write_json(HERE / "numbers.json", out)
    print(json.dumps(out["derived"], indent=1))


if __name__ == "__main__":
    main()
