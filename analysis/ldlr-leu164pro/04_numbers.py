"""Collect every number shown on the page into numbers.json (from results/)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
s = json.loads((RES / "scores_summary.json").read_text())
e = json.loads((RES / "editing_summary.json").read_text())
L, A, g = s["leu164pro"], s["leu164pro_adverse"], s["groups"]
be, pe = e["screens"]["be_hepg2"], e["screens"]["pe_hct116"]


def grp(k):
    x = g[k]
    return {"complete": x["complete"], "retained": x["retained"], "low": x["low"], "pct_low": round(100 * x["frac_low"], 1)}


out = {
    "map": {"missense_with_uptake": s["missense_with_uptake"], "missense_with_vldl": s["missense_with_vldl"],
            "missense_all_three": s["missense_all_three"], "missense_retained": s["missense_retained"],
            "missense_retained_low": s["missense_retained_low"]},
    "leu164pro": {"uptake": round(L["uptake"], 2), "surface": round(L["surface"], 2), "vldl": round(L["vldl"], 2),
                  "uptake_3": round(L["uptake"], 3), "surface_3": round(L["surface"], 3), "vldl_3": round(L["vldl"], 3),
                  "uptake_se": round(L["uptake_se"], 3), "surface_se": round(L["surface_se"], 3),
                  "vldl_se": round(L["vldl_se"], 3),
                  "uptake_adverse": round(A["uptake"], 2), "surface_adverse": round(A["surface"], 2),
                  "vldl_adverse": round(A["vldl"], 2)},
    "leu164_syn": {k: round(v, 2) for k, v in s["leu164_syn"].items()},
    "res164": {"measured": s["res164"]["measured"], "retained": s["res164"]["retained"], "low": s["res164"]["low"]},
    "flank": {"measured": s["flank"]["measured"], "retained": s["flank"]["retained"], "low": s["flank"]["low"]},
    "clinvar": {"plp": grp("P"), "blb": grp("B"), "vus": grp("U"), "conflicting": grp("C"), "synonymous": grp("S"),
                "missense": grp("M"), "fisher_pb_p": round(s["fisher_pb_p"], 2),
                "fisher_vus_syn_p": round(s["fisher_vus_syn_p"], 3), "auc_pb": round(s["auc_pb_retained"], 2),
                "n_flagged_vus": len(s["flagged_vus"]), "expert_panel_codes": s["clinvar_251252"]["codes"],
                "expert_panel_date": s["clinvar_251252"]["date"]},
    "base_editing_hepg2": {"n_missense": be["n_missense"], "leu164pro": round(be["leu164pro"], 2),
                           "pct": round(100 * be["percentile"]), "plp_median": round(be["plp_median"], 2), "n_plp": be["n_plp"],
                           "missense_median": round(be["missense_median"], 2),
                           "more_damaging_than_pct": round(100 * (1 - be["percentile"]))},
    "prime_editing_hct116": {"n_missense": pe["n_missense"], "leu164pro": round(pe["leu164pro"], 2),
                             "pct": round(100 * pe["percentile"]), "plp_median": round(pe["plp_median"], 2), "n_plp": pe["n_plp"],
                             "missense_median": round(pe["missense_median"], 2),
                             "more_damaging_than_pct": round(100 * (1 - pe["percentile"])),
                             "n_flagged_scored": pe["n_flagged_scored"],
                             "n_flagged_bottom_decile": pe["n_flagged_bottom_decile"],
                             "flagged_values": {k: round(v, 2) for k, v in pe["flagged_vus"].items() if v is not None}},
    "group": {"n_low": e["group"]["n_low"], "n_rest": e["group"]["n_rest"], "auc": round(e["group"]["auc"], 2),
              "auc_3": round(e["group"]["auc"], 3), "p": round(e["group"]["p_one_sided"], 3),
              "posctrl_auc": round(e["group"]["posctrl_auc"], 2), "posctrl_n_lo": e["group"]["posctrl_n_lo"],
              "posctrl_n_hi": e["group"]["posctrl_n_hi"]},
    "group_residue": {"auc_centered": round(e["group_residue"]["auc_centered"], 2),
                      "auc_residue_means": round(e["group_residue"]["auc_residue_means"], 2)},
    "prime_editing_137_219": {"n_missense": e["pe_137_219"]["n_missense"],
                              "leu164pro": round(e["pe_137_219"]["leu164pro"], 2),
                              "more_damaging_than_pct": round(100 * (1 - e["pe_137_219"]["percentile"])),
                              "pos_min": e["pe_137_219"]["pos_min"], "pos_max": e["pe_137_219"]["pos_max"]},
    "table_s4": {"alphamissense": round(e["leu164pro_table_s4"]["alphamissense"], 2),
                 "pe_original_codon": e["leu164pro_table_s4"]["pe_original_codon"],
                 "pe_installed_codon": e["leu164pro_table_s4"]["pe_installed_codon"],
                 "ldlra_repeat": e["leu164pro_table_s4"]["ldlra_repeat"]},
}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(out, indent=1))
