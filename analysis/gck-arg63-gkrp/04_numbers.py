"""Collect every number shown on the page into numbers.json (from results/)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
s = json.loads((RES / "scores_summary.json").read_text())
st = json.loads((RES / "structure_summary.json").read_text())

a63, fl, rk = s["arg63"], s["flank"], s["ranking"]
rc = s["arg63cys"]
bins = s["activity_bins"]
out = {
    "maps": {"n_complete": s["n_complete"], "n_missense": s["n_missense"], "n_synonymous": s["n_synonymous"],
             "n_missense_retained": s["n_missense_retained"],
             "interaction_rows": s["raw_rows"]["interaction"]},
    "arg63": {"measured": a63["measured"], "retained": a63["retained"], "low": a63["low"],
              "pct_low": round(100 * a63["low"] / a63["retained"], 1),
              "median_interaction": round(a63["median_retained"], 3),
              "lys_interaction": round(a63["not_low_interaction"], 2),
              "hyperactive_above_1_18": a63["hyperactive_118"],
              "median_activity_retained": round(a63["median_activity_retained"], 2),
              "all_retained_median_activity": round(a63["all_retained_median_activity"], 2),
              "low_activity_variants": {k.replace("p.", ""): round(v, 2) for k, v in s["arg63_low_activity"].items()},
              "low_activity_variant_interaction": {k.replace("p.", ""): round(v, 2)
                                                   for k, v in s["arg63_low_activity_interaction"].items()}},
    "flank": {"measured": fl["measured"], "retained": fl["retained"], "low": fl["low"],
              "pct_low": round(100 * fl["low"] / fl["retained"], 1),
              "median_interaction": round(fl["median_retained"], 2)},
    "ranking": {"n_sites": rk["n_sites"], "arg63_rank": rk["arg63_rank"], "arg63_median": round(rk["arg63_median"], 3),
                "tyr215_median": round(rk["second_median"], 2), "val305_median": round(rk["third_median"], 2),
                "n_sites_half_low": len(rk["sites_half_low"])},
    "sensitivity": {"n_combos": s["sensitivity"]["n_combos"], "n_rank1": s["sensitivity"]["n_rank1"],
                    "n_sites_min": s["sensitivity"]["n_sites_min"], "n_sites_max": s["sensitivity"]["n_sites_max"],
                    "se_retained": s["sens_se"]["retained"], "se_low": s["sens_se"]["low"],
                    "noclinvar_retained": s["sens_noclinvar"]["retained"], "noclinvar_low": s["sens_noclinvar"]["low"]},
    "delta": {"n_sites": s["delta"]["n_sites"], "arg63_rank": s["delta"]["arg63_rank"],
              "arg63_median_delta": round(s["delta"]["arg63_median_delta"], 2),
              "second_median_delta": round(s["delta"]["second_median_delta"], 2)},
    "activity_bins": {k: {"n": v["n"], "n_low": v["n_low"], "pct_low": round(100 * v["frac_low"], 1)}
                      for k, v in bins.items()},
    "matched": {"n_focal": s["matched"]["n_focal"], "n_all_higher": s["matched"]["n_focal_all_controls_higher"],
                "n_controls": 20, "arg63cys_control_median": round(s["matched"]["arg63cys_median"], 2)},
    "arg63cys": {"activity": round(rc["activity"], 2), "abundance": round(rc["abundance"], 2),
                 "interaction": round(rc["interaction"], 2),
                 "activity_3": round(rc["activity"], 3), "abundance_3": round(rc["abundance"], 3),
                 "interaction_3": round(rc["interaction"], 3),
                 "activity_se": round(rc["activity_se"], 3), "abundance_se": round(rc["abundance_se"], 3),
                 "interaction_se": round(rc["interaction_se"], 3),
                 "act_adverse": round(rc["act_adverse"], 2), "abu_adverse": round(rc["abu_adverse"], 2),
                 "int_adverse": round(rc["int_adverse"], 2),
                 "clinvar_id": rc["clinvar_id"], "clinvar_submitters": rc["clinvar_submitters"],
                 "rsid": rc["rsid"], "gnomad_ac": rc["gnomad_ac"], "gnomad_an": rc["gnomad_an"],
                 "gnomad_an_million": round(rc["gnomad_an"] / 1e6, 1),
                 "gnomad_one_in": round(1 / rc["gnomad_af"], -3)},
    "syn63": {k: round(v, 2) for k, v in s["syn63"].items()},
    "clinvar": {"eligible_scored": s["clinvar"]["eligible_scored"], "n_pass_gates": len(s["clinvar"]["pass_gates"]),
                "n_pass_adverse": len(s["clinvar"]["pass_adverse"]),
                "vus_scored": s["clinvar"]["vus_scored"], "vus_pass_act_abu": s["clinvar"]["vus_pass_act_abu"],
                **{f"n_{k.replace('/', '_')}": v for k, v in s["clinvar"]["eligible_by_class"].items()}},
    "known": {k.replace("p.", ""): [round(x, 2) for x in v] for k, v in s["known"].items()},
    "structure": {"arg63_ne_dist": round(st["arg63_ne_dist"], 2), "n_interface_residues": st["n_interface_residues"],
                  "n_interface_ranked": st["n_interface_ranked"], "n_other_ranked": st["n_other_ranked"],
                  "n_ranked_in_structure": st["n_interface_ranked"] + st["n_other_ranked"],
                  "interface_median": round(st["interface_median_of_medians"], 2),
                  "other_median": round(st["other_median_of_medians"], 2),
                  "mwu_p": round(st["mwu_p_one_sided"], 4), "lys143_median": round(st["second_interface_median"], 2),
                  "tyr215_dist": round(st["dist_215"], 1)},
}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(out, indent=1))
