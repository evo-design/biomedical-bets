#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json (keys prefixed by source script) and add the rounded and derived
values quoted in the web text."""
import json
import math
from pathlib import Path

from common import BURDEN_WEIGHT

HERE = Path(__file__).resolve().parent
R = HERE / "results"
out = {"burden (01_burden.py)": json.load(open(R / "numbers_burden.json")),
       "locus (02_locus.py)": json.load(open(R / "numbers_locus.json"))}
b = out["burden (01_burden.py)"]
loc = out["locus (02_locus.py)"]
pl = b["burden"]["pLoF"]
al = b["allelic"]
pct, plt_ = al["30090"], al["30080"]


def r2(x):
    return round(x, 2)


der = {
    # gene-level burden
    "pct_per_allele_2dp": r2(pl["30090"]["per_allele"]), "plt_per_allele_2dp": r2(pl["30080"]["per_allele"]),
    "pct_ci_2dp": [r2(pl["30090"]["per_allele_lo"]), r2(pl["30090"]["per_allele_hi"])],
    "plt_ci_2dp": [r2(pl["30080"]["per_allele_lo"]), r2(pl["30080"]["per_allele_hi"])],
    "pct_p_2sf": float(f"{pl['30090']['p_burden']:.2g}"), "plt_p_2sf": float(f"{pl['30080']['p_burden']:.2g}"),
    "pct_beta_4sf": float(f"{pl['30090']['beta']:.4g}"), "plt_beta_4sf": float(f"{pl['30080']['beta']:.4g}"),
    "mpv_per_allele_2dp": r2(pl["30100"]["per_allele"]), "mpv_p_2dp": r2(pl["30100"]["p_burden"]),
    "mpv_ci_2dp": [r2(pl["30100"]["per_allele_lo"]), r2(pl["30100"]["per_allele_hi"])],
    "burden_weight": BURDEN_WEIGHT, "n_traits_fig1b": len(b["burden"]["pLoF"]),
    "pdw_per_allele_2dp": r2(pl["30110"]["per_allele"]), "pdw_p_2dp": r2(pl["30110"]["p_burden"]),
    "bmi_per_allele_2dp": r2(pl["21001"]["per_allele"]), "bmi_p_2sf": float(f"{pl['21001']['p_burden']:.2g}"),
    "other_blood_min_p_2dp": r2(min(pl[f]["p_burden"] for f in
                                    ["30000", "30010", "30020", "30040", "30120", "30130", "30140", "30250"])),
    "syn_plt_p_2sf": float(f"{b['burden']['synonymous']['30080']['p_burden']:.2g}"),
    "syn_pct_p_2sf": float(f"{b['burden']['synonymous']['30090']['p_burden']:.2g}"),
    "mis_plt_p_2sf": float(f"{b['burden']['missenseLC']['30080']['p_burden']:.2g}"),
    "mis_pct_p_2sf": float(f"{b['burden']['missenseLC']['30090']['p_burden']:.2g}"),
    # gene QC: genomic control lambda of the pLoF burden and its percentile among genes passing Genebass gene QC
    "lambda_burden_2dp": r2(b["geneqc"]["lambda_burden"]), "lambda_percentile_1dp": round(b["geneqc"]["lambda_percentile"], 1),
    "lambda_n_genes": b["geneqc"]["lambda_n_genes"],
    # allelic series (plateletcrit unless noted)
    "alleles": round(pct["total_ac"]), "n_variants": pct["n_variants"],
    "ivw_pct_2dp": r2(pct["ivw_beta"]), "ivw_pct_z_2dp": r2(pct["ivw_z"]), "ivw_plt_2dp": r2(plt_["ivw_beta"]),
    "n_same_sign": pct["n_same_sign"], "sign_test_p_2sf": float(f"{pct['sign_test_p']:.2g}"),
    "ac3_n": pct["n_ac3"], "ac3_same_sign": pct["ac3_n_same_sign"], "ac3_same_p05": pct["ac3_same_p05"],
    "ac3_opp_p05": pct["ac3_opp_p05"], "ac3_alleles": round(pct["ac3_alleles"]),
    "top_ac": round(pct["ac3_top_ac"]), "top_share_pct": round(100 * pct["ac3_top_chi2_share"]),
    "top_beta_2dp": r2(pct["ac3_top_beta"]),
    "lto_all_2dp": r2(pct["lto_beta"]), "lto_all_z_2dp": r2(pct["lto_z"]), "lto_all_p1_2sf": float(f"{pct['lto_p1']:.2g}"),
    "lto_ac3_z_2dp": r2(pct["ac3_lto_z"]), "lto_ac3_p1_2sf": float(f"{pct['ac3_lto_p1']:.2g}"),
    "lto_plt_ac3_p1_2sf": float(f"{plt_['ac3_lto_p1']:.2g}"),
    "lt3_n": pct["lt3_n"], "lt3_alleles": round(pct["lt3_alleles"]), "lt3_ivw_2dp": r2(pct["lt3_ivw_beta"]),
    "lt3_z_2dp": r2(pct["lt3_ivw_z"]), "alleles_without_top": round(pct["total_ac"] - pct["ac3_top_ac"]),
    # reference genes
    "tubb1_plt_2dp": r2(b["reference"]["TUBB1_30080"]["per_allele"]),
    "tubb1_mpv_2dp": r2(b["reference"]["TUBB1_30100"]["per_allele"]),
    "gp1ba_plt_2dp": r2(b["reference"]["GP1BA_30080"]["per_allele"]),
    "gp1ba_mpv_2dp": r2(b["reference"]["GP1BA_30100"]["per_allele"]),
    "tubb1_mpv_p_2sf": float(f"{b['reference']['TUBB1_30100']['p_burden']:.2g}"),
    "gp1ba_mpv_p_2sf": float(f"{b['reference']['GP1BA_30100']['p_burden']:.2g}"),
    # locus
    "ceiling_plt_naive_2dp": r2(loc["ceiling"]["30080"]["naive_ratio"]),
    "ceiling_pct_naive_2dp": r2(loc["ceiling"]["30090"]["naive_ratio"]),
    "ceiling_plt_dir_2dp": r2(loc["ceiling"]["30080"]["dir_ratio"]),
    "ceiling_pct_dir_2dp": r2(loc["ceiling"]["30090"]["dir_ratio"]),
    "n_common_gws_plt": loc["ceiling"]["30080"]["n_common_gws"],
    "e556k_af_pct_1dp": round(100 * loc["alleles"]["rs45522544_30080"]["af_EUR"], 1),
    "e556k_plt_2dp": r2(loc["alleles"]["rs45522544_30080"]["beta_EUR"]),
    "e556k_plt_3dp": round(loc["alleles"]["rs45522544_30080"]["beta_EUR"], 3),
    "e556k_pct_2dp": r2(loc["alleles"]["rs45522544_30090"]["beta_EUR"]),
    "del_af_pct_1dp": round(100 * loc["alleles"]["rs3841260_30080"]["af_EUR"], 1),
    "del_plt_2dp": r2(loc["alleles"]["rs3841260_30080"]["beta_EUR"]),
    "del_plt_3dp": round(loc["alleles"]["rs3841260_30080"]["beta_EUR"], 3),
    "del_pct_2dp": r2(loc["alleles"]["rs3841260_30090"]["beta_EUR"]),
    "kg_del_pct_1dp": round(100 * loc["ld"]["EUR"]["af_del"], 1),
    "kg_e556k_pct_1dp": round(100 * loc["ld"]["EUR"]["af_e556k"], 1),
    "kg_del_only_pct_1dp": round(100 * (loc["ld"]["EUR"]["af_del"] - loc["ld"]["EUR"]["af_e556k"]), 1),
    "kg_nodel_pct_1dp": round(100 * (1 - loc["ld"]["EUR"]["af_del"]), 1),
    "ld_r2_3dp": round(loc["ld"]["EUR"]["r2"], 3), "ld_dprime_2dp": r2(loc["ld"]["EUR"]["d_prime"]),
    "ld_nested_3dp": round(loc["ld"]["EUR"]["r2_if_nested"], 3),
    "ld_opposite_4dp": round(loc["ld"]["EUR"]["r2_if_opposite"], 4),
    "gtex_nes_min_2dp": r2(loc["gtex"]["nes_min"]), "gtex_nes_max_2dp": r2(loc["gtex"]["nes_max"]),
    "gtex_wb_nes_3dp": round(loc["gtex"]["whole_blood_atp13a1_nes"], 3),
    "gtex_wb_p_2sf": float(f"{loc['gtex']['whole_blood_atp13a1_p']:.2g}"),
    "gtex_wb_threshold_2sf": float(f"{loc['gtex']['whole_blood_atp13a1_threshold']:.2g}"),
    "mau2_nes_2dp": r2(loc["gtex"]["mau2_whole_blood_nes"]),
    "mau2_p_2sf": float(f"{loc['gtex']['mau2_whole_blood_p']:.2g}"),
    "impc_estimate_0dp": round(loc["impc"]["estimate"]), "impc_se_0dp": round(loc["impc"]["se"]),
    # IMPC reports platelets in thousands per microlitre; the text gives whole cells per microlitre
    "impc_estimate_per_ul": 1000 * round(loc["impc"]["estimate"]), "impc_se_per_ul": 1000 * round(loc["impc"]["se"]),
    "impc_p_2dp": r2(loc["impc"]["p"]),
    "impc_interaction_p_3dp": round(loc["impc"]["interaction_p"], 3),
    "impc_female_per_ul": 1000 * round(loc["impc"]["female_estimate"]), "impc_female_p_3dp": round(loc["impc"]["female_p"], 3),
    "impc_male_per_ul": 1000 * round(loc["impc"]["male_estimate"]), "impc_male_p_2dp": r2(loc["impc"]["male_p"]),
    "impc_n_mut_female": loc["impc"]["n_mut_female"], "impc_n_mut_male": loc["impc"]["n_mut_male"],
}
for k, v in der.items():
    for x in (v if isinstance(v, list) else [v]):
        if isinstance(x, float) and not math.isfinite(x):
            raise RuntimeError(f"non-finite derived value {k}: {v}")
out["derived (08_numbers.py)"] = der
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1))
