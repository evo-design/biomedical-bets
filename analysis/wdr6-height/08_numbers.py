#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (values as computed; the page rounds them)."""
import json

import pandas as pd
from scipy.stats import norm

from common import RES, HERE

al = json.load(open(RES / "allelic_series.json"))
tx = json.load(open(RES / "transcripts.json"))
st = json.load(open(RES / "transcript_structure.json"))
pvm = pd.read_csv(RES / "ukb_plof_mane.tsv", sep="\t")
bur = pd.read_csv(RES / "burden_rows.tsv", sep="\t")
impc = json.load(open(RES / "impc_size.json"))   # analysed IMPC size results, written by 02_transcripts.py
ci = lambda b, s: [b - 1.959964 * s, b + 1.959964 * s]


def rows(bs):
    t = bur[bur.burden_set == bs].set_index("trait")
    return {k: {"beta": t.loc[k, "BETA_Burden"], "p": t.loc[k, "P_Burden"], "z": t.loc[k, "z_burden"],
                "n_variants": int(t.loc[k, "total_variants"])} for k in t.index}


h, f = al["height"], al["trunk_ffm"]
fl = tx["fg_lof_list"]
N = {
    "ukb_burden_plof": rows("pLoF"),
    "ukb_burden_missense_lc": rows("missense_LC"),
    "ukb_burden_synonymous": rows("synonymous"),
    "ukb_allelic": {
        "n_plof": h["n_hc"], "n_plof_ac3": h["n_hc_ac3"], "sum_ac": h["sum_ac"], "sum_af": h["sum_af"],
        "carrier_share_approx": 2 * h["sum_af"], "n_negative_height": h["n_negative"],
        "height_ivw_beta": h["ivw_beta"], "height_ivw_se": h["ivw_se"], "height_ivw_z": h["ivw_z"],
        "height_ivw_p": h["ivw_p"], "height_ivw_ci": ci(h["ivw_beta"], h["ivw_se"]),
        "height_top_share_all": h["top_all"]["chi2_share"], "height_top_share_ac3": h["top_ac3"]["chi2_share"],
        "height_max_weight_share_all": h["top_all"]["max_weight_share"],
        "height_max_weight_share_ac3": h["top_ac3"]["max_weight_share"],
        "height_lto_all_beta": h["top_all"]["lto_beta"], "height_lto_all_z": h["top_all"]["lto_z"],
        "height_lto_all_p": h["top_all"]["lto_p"], "height_lto_all_n": h["top_all"]["lto_n"],
        "height_lto_all_ci": ci(h["top_all"]["lto_beta"], h["top_all"]["lto_se"]),
        "height_lto_ac3_z": h["top_ac3"]["lto_z"], "height_lto_ac3_n": h["top_ac3"]["lto_n"],
        "ffm_ivw_beta": f["ivw_beta"], "ffm_ivw_z": f["ivw_z"], "ffm_ivw_p": f["ivw_p"],
        "ffm_top_share_all": f["top_all"]["chi2_share"], "ffm_top_share_ac3": f["top_ac3"]["chi2_share"],
        "ffm_lto_all_z": f["top_all"]["lto_z"], "ffm_lto_ac3_z": f["top_ac3"]["lto_z"],
        "synonymous_n": h["synonymous_n"], "synonymous_ivw_beta": h["synonymous_ivw_beta"],
        "synonymous_ivw_se": h["synonymous_ivw_se"], "synonymous_ivw_z": h["synonymous_ivw_z"],
        "synonymous_ivw_ci": ci(h["synonymous_ivw_beta"], h["synonymous_ivw_se"]),
        "missense_n": h["missense_n"], "missense_ivw_beta": h["missense_ivw_beta"], "missense_ivw_z": h["missense_ivw_z"],
        "missense_ivw_ci": ci(h["missense_ivw_beta"], h["missense_ivw_se"]),
    },
    "mane": {
        "ukb_n_mane_lof": tx["ukb_n_mane_lof"], "ukb_n_plof": tx["ukb_n_plof"],
        "ukb_n_not_mane_lof": tx["ukb_n_plof"] - tx["ukb_n_mane_lof"],
        "ukb_mane_lof_height_beta": tx["ukb_mane_lof_height"]["beta"], "ukb_mane_lof_height_z": tx["ukb_mane_lof_height"]["z"],
        "ukb_mane_lof_height_p": tx["ukb_mane_lof_height"]["p"],
        "ukb_mane_lof_height_ci": ci(tx["ukb_mane_lof_height"]["beta"], tx["ukb_mane_lof_height"]["se"]),
        "ukb_mane_lof_ffm_beta": tx["ukb_mane_lof_trunk_ffm"]["beta"], "ukb_mane_lof_ffm_z": tx["ukb_mane_lof_trunk_ffm"]["z"],
        "mane_protein_length": st["ENST00000608424"]["protein_length"],
        "genebass_protein_length": st["genebass_transcript_protein_length"],
    },
    "finngen": {
        "lof_list_n": fl["n"], "lof_list_beta": fl["beta"], "lof_list_se": fl["se"], "lof_list_z": fl["z"],
        "lof_list_p": fl["p"], "lof_list_ci": ci(fl["beta"], fl["se"]), "lof_list_combined_af": fl["combined_af"],
        "intronic_af": fl["variants"][0]["af"], "intronic_beta": fl["variants"][0]["beta"], "intronic_p": fl["variants"][0]["p"],
        "intronic_ci": ci(fl["variants"][0]["beta"], fl["variants"][0]["se"]),
        "synonymous_af": fl["variants"][1]["af"], "synonymous_beta": fl["variants"][1]["beta"], "synonymous_p": fl["variants"][1]["p"],
        "synonymous_ci": ci(fl["variants"][1]["beta"], fl["variants"][1]["se"]),
        "expected_z_if_ukb_effect": tx["fg_expected_z_if_ukb_effect"],
        # the pooled values treat the two listed variants as independent; each variant alone, which needs no
        # assumption about their linkage, gives these expected z values and tests against the UK Biobank effect
        "expected_z_single": [h["ivw_beta"] / v["se"] for v in fl["variants"]],
        "p_vs_ukb_effect_single": [float(2 * norm.sf(abs(v["beta"] - h["ivw_beta"]) / v["se"])) for v in fl["variants"]],
        "missense_n": tx["fg_missense"]["n"], "missense_beta": tx["fg_missense"]["beta"], "missense_z": tx["fg_missense"]["z"],
        "missense_ci": ci(tx["fg_missense"]["beta"], tx["fg_missense"]["se"]),
        "mane_truncating_n": tx["fg_mane_truncating_n"],
        "nmd_frameshift_residue": fl["variants"][0]["lof_protein_start"],
        "synonymous_residue": int(fl["variants"][1]["mane_aa"][1:]),
    },
    "fig_scatter_n": int(((pvm.mane_lof) & pvm.beta_trunk_ffm.notna() & (pvm.AC >= 3)).sum()),
    "impc": {"lean_mass_p": [d["p_value"] for d in impc if d["parameter_name"] == "Lean mass"]},
}


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in sorted(x.items())}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if hasattr(x, "item"):
        return x.item()
    return x


json.dump(clean(N), open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print("numbers.json written")
