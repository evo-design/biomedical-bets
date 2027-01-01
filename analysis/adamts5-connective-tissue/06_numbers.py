"""Merge the per-step result files into numbers.json and add the derived values quoted on the page
(percent changes in odds, rounded distances, combined counts)."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402,F401

HERE = Path(__file__).resolve().parent
R = HERE / "results"
src = {"gwas_catalog (01_gwas_catalog.py)": "gwas_catalog.json", "gtex (02_gtex.py)": "gtex.json",
       "finngen (03_finngen.py)": "finngen.json", "panukb (04_panukb.py)": "panukb.json",
       "ctgov (05_ctgov.py)": "ctgov.json"}
out = {k: json.load(open(R / f)) for k, f in src.items()}
gc, gt, fg, pu, ct = (out[k] for k in src)

# the published Dupuytren estimate is per rs235931-C; check that C is the ADAMTS5-raising allele before inverting
if gt["orientation"]["rs235931"]["lowering"] != "G" or gt["orientation"]["rs235929"]["lowering"] != "G":
    raise RuntimeError("unexpected orientation of rs235929 or rs235931")


def pct(or_):
    return round(100 * (or_ - 1), 1)


a, u = fg["assoc"], pu["assoc"]
der = {
    "fg_femgenprol_pct": pct(a["N14_FEMGENPROL"]["or"]),
    "fg_abdom_hernia_pct": pct(a["ABDOM_HERNIA"]["or"]),
    "fg_umbher_pct": pct(a["K11_UMBHER"]["or"]),
    "fg_dupuytren_pct": pct(a["M13_DUPUTRYEN"]["or"]),
    "pg_pop_pct": pct(gc["pujol_gualdo_or_lowering"]),
    "ukb_prolapse_pct": pct(u["N81"]["or"]),
    "hmgcr_fg_rs12916_pct": pct(fg["hmgcr_t2d"]["rs12916"]["or"]),
    "hmgcr_fg_rs17238484_pct": pct(fg["hmgcr_t2d"]["rs17238484"]["or"]),
    "hmgcr_ukb_rs12916_pct": pct(pu["hmgcr_t2d"]["rs12916"]["or"]),
    "hmgcr_ukb_rs17238484_pct": pct(pu["hmgcr_t2d"]["rs17238484"]["or"]),
    "connective_pct_range_lo": min(pct(a[e]["or"]) for e in ("N14_FEMGENPROL", "ABDOM_HERNIA", "K11_UMBHER")),
    "connective_pct_range_hi": max(pct(a[e]["or"]) for e in ("N14_FEMGENPROL", "ABDOM_HERNIA", "K11_UMBHER")),
    "oa_or_min": min(a[e]["or"] for e in ("M13_ARTHROSIS", "M13_ARTHROSIS_KNEE", "M13_ARTHTROSIS_COX")),
    "oa_or_max": max(a[e]["or"] for e in ("M13_ARTHROSIS", "M13_ARTHROSIS_KNEE", "M13_ARTHTROSIS_COX")),
    "hip_lead_dist_from_adamts5_tss_kb": round((fg["leads"]["M13_ARTHTROSIS_COX_PRIM_HIPSURG"]["pos"] - gc["adamts5_end"]) / 1e3, 1),
    "ukb_hernia_same_direction_n": sum(u[c]["or"] > 1 for c in ("K42", "K43", "K40", "550")),
    "ukb_hernia_nominal_n": sum(u[c]["p"] < 0.05 for c in ("K42", "K43", "K40", "550")),
    "phewas_n_not_shown": fg["phewas_n_endpoints"] - fg["phewas_n_p05"],
    "ctgov_n_total_ae_table": ct["n_drug"] + ct["n_placebo"],
    "gtex_hap_ovary_nes_min": min(gt["adamts5_hap_sig_nes"]["Ovary"]),
    "gtex_hap_ovary_nes_max": max(gt["adamts5_hap_sig_nes"]["Ovary"]),
    "gtex_hap_testis_nes_min": min(gt["adamts5_hap_sig_nes"]["Testis"]),
    "gtex_hap_testis_nes_max": max(gt["adamts5_hap_sig_nes"]["Testis"]),
    "finngen_femgenprol_cases_women_fraction_pct": round(100 * fg["femgenprol_case_fraction"], 1),
    # the published prolapse OR per rs235929-C has two decimals (0.93, 0.92-0.95), so its inverse is shown to two
    "pg_or_lowering_2dp": round(1 / gc["pujol_gualdo_or_raising"], 2),
    "pg_ci_lowering_2dp": [round(1 / gc["pujol_gualdo_ci_raising"][1], 2), round(1 / gc["pujol_gualdo_ci_raising"][0], 2)],
}
# ADAMTS5 per-allele log odds ratios (FinnGen prolapse and abdominal wall hernia) over the HMGCR log odds ratios for
# type 2 diabetes (two variants, FinnGen and Pan-UK Biobank)
ratios = [math.log(a[e]["or"]) / math.log(h["hmgcr_t2d"][v]["or"]) for e in ("N14_FEMGENPROL", "ABDOM_HERNIA")
          for h in (fg, pu) for v in ("rs12916", "rs17238484")]
der["adamts5_over_hmgcr_logor_min"] = round(min(ratios), 1)
der["adamts5_over_hmgcr_logor_max"] = round(max(ratios), 1)
out["derived (06_numbers.py)"] = der
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1))
