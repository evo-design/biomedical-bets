"""Collect every number shown on the page into numbers.json (rounded as displayed, computed here)."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, RES, read_tsv, z_from_p

N = {}
olink = read_tsv(RES / "olink_rows.tsv")
for r in olink:
    k = f"olink_{r['variant']}_{r['protein']}"
    b, se, p = float(r["beta"]), float(r["se"]), float(r["p"])
    N[k] = {"beta": b, "beta_3": round(b, 3), "beta_2": round(b, 2), "se": se, "z": float(r["z"]),
            "z_2": round(float(r["z"]), 2), "z_1": round(float(r["z"]), 1), "p": p, "p_1sig": float(f"{p:.1g}"),
            "p_2sig": float(f"{p:.2g}"), "lo": round(b - 1.959964 * se, 3), "hi": round(b + 1.959964 * se, 3)}
lead = [r for r in olink if r["variant"] == "rs4072797"]
N["olink_n"] = int(lead[0]["n"])
N["olink_hap_freq_rs4072797"] = round(float(lead[0]["hap_allele_freq"]), 4)
N["olink_n_proteins"] = len(lead)
N["olink_n_lowered_gws"] = sum(float(r["beta"]) < 0 and float(r["p"]) < 5e-8 for r in lead)
N["olink_n_raised_gws"] = sum(float(r["beta"]) > 0 and float(r["p"]) < 5e-8 for r in lead)
N["olink_lowered_all_enzymes_without_signal"] = all(r["enzyme"] == "yes" and r["signal_or_tm"] == "no"
                                                    for r in lead if float(r["beta"]) < 0 and float(r["p"]) < 5e-8)

cat = read_tsv(RES / "catalog_rows.tsv")
N["catalog_n_rows"] = len(cat)
hld = read_tsv(RES / "haplotype_ld.tsv")
N["catalog_n_variants_queried"] = sum(r["source"] == "proxy_query" for r in hld)   # rs4072797 and its proxies
N["catalog_n_proxies"] = N["catalog_n_variants_queried"] - 1
loya = sorted({r["trait"].replace(" protein levels", "") for r in cat if r["pubmed_id"] == "39789286"})
N["catalog_loya_proteins"] = loya
N["catalog_loya_n_proteins"] = len(loya)
N["catalog_loya_all_lowered"] = all(float(r["beta_hap"]) < 0 for r in cat if r["pubmed_id"] == "39789286")


def cat_row(pmid, trait, rsid):
    m = [r for r in cat if r["pubmed_id"] == pmid and r["trait"] == trait and r["rsid"] == rsid]
    if len(m) != 1:
        raise SystemExit(f"{len(m)} catalog rows for {pmid} {trait} {rsid}")
    r = m[0]
    b, p = float(r["beta_hap"]), float(r["p"])
    se = float(r["se"])
    return {"beta": b, "beta_2": round(b, 2), "beta_3": round(b, 3), "abs_beta": float(r["abs_beta"]), "p": p,
            "p_1sig": float(f"{p:.1g}"), "z": round(abs(b) / se, 1), "se_from_p": se,
            "lo": b - 1.959964 * se, "hi": b + 1.959964 * se}


CAT = {
    "ages_gpi": ("35078996", "Serum levels of protein GPI", "rs7485194"),
    "ages_ldhb": ("35078996", "Serum levels of protein LDHB", "rs115655239"),
    "ages_psma7": ("35078996", "Serum levels of protein PSMA7", "rs7485194"),
    "ages_ugp2": ("35078996", "Serum levels of protein UGP2", "rs7485194"),
    "aask_gpi": ("35870639", "Glucose-6-phosphate isomerase level in Chronic kidney disease with hypertension and no diabetes (4272_46)", "rs117950871"),
    "aask_psma7": ("35870639", "Proteasome subunit alpha type-7 level in Chronic kidney disease with hypertension and no diabetes (12460_18)", "rs4075106"),
    "aask_psmb4": ("35870639", "Proteasome subunit beta type-4 level in Chronic kidney disease with hypertension and no diabetes (18340_2)", "rs76502535"),
    "aask_rpia": ("35870639", "Ribose-5-phosphate isomerase level in Chronic kidney disease with hypertension and no diabetes (12333_87)", "rs12300843"),
    "fenland_sord": ("34648354", "Sorbitol dehydrogenase levels", "rs12305920"),
    "fenland_pcbd1": ("34648354", "Pterin-4-alpha-carbinolamine dehydratase levels", "rs12309292"),
    "csf2026_gpi": ("42054495", "Cerebrospinal fluid protein GPI levels", "rs76502535"),
    "csf2024_gpi": ("39528825", "Glucose-6-phosphate isomerase levels", "rs7965607"),
    "iceland_ldh": ("26838040", "Lactate dehydrogenase levels", "rs4072797"),
    "korea_ldh": ("38626723", "Lactate dehydrogenase levels", "rs7973752"),
    "height_yengo": ("36224396", "Height", "rs12309292"),
}
for k, spec in CAT.items():
    N[f"cat_{k}"] = cat_row(*spec)
N["cat_ldh_variant_r2"] = 1.0

pan = read_tsv(RES / "panukb.tsv")
for r in pan:
    b, se = float(r["beta"]), float(r["se"])
    N[f"panukb_{r['variant']}_{r['enzyme']}"] = {
        "beta": b, "beta_4": round(b, 4), "se": se, "se_4": round(se, 4), "z": float(r["z"]), "z_2": round(float(r["z"]), 2),
        "p": float(r["p"]), "p_2": round(float(r["p"]), 2), "lo_3": round(float(r["lo"]), 3), "hi_3": round(float(r["hi"]), 3)}
# other ancestry groups and the cross-ancestry meta-analysis of Pan-UK Biobank (AST, ALT) at rs4072797
for r in read_tsv(RES / "panukb_ancestry.tsv"):
    if r["variant"] == "rs4072797" and r["enzyme"] in ("AST", "ALT") and r["group"] in ("meta", "AFR"):
        b, p = float(r["beta"]), float(r["p"])
        N[f"panukb_{r['group'].lower()}_rs4072797_{r['enzyme']}"] = {
            "beta": b, "beta_3": round(b, 3), "p": p, "p_2": round(p, 2), "p_2sig": float(f"{p:.2g}"),
            "af": float(r["af"]), "af_2": round(float(r["af"]), 2)}
af = float([r for r in pan if r["variant"] == "rs4072797"][0]["af_eur"])
N["panukb_af_eur_rs4072797"] = round(af, 4)
N["carrier_fraction_eur"] = 1 - (1 - af) ** 2
N["carrier_pct_eur_0"] = round(100 * N["carrier_fraction_eur"])
N["carrier_pct_eur_1"] = round(100 * N["carrier_fraction_eur"], 1)
bound = max(max(abs(float(r["lo"])), abs(float(r["hi"]))) for r in pan
            if r["variant"] == "rs4072797" and r["enzyme"] in ("AST", "ALT"))
N["panukb_ast_alt_ci_bound"] = bound
N["panukb_ast_alt_ci_bound_3"] = round(bound, 3)
N["panukb_ast_alt_ci_bound_ceil3"] = math.ceil(bound * 1000) / 1000   # "exclude effects larger than ..." rounds up
N["ldh_to_ast_alt_bound_ratio"] = abs(N["cat_iceland_ldh"]["beta"]) / bound
N["ldh_to_ast_alt_bound_ratio_0"] = round(N["ldh_to_ast_alt_bound_ratio"])
pair = {(r["variant"], r["population"]): r for r in hld if r["source"] == "pairwise"}
N["ld_rs4072797_rs76502535"] = {k: float(pair[("rs76502535", "EUR")][k]) for k in ("r2", "d_prime")}
# the AASK (African American) and Korean leads in their own ancestry
aask = [pair[(v, "AFR")] for v in ("rs117950871", "rs4075106", "rs76502535", "rs12300843")]
N["ld_aask_afr"] = {"r2_min": min(float(r["r2"]) for r in aask), "r2_max": max(float(r["r2"]) for r in aask),
                    "d_prime_min": min(float(r["d_prime"]) for r in aask)}
N["ld_korea_eas"] = {k: float(pair[("rs7973752", "EAS")][k]) for k in ("r2", "d_prime")}
N["sord_over_gpi_olink"] = round(N["olink_rs4072797_SORD"]["beta"] / N["olink_rs4072797_GPI"]["beta"], 2)
N["ages_gpi_over_olink_gpi"] = round(N["cat_ages_gpi"]["beta"] / N["olink_rs76502535_GPI"]["beta"], 1)
N["z_gws"] = round(z_from_p(5e-8), 2)

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
    f.write("\n")
print(json.dumps({k: N[k] for k in ("olink_n_lowered_gws", "olink_n_raised_gws", "catalog_loya_proteins",
                                    "carrier_pct_eur_1", "panukb_ast_alt_ci_bound_3", "ldh_to_ast_alt_bound_ratio_0",
                                    "ages_gpi_over_olink_gpi")}, indent=1))
