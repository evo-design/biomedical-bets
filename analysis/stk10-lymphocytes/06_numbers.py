"""Collect every number shown on the page into analysis/stk10-lymphocytes/numbers.json (values from results/)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES, STK10_LEN


def J(name):
    return json.load(open(RES / name))


ukb = J("ukb_allelic_series.json")
bur = pd.read_csv(RES / "ukb_burden_blood_traits.tsv", sep="\t", dtype={"phenocode": str}).set_index("phenocode")
fin = J("finngen_frameshift.json")
inf = J("finngen_r13_infections.json")
gh = J("gh_stk10.json")
bbj = J("bbj_stk10.json")
pool = J("outside_ukb_pooled.json")
blood = J("impc_blood.json")
anim = J("impc_blood_animals.json")
spl = pd.read_csv(RES / "impc_spleen.tsv", sep="\t").set_index("population")
splj = J("impc_spleen.json")
drugs = J("drugs_stk10.json")


def r(x, d):
    return float(np.round(x, d))


N = {"protein_length": STK10_LEN}
# ---------------------------------------------------------------- UK Biobank (Genebass)
N["ukb"] = dict(
    burden_beta_lymph=r(bur.loc["30120", "BETA_Burden"], 4), burden_p_lymph=float(bur.loc["30120", "Pvalue_Burden"]),
    burden_p_lymph_pct=float(bur.loc["30180", "Pvalue_Burden"]),
    burden_p_wbc=r(bur.loc["30000", "Pvalue_Burden"], 2), burden_p_neut=r(bur.loc["30140", "Pvalue_Burden"], 2),
    burden_beta_neut=r(bur.loc["30140", "BETA_Burden"], 4),
    burden_p_mono=r(bur.loc["30130", "Pvalue_Burden"], 2), burden_p_eos=r(bur.loc["30150", "Pvalue_Burden"], 2),
    burden_p_baso=r(bur.loc["30160", "Pvalue_Burden"], 2), burden_p_neut_pct=float(bur.loc["30200", "Pvalue_Burden"]),
    burden_total_variants=int(bur.loc["30120", "total_variants"]),
    n_hc_variants=ukb["n_hc_assoc"], total_alleles=int(round(ukb["total_ac"])),
    n_ac3=ukb["n_ac3"], neg_p05_ac3=ukb["neg_p05_ac3"], pos_p05_ac3=ukb["pos_p05_ac3"],
    neg_p05_all=ukb["neg_p05_all"], pos_p05_all=ukb["pos_p05_all"],
    neg_any_ac3=ukb["neg_any_ac3"],
    ivw_all_beta=r(ukb["ivw_all"]["beta"], 3), ivw_all_se=r(ukb["ivw_all"]["se"], 3), ivw_all_p=ukb["ivw_all"]["p_two_sided"],
    ivw_ac3_beta=r(ukb["ivw_ac3"]["beta"], 3),
    lto_beta=r(ukb["ivw_ac3_leave_top_out"]["beta"], 3), lto_n=ukb["ivw_ac3_leave_top_out"]["n"],
    lto_p_one_sided=ukb["ivw_ac3_leave_top_out"]["p_one_sided_neg"],
    top_variant_ac=int(ukb["top_variant"]["AC"]), top_variant_beta=r(ukb["top_variant"]["beta"], 2),
    opposite_ac=int(ukb["opposite_variants"][0]["AC"]), opposite_p=r(ukb["opposite_variants"][0]["p"], 3),
    fs_ukb_ac=int(ukb["finngen_frameshift_in_ukb"]["AC"]), fs_ukb_beta=r(ukb["finngen_frameshift_in_ukb"]["beta"], 2),
    fs_ukb_p=r(ukb["finngen_frameshift_in_ukb"]["p"], 2),
)
# ---------------------------------------------------------------- FinnGen
lc, lp = fin["lymphocyte_count"], fin["lymphocyte_pct"]
N["finngen"] = dict(
    beta=r(lc["beta"], 3), se=r(lc["se"], 3), p_one_sided=lc["p_one_sided_neg"], p_two_sided=lc["p_two_sided"],
    af_pct=r(100 * lc["af"], 2), protein_pos=fin["vep"]["protein_start"],
    pct_beta=r(lp["beta"], 3), pct_se=r(lp["se"], 3), pct_p_one_sided=r(lp["p_one_sided_neg"], 4),
    n_window=lc["n_window"], ratio_to_ukb=r(lc["beta"] / ukb["ivw_all"]["beta"], 2),
    ld_r2=r(fin["ld_top"]["r2"], 3), lead_p=fin["window_lead"]["p"],
    n_r13_lof_variants=len(fin["r13_lof_variants_STK10"]),
)
N["infections"] = dict(
    n_endpoints=inf["n_infection"], n_endpoints_all=inf["n_endpoints_r13"], bonferroni=inf["bonferroni"],
    n_below=inf["n_below_bonf"], min_p=r(inf["min_p"], 4),
    zoster_or=r(inf["AB1_ZOSTER"]["OR"], 2), zoster_lo=r(inf["AB1_ZOSTER"]["lo"], 2), zoster_hi=r(inf["AB1_ZOSTER"]["hi"], 2),
    zoster_p=r(inf["AB1_ZOSTER"]["p"], 2),
    pneumonia_or=r(inf["J10_PNEUMONIA"]["OR"], 2), pneumonia_lo=r(inf["J10_PNEUMONIA"]["lo"], 2),
    pneumonia_hi=r(inf["J10_PNEUMONIA"]["hi"], 2), pneumonia_p=r(inf["J10_PNEUMONIA"]["p"], 2),
    hsv_or=r(inf["AB1_HERPES_SIMPLEX_WIDE"]["OR"], 2), hsv_p=r(inf["AB1_HERPES_SIMPLEX_WIDE"]["p"], 3),
)
inft = pd.read_csv(RES / "finngen_r13_infections.tsv", sep="\t").set_index("PHENO")
assert inft.index.is_unique and len(inft) == inf["n_infection"]
N["infections"].update(
    n_nominal=int((inft.p < 0.05).sum()), min_p_or=r(inft.at[inf["min_p_pheno"], "OR"], 1),
    hsv_narrow_or=r(inft.at["AB1_HERPES_SIMPLEX", "OR"], 2), hsv_narrow_p=r(inft.at["AB1_HERPES_SIMPLEX", "p"], 2),
)
# ---------------------------------------------------------------- Genes & Health, BioBank Japan
N["gh"] = dict(
    n=gh["n_samples"], n_hc=gh["n_hc"], ivw3_beta=r(gh["hc_ivw_as_annotated"]["beta"], 3), ivw3_se=r(gh["hc_ivw_as_annotated"]["se"], 3),
    ivw3_p=r(gh["hc_ivw_as_annotated"]["p_one_sided_neg"], 3),
    pcsk9_beta=r(gh["pcsk9_ldl"]["beta"], 2), pcsk9_p=gh["pcsk9_ldl"]["p_one_sided_neg"],
    pair_beta=r(gh["pair"]["beta"], 2), pair_se=r(gh["pair"]["se"], 2), pair_wbc_beta=r(gh["pair_wbc"]["beta"], 2),
    pair_neut_beta=r(gh["pair_neutrophil"]["beta"], 2),
    clean_beta=r(gh["clean"]["beta"], 3), clean_se=r(gh["clean"]["se"], 3), clean_p=r(gh["clean"]["p_one_sided_neg"], 2),
    clean_pos=gh["clean"]["protein_start"], haplotype_start=gh["pair_haplotype"]["start"], haplotype_end=gh["pair_haplotype"]["end"],
)
b = bbj["hc"][0]
N["bbj"] = dict(beta=r(b["beta"], 3), se=r(b["se"], 3), p=b["p"], pos=b["protein_start"], n=bbj["n_samples"])
N["outside_pooled"] = dict(two_new_beta=r(pool["two_new_alleles"]["beta"], 3), two_new_se=r(pool["two_new_alleles"]["se"], 3))
# ---------------------------------------------------------------- IMPC
lyc = blood["lymphocyte_count"]
N["impc"] = dict(
    lymph_est=r(lyc["estimate"], 2), lymph_p=lyc["p"], lymph_f_ctrl=r(lyc["f_ctrl"], 2), lymph_f_mut=r(lyc["f_mut"], 2),
    lymph_m_ctrl=r(lyc["m_ctrl"], 2), lymph_m_mut=r(lyc["m_mut"], 2),
    lymph_f_drop_pct=r(-100 * lyc["f_change"], 0), lymph_m_drop_pct=r(-100 * lyc["m_change"], 0),
    n_f_mut=lyc["n_f_mut"], n_m_mut=lyc["n_m_mut"], n_f_ctrl=lyc["n_f_ctrl"], n_m_ctrl=lyc["n_m_ctrl"],
    diff_est=r(blood["lymphocyte_pct"]["estimate"], 1), diff_p=blood["lymphocyte_pct"]["p"],
    wbc_est=r(blood["wbc"]["estimate"], 2), wbc_p=blood["wbc"]["p"],
    neut_p=r(blood["neutrophil_count"]["p"], 2), mono_p=r(blood["monocyte_count"]["p"], 2),
    neut_f_ctrl=r(blood["neutrophil_count"]["f_ctrl"], 2), neut_f_mut=r(blood["neutrophil_count"]["f_mut"], 2),
    neut_m_ctrl=r(blood["neutrophil_count"]["m_ctrl"], 2), neut_m_mut=r(blood["neutrophil_count"]["m_mut"], 2),
    blood_ratio_f=r(lyc["f_mut"] / lyc["f_ctrl"], 2), blood_ratio_m=r(lyc["m_mut"] / lyc["m_ctrl"], 2),
    spleen_t_f=r(spl.loc["T cells", "f_ratio"], 2), spleen_t_m=r(spl.loc["T cells", "m_ratio"], 2),
    spleen_b_f=r(spl.loc["B cells", "f_ratio"], 2), spleen_b_m=r(spl.loc["B cells", "m_ratio"], 2),
    spleen_cd4_f=r(spl.loc["CD4 T cells", "f_ratio"], 2), spleen_cd4_m=r(spl.loc["CD4 T cells", "m_ratio"], 2),
    spleen_effcd8_f=r(spl.loc["Effector CD8+ T cells", "f_ratio"], 2), spleen_effcd8_m=r(spl.loc["Effector CD8+ T cells", "m_ratio"], 2),
    spleen_naivecd8_f=r(spl.loc["Naïve CD8+ T cells", "f_ratio"], 2), spleen_naivecd8_m=r(spl.loc["Naïve CD8+ T cells", "m_ratio"], 2),
    spleen_t_pct_p=r(spl.loc["T cells", "pct_p"], 2), spleen_effcd8_pct_p=r(spl.loc["Effector CD8+ T cells", "pct_p"], 3),
    spleen_nk_pct_p=r(spl.loc["NK cells", "pct_p"], 3),
    spleen_n_f=int(spl.loc["T cells", "n_f_mut"]), spleen_n_m=int(spl.loc["T cells", "n_m_mut"]),
    imm_processed=splj["n_imm_processed"], imm_total=splj["n_imm_parameters"], imm_p05=splj["n_imm_p05"],
    spleen_weight_p=r(splj["spleen_weight_p"], 2),
)
# ---------------------------------------------------------------- drugs
N["drugs"] = dict(
    n_davis_strong=drugs["n_davis_strong"], n_approved_davis=drugs["n_approved_davis"],
    n_approved_klaeger=drugs["n_approved_klaeger"], n_approved_both=drugs["n_approved_both"], n_klaeger_strong=drugs["n_klaeger_strong"],
    klaeger_lowest_kd=drugs["klaeger_lowest"]["kd"],
    **{f"davis_{d['name']}": d["kd_davis"] for d in drugs["davis_strong"]},
    **{f"klaeger_{d['name']}": d["kd_klaeger"] for d in drugs["davis_strong"] if d["kd_klaeger"] is not None},
)
with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
