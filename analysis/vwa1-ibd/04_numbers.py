"""Step 4: collect every number shown on the page into numbers.json (from results/ only).

Values are stored unrounded unless a derived or rounded quantity is displayed (rounding is done here, in code).
"""
import json
import re

from common import HERE, RES, write_json

coloc = json.loads((RES / "coloc.json").read_text())
inst = json.loads((RES / "instruments.json").read_text())
zhu = json.loads((RES / "zhu2025.json").read_text())
cs = coloc["cs"]
vc, mc = cs["vwa1_coloc"], cs["mxra8_coloc"]
I = inst["vwa1_instruments"]
N = {}

# ---------------------------------------------------------------- sample sizes (written by 01_coloc.py)
SR = json.loads((RES / "study_records.json").read_text())
for k in ["finngen_ibd_cases", "finngen_ibd_controls", "panukbb_555_cases_eur", "panukbb_555_controls_eur",
          "panukbb_555_description"]:
    N[k] = SR[k]
for g, v in SR["gwascat_sample"].items():
    N[f"gwascat_{g}_sample"] = v


def sample_count(acc, label):
    """The count before `label` in the GWAS Catalog initial-sample description of study `acc`."""
    s = N[f"gwascat_{acc}_sample"]
    m = re.findall(r"([\d,]+) " + re.escape(label), s)
    if len(m) != 1:
        raise RuntimeError(f"{acc}: expected one '{label}' count in the GWAS Catalog record '{s}'")
    return int(m[0].replace(",", ""))


N["loya_n"] = sample_count("GCST90471061", "European ancestry individuals")
N["shigesi_cases"] = sample_count("GCST90558090", "European ancestry cases")
N["shigesi_controls"] = sample_count("GCST90558090", "European ancestry controls")
N["liu_cases_total"] = (sample_count("GCST90292538", "East Asian ancestry cases")
                        + sample_count("GCST90292538", "European ancestry cases"))
N["fenland_n"] = sample_count("GCST90019464", "European ancestry individuals")
N["ages_n"] = sample_count("GCST90089386", "Icelandic ancestry individuals")
N["ukbppp_vwa1_n_ot"] = SR["ukbppp_vwa1_n_ot"]
N["ot_release"] = SR["ot_release"]

# ---------------------------------------------------------------- colocalisation
N["n_vwa1_cis_sets"] = cs["n_vwa1_cis_sets"]
N["n_vwa1_sets_all"] = cs["n_vwa1_sets_all"]
N["n_mxra8_cis_sets"] = cs["n_mxra8_cis_sets"]
N["coloc_vwa1"] = vc
N["coloc_mxra8"] = mc
N["coloc_vwa1_rank_by_p"] = cs["vwa1_coloc_rank_by_p"]
N["ot_coloc_rows"] = coloc["ot_coloc_rows_finngen_ibd"]
N["marginal"] = coloc["marginal"]
N["finngen_lead"] = coloc["finngen_lead"]
N["coloc_vwa1_or_per_unit"] = round(2.718281828459045 ** vc["wald"], 1)

# ---------------------------------------------------------------- instruments and tests
N["instruments"] = I
N["zdiff_post"] = inst["zdiff_post"]
N["zdiff_marg"] = inst["zdiff_marg"]
N["strong_abs_z_min"] = inst["strong_abs_z_min"]
N["strong_abs_z_max"] = inst["strong_abs_z_max"]
N["strong_n_inconsistent"] = inst["strong_n_inconsistent"]
N["strong_n_tests"] = inst["strong_n_tests"]
N["weak_abs_z_min"] = inst["weak_abs_z_min"]
N["weak_abs_z_max"] = inst["weak_abs_z_max"]
N["marg_abs_z_min"] = inst["marg_abs_z_min"]
N["marg_abs_z_max"] = inst["marg_abs_z_max"]
N["fixed_ratio_abs_z_strong_min"] = inst["fixed_ratio_abs_z_strong_min"]
N["fixed_ratio_abs_z_strong_max"] = inst["fixed_ratio_abs_z_strong_max"]
# second-order sensitivity: errors of the pQTL effects included (fine-mapped: approximated from each lead's P value)
for k in ["strong2_abs_z_min", "strong2_abs_z_max", "strong2_n_beyond3", "strong2_n_beyond2", "weak2_abs_z_min",
          "weak2_abs_z_max", "marg2_abs_z_min", "marg2_abs_z_max", "lead_rel_post", "lead_se2_post_finngen"]:
    N[k] = inst[k]
N["lead_rel_post_pct"] = round(100 * inst["lead_rel_post"])
N["ivw2_finngen_all"] = inst["ivw2_finngen_all"]
N["ivw_finngen_all"] = inst["ivw_finngen_all"]
N["ivw_finngen_without_coloc"] = inst["ivw_finngen_without_coloc"]
N["vep"] = inst["vep"]
N["mxra8_contrast"] = inst["mxra8_contrast"]
s1, s2 = I["rs115503338"], I["rs35564873"]
N["fold_strong_vs_coloc"] = round(min(s1["fold_vs_coloc_post"], s2["fold_vs_coloc_post"]), 1)
N["fold_strong_vs_coloc_max"] = round(max(s1["fold_vs_coloc_post"], s2["fold_vs_coloc_post"]), 1)
N["strong_marg_abs_z_range"] = [round(abs(s2["z_marg_vwa1"])), round(abs(s1["z_marg_vwa1"]))]
N["n_ibd_datasets"] = 4

# ---------------------------------------------------------------- Zhu et al. 2025 supplement
N["zhu_t24_vwa1"] = zhu["t24_vwa1"]
N["zhu_t25_vwa1"] = zhu["t25_vwa1"]
N["zhu_t25_nine"] = zhu["t25_nine"]
for k in ["t24_n_rows", "t25_n_rows", "t25_nine_n", "t25_nine_z_ibd_min", "t25_nine_z_ibd_max",
          "t25_nine_max_bound_eq", "t25_nine_max_bound_default", "t25_nine_n_labf_negative", "t25_min_snp_pp_h4",
          "t25_n_abs_z_ibd_below_1.96", "t25_n_bound_eq_below_0.5", "crossref_has_correction"]:
    N[f"zhu_{k}"] = zhu[k]
N["zhu_nine_other_bound_eq_max"] = max(v["bound_eq"] for g, v in zhu["t25_nine"].items() if g != "VWA1")
N["zhu_nine_other_z_ibd_min"] = min(v["z_ibd"] for g, v in zhu["t25_nine"].items() if g != "VWA1")
N["zhu_nine_other_z_ibd_max"] = max(v["z_ibd"] for g, v in zhu["t25_nine"].items() if g != "VWA1")
N["zhu_nine_other_n_below_0.1"] = sum(v["bound_eq"] < 0.1 for g, v in zhu["t25_nine"].items() if g != "VWA1")
N["zhu_access_date"] = "2026-12-25"
write_json(N, HERE / "numbers.json")
print(f"numbers.json: {len(N)} top-level entries")
