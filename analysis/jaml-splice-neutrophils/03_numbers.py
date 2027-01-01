"""Collect every number shown on the page into numbers.json: raw values from the result tables and the rounded
values used in the text."""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, R119H, RES, SPLICE  # noqa: E402

bur = pd.read_csv(RES / "ukb_burden.tsv", sep="\t", dtype={"phenocode": str})
var = pd.read_csv(RES / "ukb_plof_variants.tsv", sep="\t")
iv = pd.read_csv(RES / "ukb_ivw.tsv", sep="\t")
nm = pd.read_csv(RES / "ukb_named_variants.tsv", sep="\t").set_index("variant_id")
mvp = pd.read_csv(RES / "mvp.tsv", sep="\t")
fg = pd.read_csv(RES / "finngen.tsv", sep="\t")
ann = pd.read_csv(RES / "allele_annotation.tsv", sep="\t").set_index("rsid")
ex = pd.read_csv(RES / "jaml_exons.tsv", sep="\t").set_index("exon")
hpa = pd.read_csv(RES / "hpa_blood_lineage.tsv", sep="\t").set_index("lineage")
uf = pd.read_csv(RES / "uniprot_features.tsv", sep="\t")
cov = pd.read_csv(RES / "finngen_coverage.tsv", sep="\t", dtype={"fg_pheno": str}).set_index("fg_pheno")
bsc = pd.read_csv(RES / "burden_scaling.tsv", sep="\t").iloc[0]


def sig(x, n=2):
    if x == 0 or not math.isfinite(x):
        return x
    return float(f"{x:.{n - 1}e}")


def r(x, d):
    return round(float(x), d)


def ivrow(trait, subset):
    s = iv[(iv.trait == trait) & (iv.subset == subset)]
    if len(s) != 1:
        raise RuntimeError(f"missing {trait} {subset}")
    return s.iloc[0]


N = {}
# ------------------------------------------------------------------ UK Biobank burden
keys = {"30140": "neut", "30000": "wbc", "30120": "lymph", "30130": "mono", "30150": "eos", "30200": "neut_pct",
        "30180": "lymph_pct", "30190": "mono_pct", "30080": "plt", "30020": "hb", "30710": "crp"}
N["ukb_burden_plof"] = {}
for code, k in keys.items():
    x = bur[(bur["mask"] == "pLoF") & (bur.phenocode == code)].iloc[0]
    N["ukb_burden_plof"][k] = {"beta": float(x.beta_burden), "beta_4dp": r(x.beta_burden, 4), "p": float(x.p_burden),
                               "p_2s": sig(x.p_burden), "z": float(x.z_burden), "z_2dp": r(x.z_burden, 2)}
N["ukb_burden_missense_lc"] = {}
for code, k in (("30140", "neut"), ("30000", "wbc")):
    x = bur[(bur["mask"] == "missense|LC") & (bur.phenocode == code)].iloc[0]
    N["ukb_burden_missense_lc"][k] = {"beta": float(x.beta_burden), "beta_4dp": r(x.beta_burden, 4),
                                      "p": float(x.p_burden), "p_2s": sig(x.p_burden), "z": float(x.z_burden),
                                      "n_variants": int(x.n_variants_tested)}

# ------------------------------------------------------------------ variants
sp = nm.loc[SPLICE]
rh = nm.loc[R119H]
tot = float(var.AC.sum())
N["ukb_variants"] = {
    "n_hc_plof_tested": int(len(var)), "sum_allele_count": tot, "sum_allele_count_int": int(round(tot)),
    # summed allele count over 2N chromosomes: the cumulative allele frequency of the tested variants
    "cum_allele_freq_pct": float(100 * tot / (sp.AC_neut / sp.AF_neut)),
    "cum_allele_freq_pct_2dp": r(100 * tot / (sp.AC_neut / sp.AF_neut), 2),
    "n_neut": int(round(sp.AC_neut / (2 * sp.AF_neut))),
    "splice_allele_count": float(sp.AC_neut), "splice_allele_count_int": int(round(sp.AC_neut)),
    "splice_share_pct": float(100 * sp.AC_neut / tot), "splice_share_pct_1dp": r(100 * sp.AC_neut / tot, 1),
    "splice_share_pct_0dp": r(100 * sp.AC_neut / tot, 0),
    "splice_alt_freq_pct": float(100 * sp.AF_neut), "splice_alt_freq_pct_2dp": r(100 * sp.AF_neut, 2),
    "n_other_variants": int(len(var) - 1), "other_alleles": float(tot - sp.AC_neut),
    "other_alleles_int": int(round(tot - sp.AC_neut)),
}
N["splice_ukb"] = {"neut_beta": float(sp.beta_neut), "neut_beta_2dp": r(sp.beta_neut, 2),
                   "neut_beta_3dp": r(sp.beta_neut, 3), "neut_se": float(sp.se_neut), "neut_p": float(sp.p_neut),
                   "neut_p_2s": sig(sp.p_neut), "neut_p_3s": sig(sp.p_neut, 3),
                   "wbc_beta": float(sp.beta_wbc), "wbc_beta_2dp": r(sp.beta_wbc, 2), "wbc_p": float(sp.p_wbc),
                   "wbc_p_2s": sig(sp.p_wbc), "hgvsc": str(sp.hgvsc).split(":")[-1], "lof": sp.lof}
N["r119h_ukb"] = {"neut_beta": float(rh.beta_neut), "neut_beta_2dp": r(rh.beta_neut, 2),
                  "neut_beta_3dp": r(rh.beta_neut, 3), "neut_se": float(rh.se_neut), "neut_p": float(rh.p_neut),
                  "neut_p_2s": sig(rh.p_neut), "wbc_beta": float(rh.beta_wbc), "wbc_beta_2dp": r(rh.beta_wbc, 2),
                  "alt_freq_pct": float(100 * rh.AF_neut), "alt_freq_pct_2dp": r(100 * rh.AF_neut, 2)}
N["ukb_ivw"] = {}
for t in ("neut", "wbc"):
    N["ukb_ivw"][t] = {}
    for s in ("all", "splice_only", "without_splice", "AC3plus", "AC3plus_minus_top"):
        x = ivrow(t, s)
        N["ukb_ivw"][t][s] = {"n_variants": int(x.n_variants), "sum_AC": float(x.sum_AC),
                              "sum_AC_int": int(round(x.sum_AC)), "beta": float(x.beta), "beta_2dp": r(x.beta, 2),
                              "se": float(x.se), "ci95_2dp": [r(x.beta - 1.96 * x.se, 2), r(x.beta + 1.96 * x.se, 2)],
                              "z": float(x.z), "z_2dp": r(x.z, 2), "p_two_sided": float(x.p_two_sided),
                              "p_two_sided_2dp": r(x.p_two_sided, 2), "p_one_sided_lower": float(x.p_one_sided_lower),
                              "p_one_sided_lower_2dp": r(x.p_one_sided_lower, 2)}

# ------------------------------------------------------------------ MVP
N["mvp"] = {}
for (gcst, rs), x in mvp.set_index(["gcst", "rsid"]).iterrows():
    k = ("splice" if rs == "rs141143931" else "r119h") + "_" + x.statistic
    N["mvp"][k] = {"gcst": gcst, "beta": float(x.beta), "beta_3dp": r(x.beta, 3), "beta_2dp": r(x.beta, 2),
                   "se": float(x.se), "se_3dp": r(x.se, 3), "z": float(x.z), "z_2dp": r(x.z, 2), "p": float(x.p),
                   "p_2s": sig(x.p), "p_3s": sig(x.p, 3), "p_one_sided": float(x.p_one_sided_ukb_direction),
                   "p_one_sided_2s": sig(x.p_one_sided_ukb_direction), "n": int(x.n),
                   "alt_freq_pct": float(100 * x.alt_freq), "alt_freq_pct_2dp": r(100 * x.alt_freq, 2),
                   "imputation_r2": float(x.imputation_r2), "imputation_r2_2dp": r(x.imputation_r2, 2),
                   "expected_z_half": float(x.expected_z_half), "expected_z_half_2dp": r(x.expected_z_half, 2)}

# ------------------------------------------------------------------ FinnGen
N["finngen"] = {}
for _, x in fg.iterrows():
    k = {"rs141143931": "splice", "rs143034248": "r119h", "rs776782688": "frameshift"}[x.rsid] + "_" + x.trait
    d = {"present": bool(x.present)}
    if x.present:
        d.update({"beta": float(x.beta), "se": float(x.se), "z": float(x.z), "z_2dp": r(x.z, 2), "p": float(x.p),
                  "af_pct": float(100 * x.af), "af_pct_2dp": r(100 * x.af, 2)})
        if pd.notna(x.get("expected_z_half_burden")):
            d["expected_z_half"] = float(x.expected_z_half_burden)
            d["expected_z_half_2dp"] = r(x.expected_z_half_burden, 2)
    N["finngen"][k] = d

N["burden_scaling"] = {"splice_over_burden_neut": float(bsc.ratio), "splice_over_burden_neut_1dp": r(bsc.ratio, 1),
                       "factor_used": int(bsc.factor_used)}

# ------------------------------------------------------------------ annotation and gnomAD
N["alleles"] = {}
for rs, x in ann.iterrows():
    N["alleles"][rs] = {"hgvsc": str(x.hgvsc).split(":")[-1], "hgvsp": str(x.hgvsp).split(":")[-1] if pd.notna(x.hgvsp) else "",
                        "lof": x.lof if pd.notna(x.lof) else "", "lof_filter": x.lof_filter if pd.notna(x.lof_filter) else "",
                        "gnomad_exome_fin": float(x.gnomade_fin), "gnomad_exome_nfe": float(x.gnomade_nfe),
                        "gnomad_exome_fin_pct": float(100 * x.gnomade_fin), "gnomad_exome_nfe_pct": float(100 * x.gnomade_nfe),
                        "fin_over_nfe": float(x.gnomade_fin / x.gnomade_nfe),
                        "nfe_over_fin": float(x.gnomade_nfe / x.gnomade_fin)}
N["alleles"]["rs141143931"]["nfe_over_fin_int"] = int(round(N["alleles"]["rs141143931"]["nfe_over_fin"]))
N["alleles"]["rs776782688"]["fin_over_nfe_int"] = int(round(N["alleles"]["rs776782688"]["fin_over_nfe"]))
e9, e10 = ex.loc[9], ex.loc[10]
N["transcript"] = {"id": e9.transcript, "protein_length": int(e9.protein_length), "n_exons": int(len(ex)),
                   "exon9_length": int(e9.length), "exon9_codons": [int(e9.codon_first), int(e9.codon_last)],
                   "exon9_codon_count": int(e9.length // 3), "exon9_in_frame": bool(e9.in_frame_if_skipped),
                   "last_exon": int(len(ex))}
N["finngen"]["rows_within_1kb_of_splice_neut"] = int(cov.loc["3013650", "n_rows_within_1kb_of_splice"])
N["uniprot"] = {}
for _, f in uf.iterrows():
    N["uniprot"][f.note.replace(" ", "_").replace("-", "_").lower()] = [int(f.start), int(f.end)]
N["uniprot"]["length"] = int(uf.length.iloc[0])
cyt = N["uniprot"]["cytoplasmic"]
N["transcript"]["exon9_in_cytoplasmic_domain"] = bool(cyt[0] <= N["transcript"]["exon9_codons"][0]
                                                      and N["transcript"]["exon9_codons"][1] <= cyt[1])
N["transcript"]["exon9_pct_of_cytoplasmic_tail"] = float(100 * N["transcript"]["exon9_codon_count"] / (cyt[1] - cyt[0] + 1))
N["hpa"] = {k: float(v) for k, v in hpa.nTPM.items()}
N["hpa"]["granulocytes_0dp"] = r(hpa.loc["granulocytes", "nTPM"], 0)
N["hpa"]["specificity"] = str(hpa.specificity.iloc[0])
out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(f"wrote {out}")
