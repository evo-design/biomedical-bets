"""Collect every number shown on the page into numbers.json: raw values from the result tables and the rounded
values used in the text."""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, RES  # noqa: E402

bur = pd.read_csv(RES / "ukb_burden.tsv", sep="\t", dtype={"phenocode": str}).set_index("phenocode")
var = pd.read_csv(RES / "ukb_plof_variants.tsv", sep="\t")
iv = pd.read_csv(RES / "ukb_ivw_subsets.tsv", sep="\t").fillna({"top_variant_removed": ""})
fgv = pd.read_csv(RES / "finngen_sbno2_variants.tsv", sep="\t")
fgi = pd.read_csv(RES / "finngen_sbno2_ivw.tsv", sep="\t").set_index("trait")
nul = pd.read_csv(RES / "finngen_wbc_null_summary.tsv", sep="\t").iloc[0]
lam = pd.read_csv(RES / "ukb_gene_lambda.tsv", sep="\t").iloc[0]


def sig(x, n=2):
    """Round to n significant digits (P values written as m x 10^e)."""
    if x == 0 or not math.isfinite(x):
        return x
    return float(f"{x:.{n - 1}e}")


def r(x, d):
    return round(float(x), d)


def sub(trait, subset):
    s = iv[(iv.trait == trait) & (iv.subset == subset)]
    if len(s) != 1:
        raise RuntimeError(f"missing IVW subset {trait} {subset}")
    return s.iloc[0]


N = {}
# ------------------------------------------------------------------ UK Biobank burden (Genebass)
traits = {"30000": "wbc", "30140": "neut", "30120": "lymph", "30130": "mono", "30150": "eos", "30080": "plt",
          "30010": "rbc", "30020": "hb", "30040": "mcv", "30710": "crp", "30200": "neut_pct", "30180": "lymph_pct",
          "30190": "mono_pct"}
N["ukb_burden"] = {}
for code, k in traits.items():
    row = bur.loc[code]
    N["ukb_burden"][k] = {"beta_burden": float(row.beta_burden), "p": float(row.p_burden), "p_2s": sig(row.p_burden),
                          "z": float(row.z_burden), "z_1dp": r(row.z_burden, 1), "z_2dp": r(row.z_burden, 2)}
N["ukb_variants"] = {
    "n_hc_plof_tested": int(len(var)), "sum_allele_count": float(var.AC.sum()),
    "sum_allele_count_int": int(round(var.AC.sum())),
    "n_wbc": int(var.n_wbc.max()),
    "carrier_frequency_pct": float(100 * var.AC.sum() / var.n_wbc.max()),
    "carrier_frequency_pct_2dp": r(100 * var.AC.sum() / var.n_wbc.max(), 2),
    "one_in_n_people": int(round(var.n_wbc.max() / var.AC.sum(), -2)),
    "n_singleton_variants": int((var.AC.round() <= 1).sum()),
    "n_recurrent_variants": int((var.AC.round() >= 2).sum()),
    "n_ac3_variants": int((var.AC.round() >= 3).sum()),
    "recurrent_alleles": float(var[var.AC.round() >= 2].AC.sum()),
    "recurrent_alleles_int": int(round(var[var.AC.round() >= 2].AC.sum())),
    "max_allele_count": int(round(var.AC.max())),
    "n_codons": int(var.n_codons.iloc[0]),
    "n_variants_burden": int(bur.loc["30000", "n_variants_tested"]),
}
N["ukb_gene_lambda"] = {"lambda_burden": float(lam.lambda_burden), "lambda_burden_2dp": r(lam.lambda_burden, 2),
                        "lambda_synonymous": float(lam.lambda_burden_synonymous),
                        "lambda_synonymous_2dp": r(lam.lambda_burden_synonymous, 2),
                        "n_genes_qc": int(lam.n_genes_qc), "pct_genes_below": float(lam.pct_genes_below),
                        "pct_genes_below_1dp": r(lam.pct_genes_below, 1)}
top = var.sort_values("p_wbc")
top3 = var[var.AC.round() >= 3].sort_values("p_wbc").iloc[0]
N["ukb_variants"]["top_ac3_variant"] = {"variant_id": top3.variant_id, "hgvsc": str(top3.hgvsc).split(":")[-1],
                                        "consequence": top3.consequence, "allele_count": int(round(top3.AC)),
                                        "beta_wbc": float(top3.beta_wbc), "beta_wbc_2dp": r(top3.beta_wbc, 2),
                                        "p_wbc": float(top3.p_wbc)}
N["ukb_ivw"] = {}
for t in ("wbc", "neut", "lymph"):
    d = {}
    for s in ("all", "AC1", "AC2plus", "AC3plus", "AC3plus_minus_top"):
        x = sub(t, s)
        d[s] = {"n_variants": int(x.n_variants), "sum_AC": float(x.sum_AC), "beta": float(x.beta),
                "beta_2dp": r(x.beta, 2), "se": float(x.se), "ci95_2dp": [r(x.beta - 1.96 * x.se, 2), r(x.beta + 1.96 * x.se, 2)],
                "z": float(x.z), "z_1dp": r(x.z, 1), "z_2dp": r(x.z, 2), "p_one_sided": float(x.p_one_sided),
                "p_one_sided_2s": sig(x.p_one_sided), "n_beta_pos": int(x.n_beta_pos), "n_beta_neg": int(x.n_beta_neg),
                "n_p05_pos": int(x.n_p05_pos), "n_p05_neg": int(x.n_p05_neg)}
    h = sub(t, "AC1_minus_AC2plus")
    d["heterogeneity_AC1_vs_AC2plus"] = {"z": float(h.z), "z_1dp": r(h.z, 1), "p_two_sided": float(h.p_two_sided)}
    N["ukb_ivw"][t] = d
# lymphocyte shrinkage from singletons to recurrent variants
N["ukb_ivw"]["lymph_ratio_recurrent_to_singleton"] = float(sub("lymph", "AC2plus").beta / sub("lymph", "AC1").beta)

# ------------------------------------------------------------------ FinnGen R12 rare missense
w = fgv[fgv.trait == "wbc"]
N["finngen"] = {"n_variants": int(fgi.loc["wbc", "n_variants"]),
                "n_missense": int((w.most_severe == "missense_variant").sum()),
                "maf_range": [float(w.maf.min()), float(w.maf.max())],
                "maf_max_pct_1dp": r(100 * w.maf.max(), 1),
                "sum_maf_pct_2dp": r(100 * w.maf.sum(), 2)}
for t in ("wbc", "neut", "lymph"):
    x = fgi.loc[t]
    N["finngen"][t] = {"beta": float(x.beta), "se": float(x.se), "z": float(x.z), "z_2dp": r(x.z, 2),
                       "z_1dp": r(x.z, 1), "p_one_sided": float(x.p_one_sided), "p_one_sided_2s": sig(x.p_one_sided),
                       "n_p05_pos": int(x.n_p05_pos), "n_p05_neg": int(x.n_p05_neg),
                       "n_beta_pos": int(x.n_beta_pos), "n_beta_neg": int(x.n_beta_neg)}
lead = w.sort_values("pval").iloc[:2]
N["finngen"]["wbc_top2"] = [{"variant": v.variant, "codon": int(v.codon), "beta": float(v.beta), "p": float(v.pval),
                             "p_2s": sig(v.pval), "maf_pct_2dp": r(100 * v.maf, 2)} for v in lead.itertuples()]
# heterogeneity of the FinnGen per-variant estimates (Cochran's Q) and the white-cell pool without its top variants
from scipy.stats import chi2, norm  # noqa: E402


def ivw_q(d):
    wt = 1 / d.sebeta ** 2
    b = float((wt * d.beta).sum() / wt.sum())
    se = float(wt.sum() ** -0.5)
    q = float((wt * (d.beta - b) ** 2).sum())
    return b, se, q, float(chi2.sf(q, len(d) - 1))


for t in ("wbc", "neut", "lymph"):
    _, _, q, pq = ivw_q(fgv[fgv.trait == t])
    N["finngen"][t].update({"cochran_q": q, "cochran_q_1dp": r(q, 1), "cochran_q_p": pq, "cochran_q_p_1s": sig(pq, 1)})
loo = {}
for k, drop in (("minus_top1", lead.codon.iloc[:1].tolist()), ("minus_top2", lead.codon.iloc[:2].tolist())):
    b, se, _, _ = ivw_q(w[~w.codon.isin(drop)])
    loo[k] = {"codons_removed": [int(c) for c in drop], "beta": b, "se": se, "z": b / se, "z_2dp": r(b / se, 2),
              "p_one_sided": float(norm.sf(b / se))}
N["finngen"]["wbc_leave_out"] = loo
ly = fgv[(fgv.trait == "lymph") & (fgv.pval < 0.05) & (fgv.beta < 0)]
N["finngen"]["lymph_nominal_negative_codons"] = [int(c) for c in ly.codon]
N["finngen_null"] = {
    "n_genes": int(nul.n_genes), "lambda_gc": float(nul.lambda_gc), "lambda_gc_2dp": r(nul.lambda_gc, 2),
    "n_genes_z_ge": int(nul.n_genes_z_ge), "emp_p_all": float(nul.emp_p_all), "emp_p_all_3dp": r(nul.emp_p_all, 3),
    "n_matched": int(nul.n_matched), "n_matched_z_ge": int(nul.n_matched_z_ge),
    "emp_p_matched": float(nul.emp_p_matched), "emp_p_matched_3dp": r(nul.emp_p_matched, 3),
    "sd_z_matched": float(nul.sd_z_matched), "sd_z_matched_2dp": r(nul.sd_z_matched, 2),
    "z_over_sd_matched": float(nul.z_over_sd_matched), "z_over_sd_matched_2dp": r(nul.z_over_sd_matched, 2),
    "frac_matched_nominal": float(nul.frac_matched_nominal_one_sided),
    "pct_matched_nominal_1dp": r(100 * nul.frac_matched_nominal_one_sided, 1),
}
out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(f"wrote {out}")
