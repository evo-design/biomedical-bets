#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (reads results/ only)."""
import json

import pandas as pd

from common import AN, PRIMARY, RES, STRICT_AF
from common import LB as LB_MAP

N = {}
rb = pd.read_csv(RES / "robustness.tsv", sep="\t").set_index("analysis")
nl = pd.read_csv(RES / "nulls.tsv", sep="\t").iloc[0]
mc = pd.read_csv(RES / "mask_contrast.tsv", sep="\t")
ct = pd.read_csv(RES / "controls.tsv", sep="\t")
cn = pd.read_csv(RES / "counts.tsv", sep="\t").set_index("item")["value"]
J0 = pd.read_csv(RES / "challenge_pairs.tsv", sep="\t")
LB = pd.read_csv(RES / "lipid_blood_pairs.tsv", sep="\t")


def p2(p):
    return float(f"{p:.2g}")


def put(key, analysis):
    r = rb.loc[analysis]
    N[f"{key}_c"], N[f"{key}_n"] = int(r.concordant), int(r.n)
    N[f"{key}_pct"] = round(100 * r.concordant / r.n, 1)
    N[f"{key}_p"] = p2(r.binom_p)


for key, a in [("ch", f"challenge_{PRIMARY}_p<0.05"), ("ch_p3", f"challenge_{PRIMARY}_p<0.001"),
               ("ch_p4", f"challenge_{PRIMARY}_p<0.0001"), ("ch_adip", "challenge_adiposity_p<0.05"),
               ("ch_gly", "challenge_glycemia_p<0.05"), ("ch_liver", "challenge_liver_p<0.05"),
               ("ch_nopmid", "challenge_no_pmid_only_p<0.05"), ("ch_lit", "challenge_literature_only_p<0.05"),
               ("ch_2geno", "challenge_2plus_genotypes_p<0.05"), ("ch_nohba1c", "challenge_no_hba1c_p<0.05"),
               ("ch_desc", "challenge_descendant_terms_p<0.05"), ("ch_strict", "challenge_strict_terms_p<0.05"),
               ("me", "measured_p<0.05"), ("me_p3", "measured_p<0.001"), ("me_adip", "measured_adiposity_p<0.05"),
               ("me_gly", "measured_glycemia_p<0.05"), ("me_liver", "measured_liver_p<0.05"),
               ("lb", "lb_all_p<0.05"), ("lb_lip", "lb_lipids_p<0.05"), ("lb_blood", "lb_blood_p<0.05"),
               ("lb_p3", "lb_all_p<0.001"), ("lb_lip_p3", "lb_lipids_p<0.001"), ("lb_blood_p3", "lb_blood_p<0.001"),
               ("lb_p4", "lb_all_p<0.0001"), ("ch_gene", "challenge_gene_level_p<0.05"),
               ("lb_gene", "lb_gene_level_p<0.05"), ("ch_gene_p3", "challenge_gene_level_p<0.001"),
               ("lb_gene_p3", "lb_gene_level_p<0.001"), ("ch_sidak", "challenge_sidak_p<0.05"),
               ("s01_ch", f"challenge_{STRICT_AF}_p<0.05"), ("s01_ch_p3", f"challenge_{STRICT_AF}_p<0.001"),
               ("s01_ch_p4", f"challenge_{STRICT_AF}_p<0.0001"), ("s01_lb", f"lb_{STRICT_AF}_p<0.05"),
               ("s01_lb_p3", f"lb_{STRICT_AF}_p<0.001")]:
    put(key, a)
for key, a in [("f_ch_lb", "fisher_challenge_vs_lb_p<0.05"), ("f_ch_lb_p3", "fisher_challenge_vs_lb_p<0.001"),
               ("f_me_lb", "fisher_measured_vs_lb_p<0.05"), ("f_ch_me", "fisher_challenge_vs_measured_p<0.05"),
               ("f_ch_lb_gene", "fisher_challenge_vs_lb_gene_level_p<0.05"),
               ("f_ch_lb_gene_p3", "fisher_challenge_vs_lb_gene_level_p<0.001"),
               ("f_me_lb_p3", "fisher_measured_vs_lb_p<0.001"), ("f_ch_sidak_lb", "fisher_challenge_sidak_vs_lb_p<0.05"),
               ("f_s01_ch_lb", f"fisher_challenge_vs_lb_{STRICT_AF}_p<0.05"),
               ("f_s01_ch_lb_p3", f"fisher_challenge_vs_lb_{STRICT_AF}_p<0.001")]:
    N[f"{key}_or"] = round(float(rb.loc[a, "rate"]), 2)
    N[f"{key}_p"] = p2(rb.loc[a, "binom_p"])

N["perm_mean_pct"] = round(100 * nl.perm_mean, 1)
N["perm_p"] = round(float(nl.perm_p), 2)
N["boot_lo"], N["boot_hi"] = round(float(nl.boot_lo), 2), round(float(nl.boot_hi), 2)
N["boot_lo_pct"], N["boot_hi_pct"] = round(100 * nl.boot_lo), round(100 * nl.boot_hi)
N["nc_ch"], N["nc_lb"] = round(float(nl.noise_corrected_challenge), 2), round(float(nl.noise_corrected_lb), 2)
N["tests_ch"], N["tests_lb"] = int(nl.tests_challenge), int(nl.tests_lb)
N["exp_null_ch"] = round(float(nl.expected_null_pairs_challenge))
N["exp_null_ch_indep"] = round(float(nl.expected_null_pairs_challenge_indep))
N["nc_ch_indep"] = round(float(nl.noise_corrected_challenge_indep), 2)
N["n_perm"] = int(nl.n_perm)

m = mc[mc.p_thr == 0.05].set_index("mask")
m1 = m.loc[[k for k in m.index if k.startswith("M1")]]
N["m1_min_pct"], N["m1_max_pct"] = round(100 * m1.metab_rate.min(), 1), round(100 * m1.metab_rate.max(), 1)
N["m1_fisher_max_p"] = p2(m1.fisher_p_one_sided.max())
m3 = m.loc[[k for k in m.index if k.startswith("M3")]]
N["m3_min_pct"], N["m3_max_pct"] = round(100 * m3.metab_rate.min(), 1), round(100 * m3.metab_rate.max(), 1)
for mk, k in [("M3.01", "m301"), ("M3.1", "m31"), ("M3.001", "m3001"), ("M3.0001", "m30001"),
              ("M3.singleton", "m3single")]:
    r = m.loc[mk]
    N[f"{k}_c"], N[f"{k}_n"] = int(r.metab_conc), int(r.metab_n)
    N[f"{k}_pct"] = round(100 * r.metab_rate, 1)
    N[f"{k}_p"] = p2(r.metab_binom_p)
    N[f"{k}_fisher_p"] = p2(r.fisher_p_one_sided)
for mk, k in [("M3.001", "m3001"), ("M3.1", "m31")]:
    r = mc[(mc["mask"] == mk) & (mc.p_thr == 0.001)].iloc[0]
    N[f"{k}_p3_c"], N[f"{k}_p3_n"] = int(r.metab_conc), int(r.metab_n)
    N[f"{k}_p3_pct"], N[f"{k}_p3_p"] = round(100 * r.metab_rate, 1), p2(r.metab_binom_p)
    N[f"{k}_p3_lb_c"], N[f"{k}_p3_lb_n"] = int(r.lb_conc), int(r.lb_n)
    N[f"{k}_p3_lb_pct"], N[f"{k}_p3_fisher_p"] = round(100 * r.lb_rate, 1), p2(r.fisher_p_one_sided)

# named controls (challenge set)
for g, dom, k in [("MC4R", "adiposity", "mc4r"), ("SLC30A8", "glycemia", "slc30a8"), ("POMC", "adiposity", "pomc"),
                  ("GIPR", "glycemia", "gipr")]:
    r = ct[(ct.human_symbol == g) & (ct.domain == dom) & (ct["set"] == "challenge")].iloc[0]
    N[f"{k}_beta"], N[f"{k}_p"], N[f"{k}_conc"] = round(float(r.beta), 2), p2(r.p), bool(r.conc)

S = J0[J0.p < 0.05]
N["ch_genes"] = int(S.human_symbol.nunique())
N["ch_mouse_protected"] = int((S.mouse_dir == -1).sum())
N["ch_mouse_harmed"] = int((S.mouse_dir == 1).sum())
N["lb_genes"] = int(LB[LB.p < 0.05].human_symbol.nunique())
# agreement split by mouse call (Fig. 1D, E)
for df, k in [(J0, "ch"), (LB, "lb")]:
    T = df[df.p < 0.05]
    for d, name in [(-1, "minus"), (1, "plus")]:
        x = T[T.mouse_dir == d]
        N[f"{k}_{name}_agree"], N[f"{k}_{name}_n"] = int(x.conc.sum()), len(x)
N["lb_traits"] = len(LB_MAP)  # lipid and blood traits mapped to MP terms
N["lb_traits_used"] = int(LB.trait.nunique())  # those with both MP terms (all but platelet count)
N["null_genotypes"] = int(cn["null_genotypes"])
N["null_markers"] = int(cn["null_markers"])
N["orthologs"] = int(cn["orthologs_1to1"])
(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
