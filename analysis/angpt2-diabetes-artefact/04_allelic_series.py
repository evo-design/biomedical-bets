"""Step 4: do the ANGPT2 credible sets next to the gene predict type 2 diabetes the way the PPP1R3B set does?

For every non-trans ANGPT2 credible set other than the one led by rs4841133 whose lead has P <= 1e-8 in the ANGPT2
study, take the lead variant's FinnGen T2D effect and divide by its ANGPT2 effect (Wald ratio; standard error by the
first-order delta method, FinnGen se / |pQTL beta|). The gene-proximal ratios are pooled by inverse-variance weighting
(fixed effect) with Cochran's Q, and the PPP1R3B ratio is compared with the pooled value by a z-test that treats the
two as independent. The ratio is the change in diabetes log odds per 1 SD higher plasma ANGPT2.

The pQTL effect is an approximate marginal effect, so that it is on the same scale as the marginal FinnGen effect:
beta = sign(Open Targets beta) * z / sqrt(2 f (1 - f) N), with z from the lead's reported P value, f its gnomAD
non-Finnish European allele frequency, and N the study size (UKB-PPP proteins are rank-inverse-normal transformed, so
effects are in SD units). The Open Targets betas are SuSiE-inf posterior estimates, which are shrunk towards zero by
different amounts in different sets; they are kept as pqtl_beta_ot. The proximal leads are pooled as independent.

Writes
  results/allelic_series.tsv    each set: lead, pQTL beta and P, FinnGen beta/se/P, Wald ratio and se, used or not
  results/allelic_summary.tsv   IVW, Cochran's Q, PPP1R3B ratio, heterogeneity z, and the same with the fifth set
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import DL, LEAD, RES, finngen, write_tsv  # noqa: E402

P_MAX = 1e-8
sets = pd.read_csv(RES / "angpt2_credible_sets.tsv", sep="\t")
lead = pd.read_csv(RES / "finngen_lead.tsv", sep="\t").iloc[0]
fg = finngen("T2D_angpt2_region.tsv.gz").set_index("id")

import json  # noqa: E402


def nfe_af(variant):
    """gnomAD non-Finnish European frequency of the alternative allele (Open Targets variant record)."""
    d = json.load(open(DL / "opentargets" / f"af_{variant}.json"))["data"]["variant"]
    af = {x["populationName"]: x["alleleFrequency"] for x in d["alleleFrequencies"]}
    if "nfe_adj" not in af:
        raise RuntimeError(f"no gnomAD NFE frequency for {variant}")
    return float(af["nfe_adj"])


rows = []
for _, s in sets.iterrows():
    if s["isTransQtl"]:
        continue
    f = nfe_af(s["lead"])
    z_p = stats.norm.isf(10 ** -s["mlog10p"] / 2)
    b_marg = float(np.sign(s["beta_alt"]) * z_p / math.sqrt(2 * f * (1 - f) * s["study_n"]))
    if s["lead"] == LEAD:
        g = {"beta": lead["beta_alt"], "sebeta": lead["se"], "pval": lead["p"], "af_alt": lead["af_alt"]}
        role = "PPP1R3B set"
    else:
        if s["lead"] not in fg.index:
            raise RuntimeError(f"{s['lead']} not in the FinnGen ANGPT2-region extract")
        g = fg.loc[s["lead"]]
        role = "gene-proximal" if s["p"] <= P_MAX else f"gene-proximal, excluded (P > {P_MAX:g})"
    w = g["beta"] / b_marg
    rows.append({"lead": s["lead"], "rsid": s["rsid"], "role": role, "pqtl_beta": b_marg, "pqtl_beta_ot": s["beta_alt"],
                 "pqtl_af_nfe": f, "pqtl_p": s["p"],
                 "pqtl_mlog10p": s["mlog10p"], "dist_to_angpt2_tss_mb": s["dist_to_tss_mb"],
                 "fg_beta": g["beta"], "fg_se": g["sebeta"], "fg_p": g["pval"], "fg_af_alt": g["af_alt"],
                 "wald": w, "wald_se": g["sebeta"] / abs(b_marg),
                 "expected_fg_beta": float("nan")})
tab = pd.DataFrame(rows)
prim = tab[tab["role"] == "PPP1R3B set"].iloc[0]
# FinnGen effect each proximal lead would need if ANGPT2 carried the PPP1R3B-set ratio
tab["expected_fg_beta"] = tab["pqtl_beta"] * prim["wald"]
write_tsv(tab, RES / "allelic_series.tsv")


def ivw(sub):
    wt = 1 / sub["wald_se"] ** 2
    est = (sub["wald"] * wt).sum() / wt.sum()
    se = math.sqrt(1 / wt.sum())
    q = ((sub["wald"] - est) ** 2 * wt).sum()
    return est, se, 2 * stats.norm.sf(abs(est / se)), q, stats.chi2.sf(q, len(sub) - 1), len(sub)


summ = []
for label, sub in [("4 gene-proximal sets (lead P <= 1e-8)", tab[tab["role"] == "gene-proximal"]),
                   ("5 gene-proximal sets (all)", tab[tab["role"].str.startswith("gene-proximal")])]:
    est, se, p, q, qp, n = ivw(sub)
    z = (prim["wald"] - est) / math.sqrt(prim["wald_se"] ** 2 + se ** 2)
    summ.append({"set": label, "n_sets": n, "ivw": est, "ivw_se": se, "ivw_p": p, "cochran_q": q, "cochran_q_p": qp,
                 "ppp1r3b_wald": prim["wald"], "ppp1r3b_wald_se": prim["wald_se"], "z_difference": z,
                 "p_difference": 2 * stats.norm.sf(abs(z))})
summ = pd.DataFrame(summ)
write_tsv(summ, RES / "allelic_summary.tsv")
print(tab[["rsid", "role", "pqtl_beta", "pqtl_p", "fg_beta", "fg_se", "fg_p", "wald", "wald_se", "expected_fg_beta"]].to_string())
print(summ.to_string())
