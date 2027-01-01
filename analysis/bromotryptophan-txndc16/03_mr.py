"""Step 03: do the two 6-bromotryptophan variants shift kidney function? Two-instrument Mendelian randomisation.

Exposure: CLSA plasma 6-bromotryptophan, per allele (rs146532334-T at FOXRED2, rs117463339-C in TXNDC16); CLSA
metabolite levels were analysed on a standardised scale, so effects are read as per SD of 6-bromotryptophan. Outcomes: log eGFR from creatinine and
from cystatin C (Stanzick et al. 2021, GCST90103634 / GCST90103635) and FinnGen release 12 chronic kidney disease
(N14_CHRONKIDNEYDIS, log odds). Wald ratio per instrument with first-order SE (SE_outcome / |beta_exposure|);
inverse-variance weighted (IVW, fixed effect) estimate; Cochran's Q; minimum detectable effect at 80% power, two-sided
alpha 0.05 (1.96 + 0.84) x SE. eGFR effects are shown as % change per SD (100 x (exp(beta) - 1)).

Writes results/mr.tsv, results/finngen_lookup.tsv and results/numbers_03.json.
"""
import math

import numpy as np
import pandas as pd
from scipy import stats

from common import DEL14, DL, LEAD14, LEAD22, PROXY14, RESULTS, VARIANTS, at, dump, load_gwas

Z975, Z80 = stats.norm.ppf(0.975), stats.norm.ppf(0.8)
INST = [LEAD22, LEAD14]
clsa = {c: load_gwas("clsa", c) for c in ("14", "22")}
exp = {rs: at(clsa[VARIANTS[rs]["chrom"]], VARIANTS[rs]["pos"], VARIANTS[rs]["ea"], VARIANTS[rs]["oa"]) for rs in INST}


def load_egfr(which):
    d = pd.read_csv(DL / "egfr" / f"egfr_{which}.tsv.gz", sep="\t", dtype=str)
    out = pd.DataFrame({"chrom": d.hm_chrom, "pos": pd.to_numeric(d.hm_pos, errors="coerce"),
                        "ea": d.hm_effect_allele.str.upper(), "oa": d.hm_other_allele.str.upper(),
                        "beta": pd.to_numeric(d.hm_beta, errors="coerce"),
                        "se": pd.to_numeric(d.standard_error, errors="coerce"),
                        "eaf": pd.to_numeric(d.hm_effect_allele_frequency, errors="coerce"),
                        "p": pd.to_numeric(d.p_value, errors="coerce"), "rsid": d.hm_rsid,
                        "n": pd.to_numeric(d.n, errors="coerce")})
    out = out.dropna(subset=["pos", "beta", "se"])
    out["pos"] = out.pos.astype(int)
    out["z"] = out.beta / out.se
    return out


def load_finngen():
    parts = []
    for c in ("14", "22"):
        d = pd.read_csv(DL / "finngen" / f"ckd_chr{c}.tsv.gz", sep="\t", dtype=str)
        d.columns = [x.lstrip("#") for x in d.columns]
        parts.append(d)
    d = pd.concat(parts)
    out = pd.DataFrame({"chrom": d.chrom, "pos": pd.to_numeric(d.pos), "ea": d.alt, "oa": d.ref,
                        "beta": pd.to_numeric(d.beta), "se": pd.to_numeric(d.sebeta), "eaf": pd.to_numeric(d.af_alt),
                        "p": pd.to_numeric(d.pval), "rsid": d.rsids})
    out["z"] = out.beta / out.se
    return out


outcomes = {"eGFRcrea": load_egfr("crea"), "eGFRcys": load_egfr("cys"), "CKD_FinnGen": load_finngen()}
rows, fin, num = [], [], {}
for name, od in outcomes.items():
    ws = []
    for rs in INST:
        v = VARIANTS[rs]
        o = od[od.chrom == v["chrom"]]
        r = at(o, v["pos"], v["ea"], v["oa"])
        if r is None:
            raise SystemExit(f"{name}: no record for {rs}")
        e = exp[rs]
        wr, wse = r["beta"] / e["beta"], r["se"] / abs(e["beta"])
        ws.append((wr, wse))
        rows.append({"outcome": name, "instrument": rs, "beta_exposure": e["beta"], "se_exposure": e["se"],
                     "beta_outcome": r["beta"], "se_outcome": r["se"], "p_outcome": r["p"], "eaf_outcome": r["eaf"],
                     "wald": wr, "wald_se": wse, "wald_lo": wr - Z975 * wse, "wald_hi": wr + Z975 * wse})
    W = sum(1 / s ** 2 for _, s in ws)
    est = sum(b / s ** 2 for b, s in ws) / W
    se = math.sqrt(1 / W)
    q = sum(((b - est) / s) ** 2 for b, s in ws)
    lo, hi, mde = est - Z975 * se, est + Z975 * se, (Z975 + Z80) * se
    rows.append({"outcome": name, "instrument": "IVW", "wald": est, "wald_se": se, "wald_lo": lo, "wald_hi": hi,
                 "q": q, "q_p": stats.chi2.sf(q, 1), "mde": mde})
    k = name
    if name == "CKD_FinnGen":
        num[f"mr_{k}_or"] = round(math.exp(est), 3)
        num[f"mr_{k}_or_lo"] = round(math.exp(lo), 3)
        num[f"mr_{k}_or_hi"] = round(math.exp(hi), 3)
        num[f"mr_{k}_mde_or_lo"] = round(math.exp(-mde), 3)
        num[f"mr_{k}_mde_or_hi"] = round(math.exp(mde), 3)
    else:
        pct = lambda x: round(100 * (math.exp(x) - 1), 3)  # noqa: E731
        num[f"mr_{k}_pct"] = pct(est)
        num[f"mr_{k}_pct_lo"] = pct(lo)
        num[f"mr_{k}_pct_hi"] = pct(hi)
        num[f"mr_{k}_mde_pct"] = pct(mde)
        ninst = [int(od[(od.chrom == VARIANTS[rs]["chrom"]) & (od.pos == VARIANTS[rs]["pos"])].n.iloc[0]) for rs in INST]
        num[f"mr_{k}_n_instruments_min"] = min(ninst)
        num[f"mr_{k}_n_million"] = round(min(ninst) / 1e6, 2)
    num[f"mr_{k}_q"] = round(q, 2)
mr = pd.DataFrame(rows)
mr.to_csv(RESULTS / "mr.tsv", sep="\t", index=False, float_format="%.6g")

# FinnGen p values at all four chromosome 14/22 variants (the card's FinnGen values)
fg = outcomes["CKD_FinnGen"]
for rs, v in VARIANTS.items():
    r = at(fg[fg.chrom == v["chrom"]], v["pos"], v["ea"], v["oa"])
    if r is None:
        print(f"WARNING FinnGen: no record for {rs}")
        continue
    fin.append({"rsid": rs, "effect_allele": v["ea"], "beta": r["beta"], "se": r["se"], "p": r["p"], "eaf": r["eaf"]})
    num[f"finngen_p_{rs}"] = round(float(r["p"]), 3)
pd.DataFrame(fin).to_csv(RESULTS / "finngen_lookup.tsv", sep="\t", index=False, float_format="%.6g")
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t")
row = man[man.phenocode == "N14_CHRONKIDNEYDIS"].iloc[0]
num["finngen_ckd_n_cases"], num["finngen_ckd_n_controls"] = int(row.num_cases), int(row.num_controls)
num["mr_eGFR_crea_sd_exposure_beta_max"] = round(max(abs(exp[rs]["beta"]) for rs in INST), 2)
dump(num, "numbers_03.json")
print(mr.to_string())
print(num)
