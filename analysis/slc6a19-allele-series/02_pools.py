#!/usr/bin/env python3
"""Pool the effects of SLC6A19 alleles other than D173N and contrast them with D173N.

All of Us (RDW, creatinine) and Genebass (RDW, creatinine, cystatin C). The primary pool rule:
canonical-transcript protein-altering variants (missense, pLoF, in-frame), allele frequency below 1%,
allele count at least 20, quality filters passed, D173N excluded. Sensitivity pools: missense only, pLoF only
(allele count at least 5), without the heaviest allele, without the All of Us quality flags, and a synonymous
negative-control pool.

Contrast D173N minus pool: P from a normal reference with SEs in quadrature, and the conservative variant used in
earlier comparisons of these data (SEs summed, t reference with k - 1 degrees of freedom).
Genebass: each pool mean as a fraction of D173N's own effect on that trait (delta method), and the difference
between the RDW fraction and the creatinine (or cystatin C) fraction.

Outputs: results/pools.tsv, results/fractions.tsv, results/pool_members.tsv, results/numbers_02.json.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import norm, t as tdist

from slc_common import RES, MAX_AF, MIN_AC, PROTEIN, ivw

aou = pd.read_csv(RES / "aou_variants.tsv", sep="\t")
gb = pd.read_csv(RES / "genebass_variants.tsv", sep="\t")
num = {}


def aou_sets():
    """Pool members are defined once on the RDW analysis; the creatinine pools use the same alleles."""
    t = "rdw"
    base = aou[~aou.is_lead & (aou[f"af_{t}"] < MAX_AF) & aou[f"se_{t}"].gt(0)]
    hq = base[(base[f"hq_exp_ac_{t}"] == True) & (base[f"hq_pheno_{t}"] == True)]  # noqa: E712
    prim = hq[hq.cls.isin(PROTEIN) & (hq[f"ac_{t}"] >= MIN_AC)]
    w = 1 / prim[f"se_{t}"] ** 2
    return {
        "primary": prim,
        "missense": prim[prim.cls == "missense"],
        "pLoF_ac5": hq[(hq.cls == "pLoF") & (hq[f"ac_{t}"] >= 5)],
        "drop_heaviest": prim.drop(w.idxmax()),
        "no_quality_flags": base[base.cls.isin(PROTEIN) & (base[f"ac_{t}"] >= MIN_AC)],
        "synonymous_control": hq[(hq.cls == "synonymous") & (hq[f"ac_{t}"] >= MIN_AC)],
    }


def gb_sets():
    """Pool members must meet the rule in all three traits, so every trait is pooled over the same alleles."""
    T = ("rdw", "creatinine", "cystatin_c")
    ok = gb.qc_pass.fillna(False).astype(bool) & ~gb.is_lead
    for t in T:
        ok &= (gb[f"af_{t}"] < MAX_AF) & gb[f"se_{t}"].gt(0)
    base = gb[ok]
    ac = base[[f"ac_{t}" for t in T]].min(axis=1)
    prim = base[base.cls.isin(PROTEIN) & (ac >= MIN_AC)]
    w = 1 / prim["se_rdw"] ** 2
    return {
        "primary": prim,
        "missense": prim[prim.cls == "missense"],
        "pLoF_ac5": base[(base.cls == "pLoF") & (ac >= 5)],
        "drop_heaviest": prim.drop(w.idxmax()),
        "synonymous_control": base[(base.cls == "synonymous") & (ac >= MIN_AC)],
    }


rows, members = [], []
lead = {}
for cohort, df, traits, sets in (("aou", aou, ("rdw", "creatinine"), aou_sets),
                                 ("genebass", gb, ("rdw", "creatinine", "cystatin_c"), gb_sets)):
    L = df[df.is_lead].iloc[0]
    for trait in traits:
        bD, sD = float(L[f"beta_{trait}"]), float(L[f"se_{trait}"])
        lead[(cohort, trait)] = (bD, sD)
        num[f"{cohort}_d173n_{trait}_beta"] = bD
        num[f"{cohort}_d173n_{trait}_se"] = sD
        num[f"{cohort}_d173n_{trait}_p"] = float(L[f"p_{trait}"])
        num[f"{cohort}_d173n_{trait}_af"] = float(L[f"af_{trait}"])
        if cohort == "aou":
            num[f"aou_d173n_{trait}_n"] = int(L[f"n_{trait}"])
        for name, sub in sets().items():
            sub = sub[sub[f"se_{trait}"].gt(0)]
            r = ivw(sub[f"beta_{trait}"], sub[f"se_{trait}"])
            delta = bD - r["mean"]
            p_quad = 2 * norm.sf(abs(delta) / np.hypot(sD, r["se"]))
            p_sum_t = 2 * tdist.sf(abs(delta) / (sD + r["se"]), r["k"] - 1)
            p_pool = 2 * norm.sf(abs(r["mean"]) / r["se"])
            n_by = sub.cls.value_counts().to_dict()
            rows.append(dict(cohort=cohort, trait=trait, pool=name, k=r["k"], mean=r["mean"], se=r["se"],
                             se_fixed=r["se_fixed"], Q=r["Q"], max_weight_share=r["max_weight_share"], p_pool=p_pool,
                             d173n_beta=bD, d173n_se=sD, delta=delta, p_quadrature=p_quad, p_sum_se_t=p_sum_t,
                             n_missense=n_by.get("missense", 0), n_pLoF=n_by.get("pLoF", 0),
                             n_inframe=n_by.get("inframe", 0), n_synonymous=n_by.get("synonymous", 0)))
            key = f"{cohort}_{trait}_{name}"
            for k2 in ("k", "mean", "se", "Q", "max_weight_share", "p_pool", "delta", "p_quadrature", "p_sum_se_t",
                       "n_missense", "n_pLoF", "n_inframe", "n_synonymous"):
                num[f"{key}_{k2}"] = rows[-1][k2]
            if name in ("primary", "synonymous_control", "pLoF_ac5"):
                for v in sub.itertuples():
                    members.append(dict(cohort=cohort, trait=trait, pool=name, vid=v.vid, cls=v.cls,
                                        hgvsp=getattr(v, "hgvsp"), af=getattr(v, f"af_{trait}"),
                                        ac=getattr(v, f"ac_{trait}"), beta=getattr(v, f"beta_{trait}"),
                                        se=getattr(v, f"se_{trait}")))
pools = pd.DataFrame(rows).sort_values(["cohort", "trait", "pool"]).reset_index(drop=True)
pools.to_csv(RES / "pools.tsv", sep="\t", index=False)
pd.DataFrame(members).sort_values(["cohort", "trait", "pool", "vid"]).to_csv(RES / "pool_members.tsv", sep="\t",
                                                                               index=False)
pd.set_option("display.width", 250)
print(pools[["cohort", "trait", "pool", "k", "mean", "se", "max_weight_share", "delta", "p_quadrature",
             "p_sum_se_t"]].to_string(float_format=lambda x: f"{x:.4g}"))

# alleles in both primary pools (All of Us RDW and Genebass RDW)
a_ids = set(pd.DataFrame(members).query("cohort == 'aou' and trait == 'rdw' and pool == 'primary'").vid)
g_ids = set(pd.DataFrame(members).query("cohort == 'genebass' and trait == 'rdw' and pool == 'primary'").vid)
num["primary_rdw_overlap_aou_genebass"] = len(a_ids & g_ids)

# ---------------------------------------------------------------- Genebass fractions of D173N's effect
frac_rows = []
for name in ("primary", "missense", "pLoF_ac5", "drop_heaviest", "synonymous_control"):
    fr = {}
    for trait in ("rdw", "creatinine", "cystatin_c"):
        r = pools[(pools.cohort == "genebass") & (pools.trait == trait) & (pools.pool == name)].iloc[0]
        bD, sD = lead[("genebass", trait)]
        f = r["mean"] / bD
        se_f = np.sqrt((r["se"] / bD) ** 2 + (r["mean"] * sD / bD ** 2) ** 2)
        fr[trait] = (f, se_f)
        frac_rows.append(dict(pool=name, trait=trait, fraction=f, se=se_f, lo=f - 1.96 * se_f, hi=f + 1.96 * se_f))
        num[f"genebass_{name}_{trait}_fraction"] = f
        num[f"genebass_{name}_{trait}_fraction_se"] = se_f
        num[f"genebass_{name}_{trait}_fraction_lo"] = f - 1.96 * se_f
        num[f"genebass_{name}_{trait}_fraction_hi"] = f + 1.96 * se_f
    for other in ("creatinine", "cystatin_c"):
        d = fr[other][0] - fr["rdw"][0]
        se_d = np.hypot(fr[other][1], fr["rdw"][1])
        num[f"genebass_{name}_{other}_minus_rdw_fraction"] = d
        num[f"genebass_{name}_{other}_minus_rdw_fraction_p"] = 2 * norm.sf(abs(d) / se_d)
pd.DataFrame(frac_rows).to_csv(RES / "fractions.tsv", sep="\t", index=False)
print(pd.DataFrame(frac_rows).to_string(float_format=lambda x: f"{x:.4g}"))

json.dump(num, open(RES / "numbers_02.json", "w"), indent=1, sort_keys=True)
print("02_pools.py: done")
