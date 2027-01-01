#!/usr/bin/env python3
"""Derived statistics from results/lookups.tsv and the cached gnomAD and Ensembl responses.

  1. AST against ALT for the haplotype in MVP: AST/ALT ratio with the 95% interval of AST divided by the ALT estimate,
     and the same ratio for the two liver-injury controls (PNPLA3, HSD17B13).
  2. Uganda allele orientation: sign agreement between the Uganda first-allele betas of five MVP ALT loci and the MVP
     betas of the same alleles, and, for every variant looked up in the Uganda ALT file, whether its first-allele
     frequency lies closer to the MVP frequency of the same allele than the reverse reading (1 - frequency) does.
  3. Heterogeneity across the four African cohorts in the Uganda Genome Resource file (I2 and Q p as reported), and an
     inverse-variance pooled ALT estimate of the three cohorts other than Uganda.
  4. gnomAD v4 genome allele frequencies of rs73716220-A by ancestry group; carrier frequency 1 - (1 - f)^2.
  5. Illustration (an assumption-driven model, not data): ALT normally distributed, genotype classes in
     Hardy-Weinberg proportions shifted by 0, b and 2b SD (b = MVP ALT beta, f = MVP allele frequency), threshold set
     so that 10% of everyone is above it; share above the threshold per genotype and the change per 100,000 people.

Writes results/tests.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
API = DATA / "gpt-alt-ast" / "dl" / "api"
L = pd.read_csv(RES / "lookups.tsv", sep="\t")


def g(cohort, trait, variant):
    m = L[(L.cohort == cohort) & (L.trait == trait) & (L.variant == variant)]
    if len(m) != 1:
        raise RuntimeError(f"{len(m)} rows for {cohort} {trait} {variant}")
    return m.iloc[0]


MVP = "MVP African ancestry"
T = {}

# 1. AST against ALT
ratios = {}
for v in ("rs73716220", "rs201082887", "rs738409", "rs6834314"):
    a, s = g(MVP, "ALT", v), g(MVP, "AST", v)
    ratios[v] = dict(ast_per_alt=s.beta / a.beta, ci=sorted([s.ci_lo / a.beta, s.ci_hi / a.beta]))
T["ast_per_alt"] = ratios

# 2. Uganda orientation. The five controls (ABCB4, PNPLA3, PPP1R3B, P2RX7, EFHD1) were picked by hand as well-known
#    ALT loci that are genome-wide significant in MVP African ancestry; they are not a systematic set of MVP leads.
conc = []
for v in ("rs61730509", "rs738409", "rs4841132", "rs1621388", "rs13395911"):
    u, m = g("Uganda", "ALT", v), g(MVP, "ALT", v)
    conc.append(dict(variant=v, uganda_beta=u.beta, uganda_p=u.p_reported, mvp_beta=m.beta,
                     concordant=bool(np.sign(u.beta) == np.sign(m.beta))))
n_conc = sum(c["concordant"] for c in conc)
T["uganda_orientation"] = dict(controls=conc, n_concordant=n_conc, n=len(conc),
                               binomial_p=float(stats.binomtest(n_conc, len(conc), 0.5, alternative="greater").pvalue))
# allele frequencies: lookups.tsv stores the Uganda frequency of each named allele under the first-allele reading
afc = []
for v in sorted(set(L[(L.cohort == "Uganda") & (L.trait == "ALT")].variant)):
    u, m = g("Uganda", "ALT", v), g(MVP, "ALT", v)
    fu, fm = float(u.allele_freq), float(m.allele_freq)
    afc.append(dict(variant=v, uganda_freq=fu, mvp_freq=fm, first_allele_closer=bool(abs(fu - fm) < abs(1 - fu - fm))))
T["uganda_orientation"].update(allele_freq=afc, n_af=len(afc),
                               n_af_first_allele_closer=sum(a["first_allele_closer"] for a in afc))
ug = g("Uganda", "ALT", "rs73716220")
T["uganda_A_freq"] = float(ug.allele_freq)

# 3. heterogeneity and pooled non-Uganda ALT
fe = g("four African cohorts (fixed effect)", "ALT", "rs73716220")
i2 = float(re.search(r"I2 ([0-9.eE+-]+)", fe.note).group(1))
qp = float(re.search(r"Q p ([0-9.eE+-]+)", fe.note).group(1))
T["four_cohort_alt"] = dict(beta=float(fe.beta), se=float(fe.se), p=float(fe.p_reported), i2=i2, q_p=qp)
fe_ast = g("four African cohorts (fixed effect)", "AST", "rs73716220")
T["four_cohort_ast"] = dict(beta=float(fe_ast.beta), se=float(fe_ast.se), p=float(fe_ast.p_reported))
others = [g(c, "ALT", "rs73716220") for c in ("DCC", "DDS", "AADM")]
w = np.array([1 / o.se ** 2 for o in others])
b = float((w * np.array([o.beta for o in others])).sum() / w.sum())
se = float(w.sum() ** -0.5)
T["non_uganda_alt_ivw"] = dict(beta=b, se=se, p=float(2 * stats.norm.sf(abs(b / se))))

# 4. gnomAD
gn = json.loads((API / "gnomad" / "rs73716220_r4.json").read_text())["data"]["variant"]
assert gn["rsids"] == ["rs73716220"], gn["rsids"]
pops = {p["id"]: p for p in gn["genome"]["populations"]}
T["gnomad_genomes"] = {k: dict(ac=pops[k]["ac"], an=pops[k]["an"], af=pops[k]["ac"] / pops[k]["an"],
                               carrier=1 - (1 - pops[k]["ac"] / pops[k]["an"]) ** 2)
                       for k in ("afr", "asj", "amr", "nfe", "eas", "sas", "fin")}

# 5. illustration
a = g(MVP, "ALT", "rs73716220")
f, beta, q = float(a.allele_freq), float(a.beta), 0.10
gw = [(1 - f) ** 2, 2 * f * (1 - f), f ** 2]
t = optimize.brentq(lambda t: sum(wk * stats.norm.sf(t - k * beta) for k, wk in enumerate(gw)) - q, -10, 10)
fr = [stats.norm.sf(t - k * beta) for k in range(3)]
T["illustration_q10"] = dict(threshold=t, frac_noncarrier=fr[0], frac_het=fr[1], frac_hom=fr[2],
                             change_per_100k=(q - fr[0]) * 1e5, het_relative_to_noncarrier=fr[1] / fr[0])
T["mvp_carrier_freq"] = 1 - (1 - f) ** 2

(RES / "tests.json").write_text(json.dumps(T, indent=1, sort_keys=True))
print(json.dumps(T, indent=1, sort_keys=True))
