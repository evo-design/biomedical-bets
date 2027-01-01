"""NMR meta-analysis PheWeb (UK Biobank and Estonian Biobank, 249 Nightingale traits): every trait at the five named
variants, aligned to the effect allele of common.VARIANTS.

Writes results/pheweb_traits.tsv (one row per variant and trait) and results/pheweb_summary.tsv (per variant: the
histidine effect, its rank among the 249 traits, and the traits with P < 1e-5).
"""
import json

import pandas as pd

from common import PHEWEB, RES, VARIANTS

P_SPEC = 1e-5
rows, summ = [], []
for rs, (c, pos, oa, ea) in VARIANTS.items():
    path = PHEWEB / f"{c}-{pos}-{oa}-{ea}.json"
    v = json.load(open(path))
    if (str(v["chrom"]), int(v["pos"]), v["ref"], v["alt"]) != (c, pos, oa, ea):
        raise SystemExit(f"{path}: variant {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']} does not match {rs}")
    if rs not in str(v.get("rsids", "")):
        raise SystemExit(f"{path}: rsid {v.get('rsids')} does not include {rs}")
    ph = pd.DataFrame(v["phenos"])          # effects are for the alternative allele, which is our effect allele
    if len(ph) != 249:
        raise SystemExit(f"{path}: expected 249 traits, found {len(ph)}")
    ph = ph.sort_values("pval").reset_index(drop=True)
    ph.insert(0, "rsid", rs)
    rows.append(ph)
    his = ph[ph.phenocode == "His"]
    if len(his) != 1:
        raise SystemExit(f"{path}: histidine row not found")
    h = his.iloc[0]
    sig = ph[ph.pval < P_SPEC]
    summ.append(dict(rsid=rs, chr=c, pos=pos, effect_allele=ea, af=h.af, his_beta=h.beta, his_se=h.sebeta,
                     his_p=h.pval, his_rank=int(his.index[0]) + 1, n_traits=len(ph), n_traits_p_1e5=len(sig),
                     traits_p_1e5=",".join(sig.phenocode)))
pd.concat(rows).to_csv(RES / "pheweb_traits.tsv", sep="\t", index=False)
S = pd.DataFrame(summ)
S.to_csv(RES / "pheweb_summary.tsv", sep="\t", index=False)
print(S.to_string(index=False))
