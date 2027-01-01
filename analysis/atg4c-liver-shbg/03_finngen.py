#!/usr/bin/env python3
"""FinnGen release 12 replication: the two ATG4C loss-of-function alleles in FinnGen's LoF list, Kanta laboratory
values. Per-variant estimates and their inverse-variance pooled estimate for each lab, with the
two-sided P and the one-sided P in the direction seen in UK Biobank. Writes results/finngen.tsv and
results/finngen.json.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import FG, GENE, RES, TRAITS, ivw

RES.mkdir(exist_ok=True)
lofs = {}
for line in open(FG / "finngen_R12_lof_variants.txt"):
    g, vs = line.rstrip("\n").split("\t")
    lofs[g] = vs.split(",")
variants = [tuple(v.replace("chr", "").split("_")) for v in lofs[GENE]]
gb = pd.read_csv(RES / "genebass_traits.tsv", sep="\t").set_index("trait")
rows, out = [], {"variants": ["-".join(v) for v in variants]}
for key, label, _, lab in TRAITS:
    df = pd.read_csv(FG / f"lab_{lab}_atg4c.tsv", sep="\t", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    got = []
    for c, pos, ref, alt in variants:
        m = df[(df.pos.astype(int) == int(pos)) & (df.ref == ref) & (df.alt == alt)]
        if len(m) != 1:
            raise RuntimeError(f"{lab}: variant {c}:{pos}:{ref}:{alt} found {len(m)} times")
        r = m.iloc[0]
        got.append(dict(trait=key, lab=lab, variant=f"{c}-{pos}-{ref}-{alt}", beta=float(r.beta), se=float(r.sebeta),
                        p=float(r.pval), af=float(r.af_alt)))
    rows += got
    g = pd.DataFrame(got)
    b, se = ivw(g.beta, g.se)
    z = b / se
    sign = np.sign(gb.loc[key, "beta"])
    out[key] = dict(lab=lab, ivw_beta=b, ivw_se=se, z=z, lo=b - 1.96 * se, hi=b + 1.96 * se,
                    p_two_sided=float(2 * stats.norm.sf(abs(z))), p_one_sided_ukb_direction=float(stats.norm.sf(sign * z)),
                    sum_af=float(g.af.sum()),
                    per_variant={r["variant"]: dict(beta=r["beta"], se=r["se"], p=r["p"], af=r["af"]) for r in got})
    print(f"{key:13s} IVW beta {b:+.4f} se {se:.4f} z {z:+.3f} P two-sided {out[key]['p_two_sided']:.3g} "
          f"one-sided (UKB direction) {out[key]['p_one_sided_ukb_direction']:.3g}")
pd.DataFrame(rows).to_csv(RES / "finngen.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(out, open(RES / "finngen.json", "w"), indent=1, sort_keys=True)
