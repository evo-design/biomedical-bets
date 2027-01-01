#!/usr/bin/env python3
"""Allelic series of the pLoF burden: per-variant effects, pooled per-allele effect and leave-out checks.

For each configured trait, takes the variants Genebass placed in the pLoF burden test, recovers each variant's SE from
its coefficient and P value, and pools them by inverse-variance weighting, with and without the strongest variant
(smallest P), the variant with the most carriers, the two strongest variants, and every single variant in turn.
Writes results/variants_<field>.tsv and results/numbers_02.json.
"""
import numpy as np

import config as C
from gb_common import RES, allelic_series, burden_row, dump, protein_position, variant_table, write_tsv

num = {}
for code in C.VARIANT_TRAITS:
    rows, an, missing = variant_table(code, "pLoF")
    sign = float(np.sign(burden_row("pLoF", code)["BETA_Burden"]))
    s = allelic_series(rows, sign)
    for r in rows:
        r["aa"] = protein_position(r)
    rows.sort(key=lambda r: (r["pos"], r["variant_id"]))
    write_tsv(RES / f"variants_{code}.tsv", rows, ["variant_id", "pos", "aa", "consequence", "hgvsp", "hgvsc", "lof",
                                                   "lof_flags", "ac", "af", "beta", "se", "p", "usable"])
    k = f"as_{code}"
    num[f"{k}_n_markers"] = len(an["marker_ids"])
    num[f"{k}_n_missing_rows"] = len(missing)
    for name in ("n_variants", "n_usable", "total_ac", "largest_share", "n_ac3", "n_ac3_same", "n_nominal_same",
                 "n_nominal_opp", "p_one_sided_drop_strongest", "p_one_sided_worst_loo", "n_dedup", "n_nominal_same_dedup"):
        num[f"{k}_{name}"] = s[name]
    for fit in ("all", "drop_strongest", "drop_largest", "drop_two", "worst_loo", "ac3", "dedup"):
        for stat in ("beta", "se", "z", "p", "n", "ac"):
            num[f"{k}_{fit}_{stat}"] = s[fit][stat]
    for which in ("strongest", "largest"):
        v = s[which]
        for stat in ("ac", "beta", "p"):
            num[f"{k}_{which}_{stat}"] = v[stat]
        num[f"{k}_{which}_aa"] = protein_position(v)
    num[f"{k}_loo_beta_min"] = min(d["beta"] for d in s["loo"])
    num[f"{k}_loo_beta_max"] = max(d["beta"] for d in s["loo"])
    # sample size implied by AC / (2 AF) of the variants (median)
    num[f"{k}_n_samples"] = float(np.median([r["ac"] / (2 * r["af"]) for r in rows if r["af"] > 0]))
    print(f"{code}: {s['n_variants']} variants ({s['n_usable']} usable), total AC {s['total_ac']:.0f}; "
          f"IVW {s['all']['beta']:+.3f} (SE {s['all']['se']:.3f}, P {s['all']['p']:.2g}); "
          f"drop strongest {s['strongest']['hgvsp']} -> {s['drop_strongest']['beta']:+.3f} z {s['drop_strongest']['z']:+.2f}; "
          f"drop largest {s['largest']['hgvsp']} (share {s['largest_share']:.3f}) -> {s['drop_largest']['beta']:+.3f} "
          f"P {s['drop_largest']['p']:.2g}; worst LOO z {s['worst_loo']['z']:+.2f}; "
          f"AC>=3 {s['n_ac3_same']}/{s['n_ac3']} same sign; nominal same {s['n_nominal_same']} opp {s['n_nominal_opp']}")
dump("numbers_02.json", num)
