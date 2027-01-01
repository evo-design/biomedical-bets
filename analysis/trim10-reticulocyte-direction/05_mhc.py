#!/usr/bin/env python3
"""Rough check of linkage with common variants in the MHC region around TRIM10 (FinnGen release 12).

For reticulocyte percentage and mean corpuscular volume, the largest absolute per-allele effect among common variants
(allele frequency 1% to 99%) reaching P < 5e-8 within 1 Mb of TRIM10 is compared with the pooled per-allele effect of
TRIM10 truncating variants in UK Biobank (Genebass single-variant results, all high-confidence variants). A ratio well
below 1 makes it hard for linkage with a common variant to produce the rare-variant effect. Also reported, for each
trait: the strongest variant inside the TRIM10 gene. Both sides are per allele on an inverse-normal scale: Genebass
analyzes inverse-normal transformed traits, and FinnGen's lab-value GWAS table
(lab_values/analysis_documentation/Kanta_labs_GWAS_results_v2_summary.txt) lists 3027945 and 3024731 as
"Quantitative, inverse rank normalized" sample-wise medians.
Writes results/mhc_ceiling.tsv and results/numbers_05.json.
"""
import json

import numpy as np
import pandas as pd

from common import DL, FG, RES, load

gi = load("ens_lookup_TRIM10.json")
g0, g1 = int(gi["start"]), int(gi["end"])
pools = pd.read_csv(RES / "variant_pools.tsv", sep="\t")
rows, num = [], {"trim10_start": g0, "trim10_end": g1}
for ph, trait in FG.items():
    F = pd.read_csv(DL / f"finngen_R12_{ph}_TRIM10_1Mb.tsv", sep="\t", dtype={"chrom": str})
    if len(F) == 0:
        raise RuntimeError(f"no FinnGen rows for {ph}")
    com = F[(F.af_alt >= 0.01) & (F.af_alt <= 0.99) & (F.pval < 5e-8)]
    if len(com) == 0:
        raise RuntimeError(f"no genome-wide significant common variants near TRIM10 for {ph}")
    m = com.loc[com.beta.abs().idxmax()]
    plof = abs(float(pools[(pools.trait == trait) & (pools.subset == "all")].beta.iloc[0]))
    inside = F[(F.pos >= g0) & (F.pos <= g1)].sort_values("pval").iloc[0]
    rows.append(dict(fg_pheno=ph, trait=trait, n_rows=len(F), n_common_gws=len(com), max_common_abs_beta=abs(m.beta),
                     at=f"{m.chrom}:{int(m.pos)}:{m.ref}:{m.alt}", at_af=m.af_alt, at_p=m.pval,
                     plof_per_allele_abs=plof, ratio=abs(m.beta) / plof,
                     inside_top=f"{inside.chrom}:{int(inside.pos)}:{inside.ref}:{inside.alt}", inside_af=inside.af_alt,
                     inside_beta=inside.beta, inside_p=inside.pval))
R = pd.DataFrame(rows)
R.to_csv(RES / "mhc_ceiling.tsv", sep="\t", index=False, float_format="%.6g")
for x in R.itertuples():
    k = f"mhc_{x.trait}"
    num[k + "_max_common_abs_beta"], num[k + "_plof_abs"], num[k + "_ratio"] = x.max_common_abs_beta, x.plof_per_allele_abs, x.ratio
    num[k + "_n_common_gws"] = int(x.n_common_gws)
    num[k + "_inside_top_beta"], num[k + "_inside_top_p"], num[k + "_inside_top_af"] = x.inside_beta, x.inside_p, x.inside_af
    num[k + "_inside_top"] = x.inside_top
(RES / "numbers_05.json").write_text(json.dumps(num, indent=1, sort_keys=True))
pd.set_option("display.width", 250)
print(R.to_string())
