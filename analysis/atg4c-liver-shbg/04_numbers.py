#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (results of steps 1 to 3 plus a few derived values)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
gb = pd.read_csv(RES / "genebass_traits.tsv", sep="\t")
G = json.load(open(RES / "genebass.json"))
V = json.load(open(RES / "variants.json"))
F = json.load(open(RES / "finngen.json"))

derived = {
    "finngen_sum_af_pct": 100 * F["AST"]["sum_af"],
    "finngen_af_pct": {v: 100 * d["af"] for v, d in F["AST"]["per_variant"].items()},
    # carriers per person, for "about 1 in 130 people" (2 x cumulative allele frequency, heterozygotes)
    "ukb_carriers_one_in": 1 / (2 * G["caf_pLoF"]),
    "ukb_carriers_one_in_rounded": round(1 / (2 * G["caf_pLoF"]), -1),
    "finngen_carriers_one_in": 1 / (2 * F["AST"]["sum_af"]),
    "finngen_carriers_one_in_rounded": round(1 / (2 * F["AST"]["sum_af"]), -1),
    "bonferroni_pct_of_phenotypes": 100 * G["n_bonferroni_hits"] / G["n_phenotypes"],
    "finngen_variant_af_ratio": F["AST"]["per_variant"]["1-62834058-TTG-T"]["af"]
    / F["AST"]["per_variant"]["1-62819215-C-CT"]["af"],
}
numbers = dict(genebass_traits={r.trait: r._asdict() for r in gb.itertuples(index=False)}, genebass=G,
               variants=V, finngen=F, derived=derived)
json.dump(numbers, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(derived, indent=1))
