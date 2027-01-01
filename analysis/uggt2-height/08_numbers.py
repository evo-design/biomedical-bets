#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (values as computed; the page rounds them)."""
import json

import pandas as pd

from common import RES, HERE

al = json.load(open(RES / "allelic_series.json"))
ex = json.load(open(RES / "external.json"))
bur = pd.read_csv(RES / "burden_rows.tsv", sep="\t")


def rows(bs):
    t = bur[bur.burden_set == bs].set_index("trait")
    return {k: {"beta": t.loc[k, "BETA_Burden"], "p": t.loc[k, "P_Burden"], "z": t.loc[k, "z_burden"],
                "n_variants": int(t.loc[k, "total_variants"])} for k in t.index}


N = {
    "ukb_burden_plof": rows("pLoF"),
    "ukb_burden_missense_lc": rows("missense_LC"),
    "ukb_burden_synonymous": rows("synonymous"),
    "phewas": al["phewas"] | {"sig": len(al["phewas"]["sig"])},
    "allelic": al["height"] | {"top_protein_pos": int(al["height"]["top_hgvsp"].split("Arg")[1].split("Ter")[0])},
    "carrier_share_approx": 2 * al["height"]["sum_af"],
    # pLoF burden effect for height scaled within each sex, relative to the sex-combined one
    "sex_burden_ratio": {s: float(rows("pLoF")[f"Standing height, {s}"]["beta"] / rows("pLoF")["Standing height"]["beta"])
                         for s in ("men", "women")},
    "mvp": ex["mvp"],
    "finngen": ex["finngen"],
    "ukb_mvp_heterogeneity": ex["ukb_mvp_heterogeneity"],
    "impc": ex["impc"],
    "impc_by_sex": ex["impc_by_sex"],
    "protein_length": ex["protein_length"],
}


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in sorted(x.items())}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if hasattr(x, "item"):
        return x.item()
    return x


json.dump(clean(N), open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print("numbers.json written")
