#!/usr/bin/env python3
"""Step 4: R282C across every FinnGen release 12 endpoint (PheWeb variant page).

The PheWeb variant page lists all 2,470 endpoints and gives estimates for those with p < 0.05 (the others are blank).
Bonferroni threshold: 0.05 / number of endpoints. Every endpoint that passes it is assigned in the GROUP table below
(written by a large language model, Claude Opus 5.5, Anthropic) to one of
three groups (atopic or allergic, autoimmune or its treatment, lymphoid malignancy) or to "other"; the script stops if
an endpoint passing the threshold is not in the table.

Writes results/phewas_R282C.tsv and results/numbers_phewas.json.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "tespa1-autoimmunity" / "dl"
OUT = HERE / "results"

# disease groups of the endpoints that pass the Bonferroni threshold, assigned by a large language model (Claude Opus 5.5)
GROUP = {
    "L12_ATOPIC": "atopic", "ASTHMA_CHILD_EXMORE": "atopic", "ALLERG_ASTHMA": "atopic", "ALLERG_RHINITIS": "atopic",
    "POLLENALLERG": "atopic", "J10_ASTHMA_MAIN_EXMORE": "atopic", "ASTHMA_ALLERG": "atopic",
    "J10_ASTHMA_EXMORE": "atopic", "J10_LOWCHRON": "atopic", "CHILDHOOD_ALLERGY": "atopic",
    "J10_ASTHMACOPDKELA": "atopic", "H7_ALLERGICCONJUNCTIVITIS": "atopic", "ASTHMA_ACUTE_RESPIRATORY_INFECTIONS": "atopic",
    "ASTHMA_INFECTIONS": "atopic", "L12_DERMATITISECZEMA": "atopic",
    "AUTOIMMUNE": "autoimmune", "AUTOIMMUNE_NONTHYROID": "autoimmune", "K11_REIMB_202": "autoimmune",
    "D3_SARCOIDOSIS": "autoimmune", "RX_CROHN_2NDLINE": "autoimmune", "L12_PSORIASIS": "autoimmune",
    "CD2_PRIMARY_LYMPHOID_HEMATOPOIETIC_EXALLC": "lymphoid", "C3_NONHODGKIN_EXALLC": "lymphoid",
}

d = json.load(open(DL / "phewas" / "finngen_r12_12-54963054-G-A.json"))
if d["variant"]["varid"] != "12:54963054:G:A":
    raise RuntimeError("unexpected variant in PheWeb file")
res = pd.DataFrame(d["results"])
n_end = len(res)
# Plot order: FinnGen category, then endpoint name, over all endpoints (including those without a listed estimate).
res = res.sort_values(["category_index", "phenocode"]).reset_index(drop=True)
res["x_order"] = range(len(res))
tested = res[res.pval.notna()].copy()
thr = 0.05 / n_end
tested["signed_mlog10p"] = -tested.pval.apply(math.log10) * tested.beta.apply(lambda b: 1 if b > 0 else -1)
tested["passes_bonferroni"] = tested.pval < thr
tested["group"] = tested.phenocode.map(GROUP).fillna("other")
unassigned = tested[tested.passes_bonferroni & ~tested.phenocode.isin(GROUP)]
if len(unassigned):
    raise RuntimeError(f"endpoints pass the threshold but have no group: {list(unassigned.phenocode)}")
cols = ["phenocode", "phenostring", "category", "category_index", "x_order", "beta", "sebeta", "pval", "n_case", "n_control",
        "signed_mlog10p", "passes_bonferroni", "group"]
tested = tested[cols].sort_values(["category_index", "phenocode"]).reset_index(drop=True)
tested.to_csv(OUT / "phewas_R282C.tsv", sep="\t", index=False, float_format="%.6g")
cats = res.groupby("category_index").agg(start=("x_order", "min"), end=("x_order", "max"), category=("category", "first"))
cats.reset_index().to_csv(OUT / "phewas_categories.tsv", sep="\t", index=False)

sig = tested[tested.passes_bonferroni]
by = {g: sig[sig.group == g] for g in ("atopic", "autoimmune", "lymphoid")}
num = {"n_endpoints": n_end, "n_p05": len(tested), "bonferroni": thr, "n_bonferroni": len(sig),
       "n_by_group": {g: len(x) for g, x in by.items()},
       "n_positive_by_group": {g: int((x.beta > 0).sum()) for g, x in by.items()},
       "n_other_bonferroni": int((sig.group == "other").sum()),
       "lymphoma_subtypes": {r.phenocode: {"beta": r.beta, "p": r.pval, "n_case": int(r.n_case)}
                             for r in tested.itertuples()
                             if any(k in r.phenostring.lower() for k in ("lymphoma", "lymphoid", "leukaemia"))}}
json.dump(num, open(OUT / "numbers_phewas.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: v for k, v in num.items() if k != "lymphoma_subtypes"}, indent=1))
pd.set_option("display.width", 200)
print(sig[["phenocode", "beta", "pval", "group"]].sort_values("pval").to_string(index=False))
for k, v in sorted(num["lymphoma_subtypes"].items(), key=lambda kv: kv[1]["p"]):
    print(k, v)
