"""UK Biobank exome burden of PLOD2 loss-of-function variants (Genebass) for osteoarthritis, and its power.

    python3 -I analysis/plod2-osteoarthritis/03_ukb.py

The Finnish stop-gained allele is essentially absent outside Finland, so UK Biobank can only test the pooled rarer
PLOD2 predicted loss-of-function (pLoF) variants. Genebass reports gene-level SAIGE-GENE burden P values but no odds
ratio, so we report direction and P, and compute the power the test had: carriers = 2 x CAF x N, expected carrier cases
under a given odds ratio, and a one-sided test at alpha 0.05 on the log odds ratio (normal approximation).
Writes results/ukb.json.
"""
import json
import math
import sys
from pathlib import Path

from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "plod2-osteoarthritis"
DL = DATA / SLUG / "dl" / "genebass"
OUT = REPO / "analysis" / SLUG / "results"

phen = {p["analysis_id"]: p for p in json.load(open(DL / "phenotypes.json"))}
pw = json.load(open(DL / "plod2_phewas_pLoF.json"))["phewas"]
qc = {m["annotation"]: m for m in json.load(open(DL / "plod2_gene_analysis_qc.json"))}
plof = qc["pLoF"]

WANT = {  # Genebass analysis id -> label
    "icd_first_occurrence-131870-both_sexes--": "hip osteoarthritis (M16)",
    "icd_first_occurrence-131872-both_sexes--": "knee osteoarthritis (M17)",
    "categorical-20002-both_sexes-1465-": "osteoarthritis, self-reported",
}


def aid(r):
    return f"{r['trait_type']}-{r['phenocode']}-{r['pheno_sex']}-{r['coding']}-{r['modifier']}"


rows = {aid(r): r for r in pw}
# Genebass gene-level QC: a gene's burden results are kept only if the lambda GC of its synonymous burden test across
# phenotypes is at least 0.75 (Karczewski et al. 2022); the pLoF lambda GC is reported alongside.
res = {"n_variants": None, "CAF": plof["CAF"], "keep_gene_burden": plof["keep_gene_burden"],
       "lambda_gc_burden": plof["annotation_lambda_gc_burden"],
       "lambda_gc_burden_synonymous": plof["synonymous_lambda_gc_burden"], "traits": {}}
for a, label in WANT.items():
    if a not in rows:
        raise SystemExit(f"ERROR: {a} not in the Genebass PLOD2 pLoF results")
    r, p = rows[a], phen[a]
    n1, n0 = float(p["n_cases"]), float(p["n_controls"])
    res["n_variants"] = int(r["total_variants"])
    # expected allele count among cases (CAF x cases); Genebass sets aside results below 50 as poorly calibrated
    res["traits"][a] = {"label": label, "description": p["description"], "n_cases": int(n1), "n_controls": int(n0),
                        "burden_p": r["Pvalue_Burden"], "burden_beta": r["BETA_Burden"], "skato_p": r["Pvalue"],
                        "expected_ac_cases": res["CAF"] * n1}

# Power for hip osteoarthritis, the endpoint with the largest FinnGen effect.
hip = res["traits"]["icd_first_occurrence-131870-both_sexes--"]
n1, n0 = hip["n_cases"], hip["n_controls"]
N = n1 + n0
carriers = 2 * res["CAF"] * N
res["N"] = N
res["carriers_est"] = carriers
p0 = n1 / N
res["power"] = {}
lof = json.load(open(OUT / "lof.json"))
for key, OR in (("finngen_hip", lof["endpoints"]["M13_ARTHTROSIS_COX"]["OR"]),
                ("finngen_any", lof["endpoints"]["M13_ARTHROSIS_INCLAVO"]["OR"])):
    o1 = OR * p0 / (1 - p0)
    p1 = o1 / (1 + o1)
    a = carriers * p1               # carrier cases under the alternative
    b = carriers - a
    c = n1 - a
    d = n0 - b
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    power = norm.cdf(abs(math.log(OR)) / se - norm.ppf(0.95))
    res["power"][key] = {"OR": OR, "carrier_cases_null": carriers * p0, "carrier_cases_alt": a, "se_logor": se,
                         "power": power}
json.dump(res, open(OUT / "ukb.json", "w"), indent=1, sort_keys=True)
print(json.dumps(res, indent=1))
