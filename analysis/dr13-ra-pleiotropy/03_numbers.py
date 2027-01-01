"""Step 3. Collect every number the page shows into numbers.json (floats rounded to 6 significant digits)."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES, dump  # noqa: E402


def rnd(x):
    if isinstance(x, dict):
        return {k: rnd(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rnd(v) for v in x]
    if hasattr(x, "item"):
        x = x.item()
    if isinstance(x, float):
        if math.isnan(x):
            raise SystemExit("NaN in numbers")
        return float(f"{x:.6g}")
    return x


tags = pd.read_csv(RES / "allele_tags.tsv", sep="\t").set_index("allele")
ld = pd.read_csv(RES / "snp_ld.tsv", sep="\t")
db = pd.read_csv(RES / "dbds_snps.tsv", sep="\t").set_index("snp")
fg = pd.read_csv(RES / "finngen_snps.tsv", sep="\t")
pu = pd.read_csv(RES / "panukb_snps.tsv", sep="\t", dtype={"phecode": str})
pooled = pd.read_csv(RES / "pooled.tsv", sep="\t", dtype={"panukb": str})
ts = json.load(open(RES / "tags_summary.json"))
asc = json.load(open(RES / "assoc_summary.json"))

N = {"n_eur": ts["n_eur"], "n_dqb1_typed": int(tags.loc["DQB1*06:04", "n_typed"])}
N["ld"] = {f"{r.snp}|{r.allele}": {"r": r.r, "r2": r.r ** 2, "alt_freq": r.alt_freq, "allele_carriers": r.allele_carriers,
                                   "carriers_of_both": r.carriers_of_both} for r in ld.itertuples(index=False)}
N["dbds"] = {s: {"beta": db.at[s, "beta"], "se": db.at[s, "se"], "z": db.at[s, "z"], "p": db.at[s, "p"], "n": int(db.at[s, "n"]),
                 "counted_freq": db.at[s, "counted_freq"]} for s in db.index}
N["dbds_mhc_lead"] = ts["dbds_mhc_lead"]
N["alleles"] = {a: {"freq": tags.at[a, "freq"], "tag": tags.at[a, "tag"], "r2": tags.at[a, "r2"],
                    "aligned_z": tags.at[a, "aligned_z"]} for a in tags.index}
N["finngen"] = {}
for r in fg.itertuples(index=False):
    N["finngen"].setdefault(r.endpoint, {"n_cases": r.n_cases, "n_controls": r.n_controls})[r.snp] = {
        "beta": r.beta, "se": r.se, "p": r.p, "lo": r.beta - 1.96 * r.se, "hi": r.beta + 1.96 * r.se,
        "counted_freq": r.counted_freq}
N["panukb"] = {}
for r in pu.itertuples(index=False):
    N["panukb"].setdefault(r.phecode, {"n_cases": r.n_cases, "n_controls": r.n_controls})[r.snp] = {
        "beta": r.beta, "se": r.se, "p": r.p}
N["pooled"] = {}
for r in pooled.itertuples(index=False):
    N["pooled"].setdefault(r.snp, {})[r.name] = {"beta": r.beta, "OR": r.OR, "lo": r.lo, "hi": r.hi, "p": r.p,
                                                 "het_z": r.het_z, "het_p": r.het_p}
N["n_finngen_endpoints"] = int(fg["endpoint"].nunique())
N["n_panukb_phecodes"] = int(pu["phecode"].nunique())
ar = pd.read_csv(RES / "allele_ra.tsv", sep="\t")
N["n_alleles_tag_r2_09"] = int(len(ar))                      # alleles with frequency >= 1% and a tag of r^2 >= 0.9
N["n_alleles_tag_not_in_finngen"] = int((~ar["in_finngen"]).sum())
ar = ar[ar["in_finngen"]]
N["allele_ra"] = {r.allele: {"aligned_z": r.aligned_z, "ra_beta": r.ra_beta, "ra_se": r.ra_se, "ra_p": r.ra_p}
                  for r in ar.itertuples(index=False)}
N["contrast"] = asc["contrast"]
N["across"] = asc["across"]
N["across_any_id"] = asc["across_any_id"]
N["across_1302_for_0604"] = asc["across_1302_for_0604"]
N["n_ties_1302"] = asc["n_ties_1302"]

# Primary checks of the competing antibody hypothesis, read in FinnGen at the DRB1*13:02 tag (rs7451882-G): the
# hypothesis predicts protection (log OR < 0 at one-sided P < 0.05) from at least two of the three diseases treated
# with IL-1 blockers (gout, pericarditis, hidradenitis suppurativa), and lower hidradenitis and coronary heart disease.
ALPHA_ONE_SIDED = 0.05
IL1 = {"gout": "M13_GOUT", "pericarditis": "I9_PERICARD", "hidradenitis": "L12_HIDRADENITISSUP"}


def protect_p(ep):
    r = fg[(fg["endpoint"] == ep) & (fg["snp"] == "rs7451882")]
    if len(r) != 1:
        raise SystemExit(f"FinnGen {ep} at rs7451882: {len(r)} rows")
    b, p = float(r["beta"].iloc[0]), float(r["p"].iloc[0])
    return p / 2 if b < 0 else 1 - p / 2


one_sided = {k: protect_p(ep) for k, ep in IL1.items()}
one_sided["coronary"] = protect_p("I9_CHD")
n_il1 = sum(one_sided[k] < ALPHA_ONE_SIDED for k in IL1)
N["checks"] = {"snp": "rs7451882", "alpha_one_sided": ALPHA_ONE_SIDED, "one_sided_p": one_sided,
               "n_il1_protective": int(n_il1), "n_il1": len(IL1), "il1_rule_met": bool(n_il1 >= 2),
               "hidradenitis_lower": bool(one_sided["hidradenitis"] < ALPHA_ONE_SIDED),
               "coronary_lower": bool(one_sided["coronary"] < ALPHA_ONE_SIDED),
               "il1_protective": sorted(k for k in IL1 if one_sided[k] < ALPHA_ONE_SIDED)}
dump(rnd(N), HERE / "numbers.json")
print("numbers.json written")
