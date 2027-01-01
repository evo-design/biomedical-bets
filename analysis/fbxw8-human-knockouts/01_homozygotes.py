"""Step 1: observed and Hardy-Weinberg expected homozygotes for the FBXW8 frameshift in gnomAD v4.1, All of Us, and
FinnGen R12, with exact Poisson 95% intervals for the observed/expected ratio.

Expected homozygotes are ancestry-aware: the sum over genetic ancestry groups of N_g q_g^2, where N_g = AN_g / 2 and
q_g = AC_g / AN_g. In gnomAD the exome and genome data are summed, each over its top-level ancestry groups (the
sex-split and subset groups are excluded). FinnGen is one population, so N q^2 with N = AN / 2. Only totals are
written (no per-group homozygote counts).

For FinnGen, a sensitivity analysis sums N_b q_b^2 over its genotyping batches, whose allele frequencies differ.

Output (results/): homozygotes.tsv, finngen_batches.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from scipy.stats import chi2, poisson  # noqa: E402
from common import VID, load, write_tsv  # noqa: E402


def ci(o, e):
    lo = chi2.ppf(0.025, 2 * o) / 2 if o > 0 else 0.0
    hi = chi2.ppf(0.975, 2 * (o + 1)) / 2
    return lo / e, hi / e


rows = []
v = load("gnomad_r4_variant.json")["data"]["variant"]
if v["variant_id"] != VID:
    raise SystemExit(f"unexpected gnomAD variant {v['variant_id']}")
obs = exp = ac = an = 0
for part in ("exome", "genome"):
    x = v[part]
    pops = [p for p in x["populations"] if "_" not in p["id"] and ":" not in p["id"] and p["id"] not in ("XX", "XY")]
    if sum(p["an"] for p in pops) != x["an"]:
        raise SystemExit(f"gnomAD {part}: ancestry AN do not sum to the total")
    exp += sum((p["an"] / 2) * (p["ac"] / p["an"]) ** 2 for p in pops if p["an"] > 0)
    obs += x["homozygote_count"]
    ac += x["ac"]
    an += x["an"]
j = v["joint"]
if (j["ac"], j["an"], j["homozygote_count"]) != (ac, an, obs):
    raise SystemExit("gnomAD joint counts differ from exome + genome")
rows.append(dict(cohort="gnomAD v4.1", ac=ac, an=an, n=an // 2, af=ac / an, obs=obs, exp=exp,
                 note="joint filters: " + ",".join(j["filters"])))

a = load("allofus_variant.json")
groups = ["afr", "eas", "eur", "amr", "mid", "sas", "oth"]
if sum(a[g + "AlleleCount"] for g in groups) != a["totalAlleleCount"]:
    raise SystemExit("All of Us: group allele counts do not sum to the total")
exp_a = sum((a[g + "AlleleNumber"] / 2) * (a[g + "AlleleCount"] / a[g + "AlleleNumber"]) ** 2
            for g in groups if a[g + "AlleleNumber"] > 0)
rows.append(dict(cohort="All of Us", ac=a["totalAlleleCount"], an=a["totalAlleleNumber"],
                 n=a["totalAlleleNumber"] // 2, af=a["totalAlleleCount"] / a["totalAlleleNumber"],
                 obs=a["totalHomozygoteCount"], exp=exp_a, note=""))

f = load("finngen_r12_variant.json")["variant"]["annotation"]["annot"]
fac, fan, fhom2 = int(f["AC"]), int(f["AN"]), int(f["AC_Hom"])
fn = fan // 2
rows.append(dict(cohort="FinnGen R12", ac=fac, an=fan, n=fn, af=fac / fan, obs=fhom2 // 2, exp=fn * (fac / fan) ** 2,
                 note=f"imputed, INFO {float(f['INFO']):.3f}; AC_Hom counts alleles"))

# FinnGen batch sensitivity: allele frequency differs between genotyping batches, so a single pooled frequency
# understates the expected homozygotes. The per-batch counts (NS, AF, AC_Hom) are summed as given; they do not add up
# exactly to the release totals above, so the pooled expectation is recomputed on the same batch-level counts.
bat = sorted(k[3:] for k in f if k.startswith("NS_"))
B = pd.DataFrame({"batch": bat, "n": [int(f["NS_" + b]) for b in bat], "af": [float(f["AF_" + b]) for b in bat],
                  "hom": [int(f["AC_Hom_" + b]) // 2 for b in bat]})
if B.empty:
    raise SystemExit("FinnGen: no per-batch counts")
af_b = (B.n * B.af).sum() / B.n.sum()
fb = pd.DataFrame([dict(batches=len(B), n=int(B.n.sum()), obs=int(B.hom.sum()), af_min=B.af.min(), af_max=B.af.max(),
                        exp_within=float((B.n * B.af ** 2).sum()), exp_pooled=float(B.n.sum() * af_b ** 2))])
fb["ratio_within"] = fb.obs / fb.exp_within
fb["within_over_pooled"] = fb.exp_within / fb.exp_pooled
print(fb.to_string(), flush=True)
write_tsv(fb, "finngen_batches.tsv")

T = pd.DataFrame(rows)
pool = T[T.cohort.isin(["gnomAD v4.1", "All of Us"])]
T = pd.concat([T, pd.DataFrame([dict(cohort="gnomAD v4.1 + All of Us", ac=pool.ac.sum(), an=pool.an.sum(),
                                     n=pool.n.sum(), af=pool.ac.sum() / pool.an.sum(), obs=pool.obs.sum(),
                                     exp=pool.exp.sum(), note="independent cohorts")])], ignore_index=True)
T["ratio"] = T.obs / T.exp
T["lo95"], T["hi95"] = zip(*[ci(o, e) for o, e in zip(T.obs, T.exp)])
T["p_depletion"] = [poisson.cdf(o, e) for o, e in zip(T.obs, T.exp)]
print(T.to_string(), flush=True)
write_tsv(T, "homozygotes.tsv")
