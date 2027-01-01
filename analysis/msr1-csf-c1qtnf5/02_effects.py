"""Plasma and cerebrospinal-fluid (CSF) effects of MSR1 R293X and of other MSR1-region variants.

Inputs: results/requests.tsv, results/series_variants.tsv (01_sets.py) and the summary-statistics windows in
DATA/msr1-csf-c1qtnf5/dl/rows (fetch_data.sh rows).
Outputs:
  results/r293x_plasma_csf.tsv  every locus protein at R293X (A allele): UK Biobank Olink plasma and CSF Olink effects
  results/r293x_somascan_csf.tsv  CSF SomaScan C1QTNF5 and the four MSR1 reagents at R293X
  results/series.tsv            11 MSR1-region variants, effects oriented to the allele that lowers plasma MSR1
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

RES = A / "results"
ROWS = DATA / "msr1-csf-c1qtnf5" / "dl" / "rows"
POS, EA, OA = 16155085, "A", "G"      # rs41341748 (R293X): A is the stop allele
GW = 5e-8                              # genome-wide significance

rq = pd.read_csv(RES / "requests.tsv", sep="\t", dtype={"chrom": str})
cache = {}


def rows(acc):
    if acc not in cache:
        r = rq[rq.accession == acc].iloc[0]
        f = ROWS / f"{acc}__{r.chrom}_{r.start}_{r.end}.tsv"
        d = pd.read_csv(f, sep="\t", dtype={"chromosome": str, "effect_allele": str, "other_allele": str})
        if d.empty:
            sys.exit(f"no rows in {f}")
        cache[acc] = d
    return cache[acc]


def at(acc, pos, ea, oa):
    """Effect of allele ea (against oa) at pos: beta, se, p, n; None if absent."""
    d = rows(acc)
    x = d[(d.base_pair_location == pos) & (((d.effect_allele == ea) & (d.other_allele == oa)) |
                                          ((d.effect_allele == oa) & (d.other_allele == ea)))]
    if len(x) == 0:
        return None
    if len(x) > 1:
        sys.exit(f"{acc}: several rows for {pos} {ea}/{oa}")
    x = x.iloc[0]
    b = float(x.beta) * (1 if x.effect_allele == ea else -1)
    n = float(x.n) if "n" in x and pd.notna(x.n) else np.nan
    return b, float(x.standard_error), float(x.p_value), n


def acc_of(protein, dataset):
    m = rq[(rq.protein == protein) & (rq.dataset == dataset)]
    if len(m) != 1:
        sys.exit(f"expected one {dataset} study for {protein}, found {len(m)}")
    return m.accession.iloc[0]


# 1. R293X: plasma and CSF Olink for every locus protein
out = []
for p in sorted(rq[rq.dataset == "olink_plasma"].protein):
    bp, sp, pp, npl = at(acc_of(p, "olink_plasma"), POS, EA, OA)
    bc, sc, pc, ncs = at(acc_of(p, "olink_csf"), POS, EA, OA)
    out.append(dict(protein=p, plasma_beta=bp, plasma_se=sp, plasma_z=bp / sp, plasma_p=pp, plasma_n=npl,
                    csf_beta=bc, csf_se=sc, csf_z=bc / sc, csf_p=pc, csf_n=ncs, ratio=bc / bp,
                    plasma_gw=pp < GW))
t1 = pd.DataFrame(out).sort_values("plasma_beta", ascending=False).reset_index(drop=True)
t1.to_csv(RES / "r293x_plasma_csf.tsv", sep="\t", index=False, float_format="%.6g")
print(t1[["protein", "plasma_beta", "plasma_z", "csf_beta", "csf_z", "csf_p", "ratio"]].round(3).to_string(index=False))

# 2. R293X: CSF SomaScan
so = []
for _, r in rq[rq.dataset == "soma_csf"].iterrows():
    b, s, p, n = at(r.accession, POS, EA, OA)
    trait = pd.read_csv(RES / "studies.tsv", sep="\t", dtype=str).set_index("accession").loc[r.accession, "trait"]
    so.append(dict(protein=r.protein, accession=r.accession, reagent=trait, beta=b, se=s, z=b / s, p=p, n=n))
t2 = pd.DataFrame(so).sort_values(["protein", "accession"]).reset_index(drop=True)
t2.to_csv(RES / "r293x_somascan_csf.tsv", sep="\t", index=False, float_format="%.6g")
print(t2[["protein", "reagent", "beta", "z", "p"]].to_string(index=False))

# 3. Allelic series: each variant oriented to the allele that lowers plasma MSR1
sv = pd.read_csv(RES / "series_variants.tsv", sep="\t")
pm = rows(acc_of("MSR1", "olink_plasma"))
ser = []
for _, v in sv.iterrows():
    x = pm[pm.base_pair_location == v.pos]
    if len(x) != 1:
        sys.exit(f"{v.rsid}: {len(x)} plasma MSR1 rows")
    x = x.iloc[0]
    low, high = (x.effect_allele, x.other_allele) if x.beta < 0 else (x.other_allele, x.effect_allele)
    eaf = float(x.effect_allele_frequency)
    rec = dict(rsid=v.rsid, pos=v.pos, lowering_allele=low, other_allele=high,
               lowering_allele_freq=eaf if low == x.effect_allele else 1 - eaf)
    for p in ("MSR1", "C1QTNF5", "LGALS3BP"):
        for ds, lab in (("olink_plasma", "plasma"), ("olink_csf", "csf")):
            e = at(acc_of(p, ds), v.pos, low, high)
            rec[f"{lab}_{p}_beta"], rec[f"{lab}_{p}_z"], rec[f"{lab}_{p}_p"] = (
                (e[0], e[0] / e[1], e[2]) if e else (np.nan, np.nan, np.nan))
    ser.append(rec)
t3 = pd.DataFrame(ser)
t3.to_csv(RES / "series.tsv", sep="\t", index=False, float_format="%.6g")
print(t3[["rsid", "lowering_allele", "lowering_allele_freq", "plasma_MSR1_beta", "plasma_C1QTNF5_beta",
          "plasma_LGALS3BP_beta", "csf_C1QTNF5_beta", "csf_LGALS3BP_beta"]].round(3).to_string(index=False))
for p in ("C1QTNF5", "LGALS3BP"):
    r = stats.spearmanr(t3.plasma_MSR1_beta, t3[f"plasma_{p}_beta"])
    print(f"Spearman plasma MSR1 vs {p} over {len(t3)} variants: rho {r.statistic:.3f}, p {r.pvalue:.3g}")
