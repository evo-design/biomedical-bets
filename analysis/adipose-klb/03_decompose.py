#!/usr/bin/env python3
"""Composition decomposition of the change in mixed-nuclei KLB minus FGFR1 after bariatric surgery (Loft et al.).

For each donor, mixed log2(CPM + 1) of gene A minus gene B is built from three cell groups (adipocytes, ASPC,
myeloid) as sum over groups of p_g * u_g * f_g / sum of p_g * u_g, with p the share of nuclei, u the counts per
nucleus and f the gene's fraction of the group's counts. The change from visit 2 (after the lifestyle programme,
before surgery) to visit 3 (after surgery) is split exactly into a proportions, a counts-per-nucleus and a
within-group term by Shapley averaging over the six orders in which the three factors can be switched.
Calibration: stable adipocyte genes minus FGFR1 (positive controls: the proportions term should carry most of the
change), genes distributed across the three groups like FGFR1 (negative controls: proportions term near 0), and 79
genes matched to KLB's adipocyte specificity and expression (null for KLB's within-group term).

Input: $BB_DATA/adipose-klb/work/loft_pseudobulk.npz from 02_singlenuc.py.
Writes results/loft_donors.tsv, results/loft_genes.tsv, results/loft_adipocyte_share.tsv, results/n03.json."""
import itertools

import numpy as np
import pandas as pd

from common import RES, WORK, boot_ci, dump

D = np.load(WORK / "loft_pseudobulk.npz", allow_pickle=False)
counts, nuclei = D["counts"], D["nuclei"]
genes = [str(g).strip('"') for g in D["genes"]]
donor, visit, group = D["donor"], D["visit"], D["group"]
gi = {g: i for i, g in enumerate(genes)}
GROUPS = ["Adipocytes", "ASPC", "Myeloid"]
VISITS = ["visit1", "visit2", "visit3"]
row = {(str(d), str(v), str(k)): i for i, (d, v, k) in enumerate(zip(donor, visit, group))}
donors = sorted({str(d) for d in donor})
complete = [d for d in donors if all((d, v, k) in row for v in VISITS for k in GROUPS)]
N = {}
N["n_donors_all"] = len(donors)
N["n_donors_complete"] = len(complete)
N["n_nuclei_total"] = int(nuclei.sum())
N["n_nuclei_complete"] = int(sum(nuclei[row[(d, v, k)]] for d in complete for v in VISITS for k in GROUPS))
N["n_adipocyte_nuclei_complete"] = int(sum(nuclei[row[(d, v, "Adipocytes")]] for d in complete for v in VISITS))


def factors(d, v, gidx):
    rows = [row[(d, v, k)] for k in GROUPS]
    n = nuclei[rows].astype(float)
    c = counts[rows].sum(axis=1)
    return n / n.sum(), c / n, counts[rows][:, gidx].T / c   # p (3), u (3), f (genes x 3)


def contrast(p, u, f):
    w = p * u
    y = np.log2(1e6 * (f * w).sum(axis=1) / w.sum() + 1)
    return y[0] - y[1]


def shapley(d, gA, gB, va="visit2", vb="visit3"):
    gidx = [gi[gA], gi[gB]]
    A = factors(d, va, gidx)
    B = factors(d, vb, gidx)
    contrib = np.zeros(3)
    for perm in itertools.permutations(range(3)):
        cur = list(A)
        prev = contrast(*cur)
        for j in perm:
            cur[j] = B[j]
            val = contrast(*cur)
            contrib[j] += (val - prev) / 6
            prev = val
    total = contrast(*B) - contrast(*A)
    assert abs(contrib.sum() - total) < 1e-9
    fa = np.log2(1e6 * A[2][:, 0] + 1)   # adipocyte group alone
    fb = np.log2(1e6 * B[2][:, 0] + 1)
    adip = (fb[0] - fb[1]) - (fa[0] - fa[1])
    return total, contrib[0], contrib[1], contrib[2], adip


def run(gA, gB="FGFR1", ds=None, va="visit2", vb="visit3"):
    ds = ds or complete
    return np.array([shapley(d, gA, gB, va, vb) for d in ds])   # donors x (total, prop, cnt, within, adip)


def summarise(R):
    tot, cp, cu, cf, adip = R.T
    return {"n": int(len(tot)), "total_mean": float(tot.mean()), "total_ci": boot_ci(tot, np.mean),
            "total_median": float(np.median(tot)), "n_total_up": int((tot > 0).sum()),
            "prop_mean": float(cp.mean()), "prop_ci": boot_ci(cp, np.mean), "n_prop_up": int((cp > 0).sum()),
            "cnt_mean": float(cu.mean()),
            "within_mean": float(cf.mean()), "within_ci": boot_ci(cf, np.mean), "n_within_up": int((cf > 0).sum()),
            "adip_median": float(np.median(adip)), "adip_ci": boot_ci(adip, np.median),
            "n_adip_up": int((adip > 0).sum()),
            "prop_share": float(cp.mean() / tot.mean()) if tot.mean() != 0 else float("nan")}


# headline: KLB - FGFR1, after surgery (visit 3) vs after lifestyle (visit 2)
R = run("KLB")
N["klb"] = summarise(R)
pd.DataFrame(R, columns=["total", "proportions", "counts_per_nucleus", "within_group", "adipocyte_only"],
             index=pd.Index(complete, name="donor")).to_csv(RES / "loft_donors.tsv", sep="\t", float_format="%.6g")
# other phases
N["klb_lifestyle"] = summarise(run("KLB", va="visit1", vb="visit2"))
N["klb_v3_vs_v1"] = summarise(run("KLB", va="visit1", vb="visit3"))
N["klb_no_pooled"] = summarise(run("KLB", ds=[d for d in complete if d not in ("Donor_25", "Donor_29")]))
# adipocyte share of captured counts per donor and visit
SH = pd.DataFrame({v: [counts[row[(d, v, "Adipocytes")]].sum() / sum(counts[row[(d, v, k)]].sum() for k in GROUPS)
                       for d in complete] for v in VISITS}, index=pd.Index(complete, name="donor"))
SH.to_csv(RES / "loft_adipocyte_share.tsv", sep="\t", float_format="%.6g")
for v in VISITS:
    N[f"adipocyte_rna_share_{v}"] = float(SH[v].median())
N["n_adipocyte_share_up_v2_v3"] = int((SH["visit3"] > SH["visit2"]).sum())

# calibration (a): controls minus FGFR1
CTRL = ["PLIN1", "PLIN4", "ADIPOQ", "LIPE", "PNPLA2", "GPD1", "CIDEC", "CIDEA", "PPARG", "LEP", "SLC2A4", "FASN",
        "ACACA", "SCD"]
rows = []
for g in ["KLB"] + CTRL:
    s = summarise(run(g))
    rows.append({"gene": g, **{k: v for k, v in s.items() if not isinstance(v, list)},
                 "prop_lo": s["prop_ci"][0], "prop_hi": s["prop_ci"][1],
                 "within_lo": s["within_ci"][0], "within_hi": s["within_ci"][1],
                 "total_lo": s["total_ci"][0], "total_hi": s["total_ci"][1]})
pd.DataFrame(rows).to_csv(RES / "loft_genes.tsv", sep="\t", index=False, float_format="%.6g")
STABLE = ["PLIN1", "PLIN4", "ADIPOQ", "LIPE", "PNPLA2", "CIDEA", "CIDEC"]  # the positive controls drawn in Fig. 2D
N["stable_prop_share_range"] = [min(r["prop_share"] for r in rows if r["gene"] in STABLE),
                                max(r["prop_share"] for r in rows if r["gene"] in STABLE)]
N["stable_genes"] = STABLE

# visit-2 distribution of counts across the three groups, pooled over complete donors
dist = np.zeros((len(genes), 3))
for d in complete:
    for j, k in enumerate(GROUPS):
        dist[:, j] += counts[row[(d, "visit2", k)]]
tot = dist.sum(axis=1)
share = np.divide(dist, tot[:, None], out=np.zeros_like(dist), where=tot[:, None] > 0)
cpm = tot / dist.sum() * 1e6
k_, f_ = gi["KLB"], gi["FGFR1"]
N["klb_adipocyte_share_v2"] = float(share[k_, 0])
N["fgfr1_group_share_v2"] = [float(v) for v in share[f_]]

# calibration (b): negative controls with an FGFR1-like distribution over the three groups (within tol on every
# group share) and expression within 2-fold; also a cruder rule matching the adipocyte share only
neg = {}
for tol in (0.03, 0.05):
    idx = [i for i in range(len(genes)) if i != f_ and np.all(np.abs(share[i] - share[f_]) < tol)
           and 0.5 * cpm[f_] < cpm[i] < 2 * cpm[f_]]
    P = np.array([run(genes[i])[:, 1].mean() for i in idx])
    neg[f"three_group_tol{tol}"] = {"n": len(idx), "prop_median": float(np.median(P)),
                                    "prop_abs_max": float(np.abs(P).max())}
idx = [i for i in range(len(genes)) if i != f_ and abs(share[i, 0] - share[f_, 0]) < 0.03
       and 0.5 * cpm[f_] < cpm[i] < 2 * cpm[f_]]
rng = np.random.default_rng(1)
idx = sorted(rng.choice(idx, size=min(200, len(idx)), replace=False).tolist())
P = np.array([run(genes[i])[:, 1].mean() for i in idx])
neg["adipocyte_share_only"] = {"n": len(idx), "prop_median": float(np.median(P))}
N["negative_controls"] = neg

# calibration (c): null of genes matched to KLB's adipocyte specificity (within 0.05) and expression (2-fold)
cand = [i for i in range(len(genes)) if i != k_ and abs(share[i, 0] - share[k_, 0]) < 0.05
        and 0.5 * cpm[k_] < cpm[i] < 2 * cpm[k_]]
M = np.array([[*run(genes[i])[:, :4].mean(axis=0), np.median(run(genes[i])[:, 4])] for i in cand])
kl = [R[:, j].mean() for j in range(4)] + [np.median(R[:, 4])]
N["matched_null"] = {"n": len(cand)}
for j, name in enumerate(["total", "proportions", "counts_per_nucleus", "within_group", "adipocyte_only"]):
    N["matched_null"][name] = {"klb": float(kl[j]), "null_median": float(np.median(M[:, j])),
                               "klb_percentile": float((M[:, j] < kl[j]).mean() * 100)}
dump(N, RES / "n03.json")
print(pd.DataFrame(rows)[["gene", "total_mean", "prop_mean", "within_mean", "prop_share"]].to_string())
