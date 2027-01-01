"""Donor bootstrap of the Pre -> Inf and Child -> Teen partial correlations with GTEx aging (t_AVG).

Donors are resampled with replacement within each age bin, separately in the Herring 10x v3 and Velmeshev 10x v2
cohorts and in all cohorts except multiome; 200 resamples (seed 1792). Reads the intermediates written by
01_compute.py and writes results/window_bootstrap.tsv.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.preprocessing import SplineTransformer

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

WORK = DATA / "cortex-aging-windows" / "work"
RES = HERE / "results"
rng = np.random.default_rng(1792)
G = pd.read_csv(WORK / "gtex_cortex_age_t.tsv", sep="\t", index_col=0).drop_duplicates("ensg").set_index("ensg")
G["t_AVG"] = (G["t_BA9"] + G["t_CTX"]) / 2
G_ok = G[(G.median_tpm_BA9 >= 1) & (G.median_tpm_CTX >= 1)]
SPAN = pd.read_csv(WORK / "gene_span.tsv", sep="\t").set_index("ensg")["span"]
Z = np.load(WORK / "pseudobulk.npz", allow_pickle=True)
pb, ncell, donor, cls, ensg, sym = Z["pb"], Z["ncell"], Z["donor"], Z["cls"], Z["ensg"], Z["sym"]
dmeta = pd.read_csv(WORK / "donor_meta.tsv", sep="\t", index_col=0)
dmeta.index = dmeta.index.astype(str)


def age_years(s):
    s = str(s).lower()
    if "lmp month" in s:
        return -1.0
    if "newborn" in s:
        return 0.0
    if "under-1-year" in s:
        return 0.5
    m = re.search(r"(\d+)-month", s)
    if m:
        return int(m.group(1)) / 12
    m = re.search(r"(\d+)-year", s)
    if m:
        return float(m.group(1))
    return np.nan


def bin_of(a):
    if a < 0:
        return "Pre"
    if a < 3:
        return "Inf"
    if a <= 12:
        return "Child"
    if a <= 20:
        return "Teen"
    return "Adult"


dmeta["age"] = dmeta["stage"].map(age_years)
dmeta["bin"] = dmeta["age"].map(bin_of)
mt = np.array([s.startswith("MT-") or s in ("MALAT1", "NEAT1") for s in sym])
lcpm = np.log2(pb / np.maximum(pb[:, ~mt].sum(1, keepdims=True), 1) * 1e6 + 1)
PB = pd.DataFrame({"donor": donor.astype(str), "cls": cls.astype(str), "ncell": ncell}).join(
    dmeta[["dataset", "assay", "bin"]], on="donor")
PB = PB[PB.ncell >= 20]


def spline_resid(y, C):
    st = SplineTransformer(n_knots=5, degree=3, include_bias=False)
    Xs = np.column_stack([np.ones(len(y))] + [st.fit_transform(C[:, [j]]) for j in range(C.shape[1])])
    return y - Xs @ np.linalg.lstsq(Xs, y, rcond=None)[0]


def corr_part(dv, me):
    df = pd.DataFrame({"dv": dv, "me": me}, index=ensg)
    df = df[~df.index.duplicated()]
    df = df[df.me >= 1.0].join(G_ok[["t_AVG", "mean_BA9"]], how="inner").join(SPAN, how="inner").dropna()
    C = np.column_stack([np.log10(df.span.values), df.me.values, df.mean_BA9.values])
    rx = spline_resid(stats.rankdata(df.dv.values).astype(float), C)
    ry = spline_resid(stats.rankdata(df.t_AVG.values).astype(float), C)
    return stats.pearsonr(rx, ry).statistic


SUBS = {"Herring_v3": PB[(PB.dataset == "Herring") & (PB.assay == "10x 3' v3")],
        "Velmeshev_v2": PB[(PB.dataset == "Velmeshev") & (PB.assay == "10x 3' v2")],
        "ALL": PB[PB.assay != "10x multiome"]}
rows = []
for sname, S in SUBS.items():
    for c in ["Ex", "Ex_L23", "Ex_L56", "Astro"]:
        for b1, b2 in [("Pre", "Inf"), ("Child", "Teen")]:
            sub = S[(S.cls == c) & S.bin.isin([b1, b2])]
            d1 = sub.donor[sub.bin == b1].unique()
            d2 = sub.donor[sub.bin == b2].unique()
            if len(d1) < 2 or len(d2) < 2:
                print("skip (fewer than 2 donors in a bin):", sname, c, b1, b2, flush=True)
                continue
            pos = {d: sub.index[sub.donor == d].values for d in np.concatenate([d1, d2])}

            def r_of(p1, p2):
                i1 = np.concatenate([pos[d] for d in p1])
                i2 = np.concatenate([pos[d] for d in p2])
                m1 = lcpm[i1].mean(0)
                m2 = lcpm[i2].mean(0)
                return corr_part(m2 - m1, 0.5 * (m1 + m2))

            r0 = r_of(d1, d2)
            bs = []
            for _ in range(200):
                p1 = rng.choice(d1, len(d1), replace=True)
                p2 = rng.choice(d2, len(d2), replace=True)
                if len(set(p1)) < 2 or len(set(p2)) < 2:
                    continue
                bs.append(r_of(p1, p2))
            bs = np.array(bs)
            rows.append(dict(subset=sname, cls=c, window=f"{b1}->{b2}", n1=len(d1), n2=len(d2), rho_partial_tAVG=r0,
                             n_boot=len(bs), ci_lo=np.quantile(bs, 0.025), ci_hi=np.quantile(bs, 0.975),
                             frac_same_sign=float(np.mean(np.sign(bs) == np.sign(r0)))))
            print(sname, c, b1, b2, round(r0, 4), flush=True)
pd.DataFrame(rows).to_csv(RES / "window_bootstrap.tsv", sep="\t", index=False)
print("DONE")
