"""CHRM3 RNA in D1 and D2 spiny-neuron nuclei of the striosome and matrix compartments, in three labelled cohorts and
one cohort with marker-defined compartments.

Labelled cohorts (author labels): GSE225158 (caudate and putamen; celltype2), GSE327450 (caudate; nucleus accumbens
reported separately), SEA-AD caudate 10x (taxonomy supertypes, nuclei used in the authors' analysis).
For each: detection (at least one CHRM3 count) and pooled CPM by class and compartment; per-donor D1 contrast (donors
with at least 20 D1 nuclei in each compartment); detection by within-cohort depth quintile; logistic regression of
detection on compartment with log10 depth and donor fixed effects; D1 nuclei without DRD2, PENK or ADORA2A counts.
Marker-defined compartments (no CHRM3 used): striosome-like D1 = KCNIP1+ EPHA4-, matrix-like D1 = EPHA4+ KCNIP1-,
applied to GSE293075 (author SPN singlets, DRD1+ DRD2-) and, as a check, to SEA-AD D1 nuclei.
Outputs: results/cohort_groups.tsv, results/cohort_summary.tsv, results/cohort_donors.tsv, results/cohort_quintiles.tsv,
results/marker_rule.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.genmod import families  # statsmodels.api fails to import under pandas 3
import statsmodels.formula.api as smf

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
W = DATA / "chrm3-striosome" / "work"


def load():
    out = {}
    c = pd.read_csv(W / "cells_GSE225158.tsv.gz", sep="\t", low_memory=False)
    lab = {"D1-Matrix": ("D1", "matrix"), "D1-Striosome": ("D1", "striosome"), "D2-Matrix": ("D2", "matrix"), "D2-Striosome": ("D2", "striosome")}
    c = c[c.celltype2.isin(lab)].copy()
    c["cls"] = c.celltype2.map(lambda v: lab[v][0])
    c["comp"] = c.celltype2.map(lambda v: lab[v][1])
    c["donor"] = c.Case.astype(str)
    c["depth"] = c.umi
    out["GSE225158"] = c
    c = pd.read_csv(W / "cells_GSE327450.tsv.gz", sep="\t", low_memory=False)
    lab = {"D1 matrix MSN": ("D1", "matrix"), "D1 striosome MSN": ("D1", "striosome"), "D2 matrix MSN": ("D2", "matrix"), "D2 striosome MSN": ("D2", "striosome")}
    c = c[c.Celltype.isin(lab)].copy()
    c["cls"] = c.Celltype.map(lambda v: lab[v][0])
    c["comp"] = c.Celltype.map(lambda v: lab[v][1])
    c["donor"] = c.donor.astype(str)
    c["depth"] = c["lib"]
    out["GSE327450_caudate"] = c[c.region == "Caudate"].copy()
    out["GSE327450_accumbens"] = c[c.region != "Caudate"].copy()
    c = pd.read_csv(W / "cells_SEAAD10X.tsv.gz", sep="\t", low_memory=False)
    c = c[c["Used in analysis"] == True].copy()  # noqa: E712
    lab = {"STRd D1 Matrix MSN": ("D1", "matrix"), "STRd D1 Striosome MSN": ("D1", "striosome"),
           "STRd D2 Matrix MSN": ("D2", "matrix"), "STRd D2 Striosome MSN": ("D2", "striosome")}
    c = c[c.Supertype.isin(lab)].copy()
    c["cls"] = c.Supertype.map(lambda v: lab[v][0])
    c["comp"] = c.Supertype.map(lambda v: lab[v][1])
    c["donor"] = c.donor_label.astype(str)
    c["depth"] = c.tot
    out["SEAAD10X"] = c
    return out


groups, summ, donors, quint = [], [], [], []
for name, c in load().items():
    c = c.copy()
    c["pos"] = (c.CHRM3 > 0).astype(int)
    for (cl, cp), s in c.groupby(["cls", "comp"]):
        groups.append(dict(cohort=name, cls=cl, comp=cp, n=len(s), det=int(s.pos.sum()), frac=s.pos.mean(),
                           cpm=s.CHRM3.sum() / s.depth.sum() * 1e6, median_depth=float(s.depth.median()),
                           n_donors=s.donor.nunique()))
    g = pd.DataFrame([x for x in groups if x["cohort"] == name]).set_index(["cls", "comp"])
    d1 = c[c.cls == "D1"].copy()
    d1["strio"] = (d1.comp == "striosome").astype(int)
    d1["lu"] = np.log10(d1.depth)
    r = dict(cohort=name, n_donors=c.donor.nunique(),
             d1_cpm_ratio_matrix_over_strio=g.loc[("D1", "matrix"), "cpm"] / g.loc[("D1", "striosome"), "cpm"],
             d2_over_d1_cpm_matrix=g.loc[("D2", "matrix"), "cpm"] / g.loc[("D1", "matrix"), "cpm"],
             d2_over_d1_cpm_strio=g.loc[("D2", "striosome"), "cpm"] / g.loc[("D1", "striosome"), "cpm"],
             d1_diff_pp=100 * (g.loc[("D1", "matrix"), "frac"] - g.loc[("D1", "striosome"), "frac"]))
    if d1.donor.nunique() > 1:
        fe = smf.glm("pos ~ strio + lu + C(donor)", data=d1.reset_index(drop=True), family=families.Binomial()).fit()
        r["or_strio_depth_donor"] = float(np.exp(fe.params["strio"]))
        lo, hi = np.exp(fe.conf_int().loc["strio"])
        r["or_lo"], r["or_hi"] = float(lo), float(hi)
    s = d1[(d1.DRD2 == 0) & (d1.PENK == 0) & (d1.ADORA2A == 0)]
    r["strict_d1_n"] = len(s)
    r["strict_d1_diff_pp"] = 100 * (s.pos[s.strio == 0].mean() - s.pos[s.strio == 1].mean())
    pdn = d1.groupby("donor").apply(lambda t: pd.Series({"nM": int((t.strio == 0).sum()), "nS": int((t.strio == 1).sum()),
                                                         "det_M": t.pos[t.strio == 0].mean(), "det_S": t.pos[t.strio == 1].mean()}),
                                    include_groups=False)
    pdn["diff_pp"] = 100 * (pdn.det_M - pdn.det_S)
    el = pdn[(pdn.nM >= 20) & (pdn.nS >= 20)]
    r["donors_eligible"] = len(el)
    r["donors_matrix_higher"] = int((el.diff_pp > 0).sum())
    r["donor_median_diff_pp"] = float(el.diff_pp.median()) if len(el) else np.nan
    for dn, t in el.iterrows():
        donors.append(dict(cohort=name, donor=dn, **t.to_dict()))
    # leave out the eligible donor with the largest matrix-minus-striosome difference
    if len(el) >= 3 and "or_strio_depth_donor" in r:
        top = el.diff_pp.idxmax()
        d1x = d1[d1.donor != top].reset_index(drop=True)
        fe = smf.glm("pos ~ strio + lu + C(donor)", data=d1x, family=families.Binomial()).fit()
        r["drop_top_donor"] = top
        r["drop_top_donor_det_M"], r["drop_top_donor_det_S"] = float(el.loc[top, "det_M"]), float(el.loc[top, "det_S"])
        r["or_strio_drop_top_donor"] = float(np.exp(fe.params["strio"]))
        lo, hi = np.exp(fe.conf_int().loc["strio"])
        r["or_drop_lo"], r["or_drop_hi"] = float(lo), float(hi)
    d1["q"] = pd.qcut(d1.depth, 5, labels=False, duplicates="drop")
    for (q, st), t in d1.groupby(["q", "strio"]):
        quint.append(dict(cohort=name, quintile=int(q) + 1, comp="striosome" if st else "matrix", n=len(t),
                          frac=t.pos.mean(), median_depth=float(t.depth.median())))
    qq = pd.DataFrame([x for x in quint if x["cohort"] == name]).pivot(index="quintile", columns="comp", values="frac")
    r["quintiles_matrix_higher"] = int((qq.matrix > qq.striosome).sum())
    r["n_quintiles"] = len(qq)
    summ.append(r)
    print(name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)

pd.DataFrame(groups).to_csv(R / "cohort_groups.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(summ).to_csv(R / "cohort_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(donors).to_csv(R / "cohort_donors.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(quint).to_csv(R / "cohort_quintiles.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- marker-defined compartments
rows = []


def rule(name, c, d1mask, unit):
    k, e, ch = (c.KCNIP1 > 0).to_numpy(), (c.EPHA4 > 0).to_numpy(), (c.CHRM3 > 0).to_numpy()
    s_like, m_like = d1mask & k & ~e, d1mask & e & ~k
    units = pd.Series(unit)
    up = n = 0
    for u in sorted(units[d1mask].unique()):
        i = (units == u).to_numpy()
        if (m_like & i).sum() >= 10 and (s_like & i).sum() >= 10:
            n += 1
            up += int(ch[m_like & i].mean() > ch[s_like & i].mean())
    r = dict(cohort=name, n_d1=int(d1mask.sum()), n_matrix_like=int(m_like.sum()), n_strio_like=int(s_like.sum()),
             frac_matrix_like=ch[m_like].mean(), frac_strio_like=ch[s_like].mean(),
             diff_pp=100 * (ch[m_like].mean() - ch[s_like].mean()), units_matrix_higher=up, units=n)
    rows.append(r)
    print(r, flush=True)


c = pd.read_csv(W / "cells_GSE293075.tsv.gz", sep="\t", low_memory=False)
spn = ((c.newannot == "SPN") & (c.doublet_status == "Singlet")).to_numpy()
unit = (c.Age.astype(str) + "_" + c.PMI.astype(str) + "_" + c.Sex + "_" + c.Race).to_numpy()   # one unit per donor
rule("GSE293075", c, spn & (c.DRD1 > 0).to_numpy() & (c.DRD2 == 0).to_numpy(), unit)
c = load()["SEAAD10X"]
rule("SEAAD10X", c, (c.cls == "D1").to_numpy(), c.donor.to_numpy())
pd.DataFrame(rows).to_csv(R / "marker_rule.tsv", sep="\t", index=False, float_format="%.6g")
