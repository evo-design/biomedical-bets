"""Donor-level pseudobulk analysis of MAPK10 in the IPF studies of the Human Lung Cell Atlas.

Cell types: the atlas level-4 label (core studies; level 3 or 2 for cells annotated only that far) or the transferred
level-4 label (extension studies, which falls back to level 3 or 2 in the same way). IPF donors
include the one donor group labeled "End-stage lung fibrosis, unknown etiology"; controls are healthy or
tumor-adjacent lungs. A donor contributes a cell-type value only with at least 10 cells of that type.

Writes results/hlca_donors.tsv, hlca_compare.tsv, hlca_celltypes.tsv, hlca_ambient.tsv.
"""
import numpy as np
import pandas as pd

from common import (CIL_SC, FIB, INDEP, INT, IPF_CONDITIONS, MAIN, MIN_CELLS, RES, compare, core_label, ols, pb,
                    strip_label)

c = pd.read_parquet(INT / "hlca_panel_counts.parquet")
core = c.core_or_extension == "core"
core_ct = [core_label(a, b, d) for a, b, d in zip(c.ann_level_4, c.ann_level_3, c.ann_level_2)]
c["ct"] = [strip_label(x) for x in np.where(core, core_ct, c.transf_ann_level_4_label.astype(str))]
c["cond"] = np.where(c.lung_condition.isin(IPF_CONDITIONS), "IPF", "Healthy")
c["donor"] = c.study.astype(str) + "|" + c.donor_id.astype(str)
c["g_CIL"] = c[["g_" + g for g in CIL_SC]].sum(axis=1)

# ---- donor table
rows = []
for dn, d in c.groupby("donor", sort=True):
    AF, F = d[d.ct == "Alveolar fibroblasts"], d[d.ct.isin(FIB)]
    r = dict(donor=dn, study=d.study.iloc[0], cond=d.cond.iloc[0], n_cells=len(d), n_af=len(AF), n_fib=len(F),
             cil_frac=(d.ct == "Multiciliated").mean())
    for lab, X in [("AF", AF), ("F", F)]:
        for g in ["MAPK10", "COL1A1", "CIL"]:
            r[f"{lab}_{g}"] = pb(X, g) if len(X) >= MIN_CELLS else np.nan
    rows.append(r)
T = pd.DataFrame(rows)
T.to_csv(RES / "hlca_donors.tsv", sep="\t", index=False, float_format="%.6g")

# ---- IPF versus control comparisons
SETS = [("main_pooled", T[T.study.isin(MAIN)]), ("indep_pooled", T[T.study.isin(INDEP)])]
SETS += [(s, T[T.study == s]) for s in MAIN + INDEP]
METRICS = ["AF_MAPK10", "F_MAPK10", "AF_COL1A1", "F_COL1A1", "cil_frac"]
R = pd.DataFrame([compare(S, m, lab) for lab, S in SETS for m in METRICS])
R.to_csv(RES / "hlca_compare.tsv", sep="\t", index=False, float_format="%.6g")
print(R.round(4).to_string(), flush=True)

# ---- where MAPK10 sits: cell types in the two main studies (and in the other three)
out = []
for lab, S in [("main", c[c.study.isin(MAIN)]), ("indep", c[c.study.isin(INDEP)])]:
    tot = S.groupby("cond").g_MAPK10.sum()
    for (ct, cond), d in S.groupby(["ct", "cond"]):
        out.append(dict(set=lab, ct=ct, cond=cond, n=len(d), mapk10_cpm=pb(d, "MAPK10"),
                        detect=(d.g_MAPK10 > 0).mean(), umi_share=d.g_MAPK10.sum() / tot[cond]))
CT = pd.DataFrame(out)
CT.to_csv(RES / "hlca_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
show = CT[(CT.set == "main") & (CT.n >= 200)].pivot(index="ct", columns="cond", values=["mapk10_cpm", "umi_share"])
print(show.sort_values(("umi_share", "IPF"), ascending=False).head(10).round(3).to_string(), flush=True)

# ---- ambient RNA and cell-state checks in the alveolar fibroblasts of the two main studies
amb = []
mc = c[(c.ct == "Multiciliated") & c.study.isin(MAIN)]
ratio = pb(mc, "MAPK10") / pb(mc, "CIL")      # MAPK10 per ciliated-gene read in the likely ambient source
amb.append(dict(check="ciliated_mapk10_per_cil", study="main", cond="all", value=ratio))
for s in MAIN:
    S = T[T.study == s]
    for cond in ["Healthy", "IPF"]:
        x = S[S.cond == cond]
        amb.append(dict(check="af_mapk10_observed", study=s, cond=cond, value=x.AF_MAPK10.mean()))
        amb.append(dict(check="af_mapk10_ambient_expected", study=s, cond=cond, value=x.AF_CIL.mean() * ratio))
        cells = c[(c.study == s) & (c.ct == "Alveolar fibroblasts") & (c.cond == cond)]
        z = cells[cells.g_CIL == 0]
        amb.append(dict(check="af_cil0_cells_n", study=s, cond=cond, value=len(z)))
        amb.append(dict(check="af_cil0_cells_mapk10_cpm", study=s, cond=cond, value=pb(z, "MAPK10")))
    # donor regression: log2(AF MAPK10 + 1) ~ IPF, and ~ IPF + log2(AF ciliated-gene CPM + 1)
    S = S.dropna(subset=["AF_MAPK10", "AF_CIL"])
    y = np.log2(S.AF_MAPK10 + 1)
    ipf = (S.cond == "IPF").astype(float)
    b0, se0, p0, _ = ols(y, [ipf])
    b1, se1, p1, _ = ols(y, [ipf, np.log2(S.AF_CIL + 1)])
    amb += [dict(check="af_log2_ipf_raw", study=s, cond="IPF-Healthy", value=b0[1], p=p0[1]),
            dict(check="af_log2_ipf_ciladj", study=s, cond="IPF-Healthy", value=b1[1], p=p1[1])]
# alveolar fibroblasts without CTHRC1 reads (outside the activated subset), cells pooled within each study and group
for s in MAIN:
    AFs = c[(c.study == s) & (c.ct == "Alveolar fibroblasts")]
    for cond in ["Healthy", "IPF"]:
        d = AFs[(AFs.cond == cond) & (AFs.g_CTHRC1 == 0)]
        amb.append(dict(check="af_cthrc1neg_cells_n", study=s, cond=cond, value=len(d)))
        amb.append(dict(check="af_cthrc1neg_cells_mapk10_cpm", study=s, cond=cond, value=pb(d, "MAPK10")))
A = pd.DataFrame(amb)
A.to_csv(RES / "hlca_ambient.tsv", sep="\t", index=False, float_format="%.6g")
print(A.round(4).to_string(), flush=True)
