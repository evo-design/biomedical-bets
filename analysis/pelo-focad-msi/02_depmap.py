#!/usr/bin/env python3
"""DepMap 24Q4 analyses: PELO dependence in FOCAD-deleted versus MSI-high models, the TTC37/SKI decomposition,
sensitivity analyses and controls.

Definitions
  Models           one per patient (first ModelID per PatientID after sorting), with CRISPR, expression, copy number
                   and a signatures row; Normal, Fibroblast and B lymphoblast lineages removed
  FOCAD-deleted    OmicsCNGene (relative copy number) < 0.25
  MSI-high         OmicsSignatures MSIScore >= 20
  Held-out split   sha256(PatientID) / 2^256 >= 0.7 (30% of patients)
  TTC37/SKI loss   TTC37 intron poly-T (chr5:95507014, reference 11 repeats) <= 9, or a damaging SKIC2, SKIC3 or
                   SKIC8 mutation
  Regression       OLS of the Chronos gene effect on group indicators, lineage dummies (spanning the intercept),
                   the median gene effect of the model and MKI67 log2(TPM+1); HC3 standard errors, normal 95% CI

Outputs (results/): depmap_contrasts.tsv, depmap_group_means.tsv, depmap_models.tsv, depmap_genomewide.tsv,
depmap_permutation.tsv
"""
import hashlib
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
os.makedirs(RES, exist_ok=True)
DEP = PUBLIC / "data" / "depmap_24q4"
EX = DATA / "pelo-focad-msi" / "extract"

FOCAD_DEL = 0.25
MSI_HIGH = 20
POLYT_MAX = 9
HELDOUT_FRAC = 0.7
N_PERM = 10000
SEED = 20261225

rows = []


def log(*a):
    print(*a, flush=True)


def ols_hc3(y, X):
    """OLS coefficients and HC3 covariance."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    XtX_inv = np.linalg.pinv(X.T @ X)
    b = XtX_inv @ X.T @ y
    e = y - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    w = (e / np.clip(1 - h, 1e-8, None)) ** 2
    V = XtX_inv @ (X.T * w) @ X @ XtX_inv
    return b, V


def rec(analysis, subset, gene, term, n, n1, n2, est, se):
    z = est / se
    rows.append(dict(analysis=analysis, subset=subset, gene=gene, term=term, n=n, n1=n1, n2=n2,
                     estimate=est, se=se, lo95=est - 1.96 * se, hi95=est + 1.96 * se,
                     p_two_sided=2 * stats.norm.sf(abs(z))))
    log(f"{analysis:28s} {subset:22s} {gene:6s} {term:34s} n={n} ({n1} vs {n2}) "
        f"{est:+.3f} [{est - 1.96 * se:+.3f}, {est + 1.96 * se:+.3f}]")


# ------------------------------------------------------------------ inputs
mt = pd.read_csv(DEP / "Model.csv", low_memory=False).set_index("ModelID").sort_index()
sig = pd.read_csv(DEP / "OmicsSignatures.csv", index_col=0)
ge = pd.read_parquet(EX / "crispr_full.parquet")
cn = pd.read_csv(EX / "depmap_cn_sel.tsv", sep="\t", index_col=0)
ex = pd.read_csv(EX / "depmap_expr_sel.tsv", sep="\t", index_col=0)
ttc = pd.read_csv(EX / "depmap_ttc37_polyT.tsv", sep="\t", index_col=0)["TTC37_polyT"]
dmg = pd.read_csv(EX / "depmap_ski_dmg.tsv", sep="\t", index_col=0)
growth = pd.read_csv(EX / "depmap_growth.tsv", sep="\t", index_col=0)["growth"]

ids = mt.index.intersection(ge.index).intersection(ex.index).intersection(cn.index).intersection(sig.index)
m = mt.loc[ids].dropna(subset=["PatientID", "OncotreeLineage"])
m = m[~m["OncotreeLineage"].isin(["Normal", "Fibroblast", "B lymphoblast"])].sort_index().drop_duplicates("PatientID")
idx = m.index
log("eligible CRISPR models (one per patient):", len(idx))
if len(idx) < 1000:
    raise SystemExit("unexpectedly few eligible models")

test = m["PatientID"].map(lambda s: int(hashlib.sha256(s.encode()).hexdigest(), 16) / 2 ** 256 >= HELDOUT_FRAC)
F = cn.loc[idx, "FOCAD"] < FOCAD_DEL
H = sig.loc[idx, "MSIScore"] >= MSI_HIGH
med = ge.loc[idx].median(axis=1)
mki = ex.loc[idx, "MKI67"]
lin = m["OncotreeLineage"]
gr = growth.reindex(idx)
gr = gr.fillna(gr.median())
log(f"FOCAD-deleted {int(F.sum())}, MSI-high {int(H.sum())}, both {int((F & H).sum())}; held-out {int(test.sum())}")

polyT = ttc.reindex(idx)
dmgany = (dmg.reindex(idx).fillna(0)[["SKIC2", "SKIC3", "SKIC8"]] > 0).any(axis=1)


def groups(polyT_max=POLYT_MAX, use_coding=True):
    skidef = (polyT <= polyT_max).fillna(False)
    if use_coding:
        skidef = skidef | dmgany
    g = pd.Series("neither", index=idx)
    g[F & ~H] = "FOCAD_only"
    g[H & ~F & skidef] = "MSI_SKIdef"
    g[H & ~F & ~skidef] = "MSI_SKIintact"
    g[F & H] = "both"
    g[~F & ~H & skidef] = "neither_SKIdef"
    return g


def covariates(keep, extra="median+MKI67"):
    Z = pd.get_dummies(lin.loc[keep], dtype=float)  # lineage dummies span the intercept
    if extra == "median+MKI67":
        Z["median_effect"] = med.loc[keep].values
        Z["MKI67"] = mki.loc[keep].values
    elif extra == "growth":
        Z["growth"] = gr.loc[keep].values
    else:
        raise ValueError(extra)
    return Z.loc[:, (Z != 0).any(axis=0)]


def fit_vs_neither(gene, sub, label):
    """Each marker group against models with neither marker (separate fits, as in the original analysis)."""
    ii = idx[sub.values]
    for route, mask in [("either", F | H), ("FOCAD_only", F & ~H), ("MSI_only", H & ~F)]:
        keep = ii[((~F & ~H) | mask).loc[ii].values]
        x = mask.loc[keep].astype(float)
        Z = covariates(keep)
        b, V = ols_hc3(ge.loc[keep, gene].values, np.column_stack([x.values, Z.values]))
        rec("marker_vs_neither", label, gene, f"{route} vs neither", len(keep), int(x.sum()),
            int(len(keep) - x.sum()), b[0], np.sqrt(V[0, 0]))


def fit_route(gene, sub, label, extra="median+MKI67"):
    """FOCAD-only minus MSI-only, with models carrying neither marker included to estimate covariates."""
    ii = idx[sub.values]
    keep = ii[~(F & H).loc[ii].values]
    fo = (F & ~H).loc[keep].astype(float)
    ei = ((F | H) & ~(F & H)).loc[keep].astype(float)
    Z = covariates(keep, extra)
    b, V = ols_hc3(ge.loc[keep, gene].values, np.column_stack([fo.values, ei.values, Z.values]))
    rec("route_contrast" if extra == "median+MKI67" else "route_contrast_growth", label, gene,
        "FOCAD_only minus MSI_only", len(keep), int(fo.sum()), int(ei.sum() - fo.sum()), b[0], np.sqrt(V[0, 0]))
    return b[0]


def fit_groups(gene, g, sub, label):
    keep_mask = g.isin(["neither", "FOCAD_only", "MSI_SKIdef", "MSI_SKIintact"]) & sub
    keep = idx[keep_mask.values]
    gg = g.loc[keep]
    names = [c for c in ["FOCAD_only", "MSI_SKIdef", "MSI_SKIintact"] if (gg == c).any()]
    G = pd.DataFrame({c: (gg == c).astype(float) for c in names})
    Z = covariates(keep)
    b, V = ols_hc3(ge.loc[keep, gene].values, np.column_stack([G.values, Z.values]))
    nn = gg.value_counts()
    for a, c in [("FOCAD_only", None), ("MSI_SKIdef", None), ("MSI_SKIintact", None),
                 ("FOCAD_only", "MSI_SKIdef"), ("FOCAD_only", "MSI_SKIintact"), ("MSI_SKIdef", "MSI_SKIintact")]:
        if a not in names or (c and c not in names):
            continue
        w = np.zeros(b.shape[0])
        w[names.index(a)] = 1
        if c:
            w[names.index(c)] = -1
        rec("ttc37_groups", label, gene, f"{a} minus {c}" if c else f"{a} vs neither", len(keep), int(nn.get(a, 0)),
            int(nn.get(c, 0)) if c else int(nn.get("neither", 0)), float(w @ b), float(np.sqrt(w @ V @ w)))


ALL = pd.Series(True, index=idx)

# ------------------------------------------------------------------ 1. route gap (headline)
log("\n=== route gap ===")
for label, sub in [("discovery", ~test), ("held_out", test), ("all", ALL)]:
    fit_vs_neither("PELO", sub, label)
for label, sub in [("held_out", test), ("all", ALL)]:
    fit_route("PELO", sub, label)
    fit_route("PELO", sub, label, extra="growth")

# lineages that contain both FOCAD-only and MSI-only models (lineage confound check)
lin_fo = set(lin[F & ~H])
lin_mo = set(lin[H & ~F])
shared_route = sorted(lin_fo & lin_mo)
log("lineages with both FOCAD-only and MSI-only models:", shared_route)
fit_route("PELO", lin.isin(shared_route), "shared_lineages_route")

# ------------------------------------------------------------------ 2. TTC37 / SKI decomposition (exploratory)
log("\n=== TTC37/SKI groups ===")
g9 = groups()
for gene in ["PELO", "HBS1L"]:
    fit_groups(gene, g9, ALL, "all")
fit_groups("PELO", groups(9, use_coding=False), ALL, "polyT9_only")
fit_groups("PELO", groups(10), ALL, "polyT10_or_coding")
fit_groups("PELO", g9, test, "held_out")
shared_ski = sorted(set(lin[g9 == "FOCAD_only"]) & set(lin[g9 == "MSI_SKIdef"]))
log("lineages shared by FOCAD-only and MSI TTC37/SKI-lost:", shared_ski)
fit_groups("PELO", g9, lin.isin(shared_ski), "shared_lineages_ski")
for gene in ["HBS1L"]:
    fit_groups(gene, g9, test, "held_out")
    fit_groups(gene, g9, lin.isin(shared_ski), "shared_lineages_ski")

# ------------------------------------------------------------------ 3. controls
log("\n=== controls ===")
# method controls: WRN (MSI-high dependency) and PRMT5/MAT2A (MTAP loss, co-deleted with FOCAD on 9p21.3)
for gene in ["WRN", "PRMT5", "WDR77", "MAT2A"]:
    fit_route(gene, ALL, "all")
# calibration of the 9p21.3 controls: MTAP-deleted against MTAP-intact models, MSI-high models excluded
mtap_del = cn.loc[idx, "MTAP"] < FOCAD_DEL
for gene in ["PRMT5", "WDR77", "MAT2A"]:
    keep = idx[(~H).values]
    x = mtap_del.loc[keep].astype(float)
    b, V = ols_hc3(ge.loc[keep, gene].values, np.column_stack([x.values, covariates(keep).values]))
    rec("mtap_calibration", "all_non_MSI", gene, "MTAP deleted vs intact", len(keep), int(x.sum()),
        int(len(keep) - x.sum()), b[0], np.sqrt(V[0, 0]))
# neighbouring 9p21.3 genes: MTAP-deleted models that keep FOCAD
g9p = pd.Series("neither", index=idx)
g9p[F & ~H] = "FOCAD_only"
g9p[mtap_del & ~F & ~H] = "MTAPdel_FOCADkept"
g9p[H] = "MSI"
keep = idx[g9p.isin(["neither", "FOCAD_only", "MTAPdel_FOCADkept"]).values]
G = pd.DataFrame({c: (g9p.loc[keep] == c).astype(float) for c in ["FOCAD_only", "MTAPdel_FOCADkept"]})
b, V = ols_hc3(ge.loc[keep, "PELO"].values, np.column_stack([G.values, covariates(keep).values]))
nn = g9p.loc[keep].value_counts()
rec("ninep21_control", "all", "PELO", "MTAPdel_FOCADkept vs neither", len(keep), int(nn["MTAPdel_FOCADkept"]),
    int(nn["neither"]), b[1], np.sqrt(V[1, 1]))
w = np.zeros(b.shape[0]); w[0], w[1] = 1, -1
rec("ninep21_control", "all", "PELO", "FOCAD_only minus MTAPdel_FOCADkept", len(keep), int(nn["FOCAD_only"]),
    int(nn["MTAPdel_FOCADkept"]), float(w @ b), float(np.sqrt(w @ V @ w)))
log(f"FOCAD-only models with MTAP deleted: {int((F & ~H & mtap_del).sum())} of {int((F & ~H).sum())}")

# label permutation (negative control): shuffle FOCAD-only / MSI-only labels among marker-positive models
keep = idx[~(F & H).values]
fo = (F & ~H).loc[keep].astype(float).values
ei = ((F | H) & ~(F & H)).loc[keep].astype(float).values
Z = covariates(keep).values
y = ge.loc[keep, "PELO"].values
pos = np.where(ei == 1)[0]
obs = np.linalg.lstsq(np.column_stack([fo, ei, Z]), y, rcond=None)[0][0]
rng = np.random.default_rng(SEED)
null = np.empty(N_PERM)
for k in range(N_PERM):
    fp = np.zeros_like(fo)
    fp[rng.choice(pos, size=int(fo.sum()), replace=False)] = 1
    null[k] = np.linalg.lstsq(np.column_stack([fp, ei, Z]), y, rcond=None)[0][0]
p_perm = (1 + np.sum(null <= obs)) / (N_PERM + 1)
log(f"permutation: observed {obs:+.3f}; null mean {null.mean():+.3f}, sd {null.std():.3f}; one-sided p {p_perm:.4g}")
pd.DataFrame({"statistic": ["observed", "null_mean", "null_sd", "null_q025", "null_q975", "p_one_sided", "n_perm"],
              "value": [obs, null.mean(), null.std(), np.quantile(null, 0.025), np.quantile(null, 0.975), p_perm,
                        N_PERM]}).to_csv(RES / "depmap_permutation.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ 4. genome-wide view (all models)
log("\n=== genome-wide ===")


def genomewide(keep, x_cols, k):
    """Coefficient k and HC3 SE for every gene with complete data in `keep`."""
    Y = ge.loc[keep]
    Y = Y.loc[:, Y.notna().all(axis=0)]
    X = np.column_stack(x_cols + [covariates(keep).values])
    XtX_inv = np.linalg.pinv(X.T @ X)
    A = XtX_inv @ X.T
    B = A @ Y.values
    E = Y.values - X @ B
    h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    W = (E / np.clip(1 - h, 1e-8, None)[:, None]) ** 2
    se = np.sqrt((A[k] ** 2) @ W)
    return pd.DataFrame({"estimate": B[k], "se": se}, index=Y.columns)


keep = idx[~(F & H).values]
fo = (F & ~H).loc[keep].astype(float).values
ei = ((F | H) & ~(F & H)).loc[keep].astype(float).values
gw_route = genomewide(keep, [fo, ei], 0)
gw_either = genomewide(keep, [ei], 0)  # either marker (FOCAD-only or MSI-only) vs neither
gw = pd.DataFrame({"route_estimate": gw_route["estimate"], "route_t": gw_route["estimate"] / gw_route["se"],
                   "either_estimate": gw_either["estimate"], "either_t": gw_either["estimate"] / gw_either["se"]})
gw["either_rank"] = gw["either_t"].rank(method="min").astype(int)          # 1 = most negative (more dependent)
gw["route_rank_focad"] = gw["route_t"].rank(method="min").astype(int)      # 1 = most FOCAD-only-specific
gw["route_rank_msi"] = (-gw["route_t"]).rank(method="min").astype(int)     # 1 = most MSI-only-specific
gw.index.name = "gene"
gw.sort_index().to_csv(RES / "depmap_genomewide.tsv", sep="\t", float_format="%.6g")
for gname in ["PELO", "HBS1L", "WRN", "PRMT5", "WDR77", "MAT2A"]:
    r = gw.loc[gname]
    log(f"{gname}: either t {r.either_t:+.2f} rank {int(r.either_rank)} of {len(gw)}; route t {r.route_t:+.2f}, "
        f"FOCAD-side rank {int(r.route_rank_focad)}, MSI-side rank {int(r.route_rank_msi)}")

# ------------------------------------------------------------------ 5. group means and per-model table
tab = pd.DataFrame({"lineage": lin, "held_out": test, "FOCAD_cn": cn.loc[idx, "FOCAD"], "MTAP_cn": cn.loc[idx, "MTAP"],
                    "MSIScore": sig.loc[idx, "MSIScore"], "TTC37_polyT": polyT, "SKI_damaging": dmgany,
                    "group": g9, "PELO": ge.loc[idx, "PELO"], "HBS1L": ge.loc[idx, "HBS1L"],
                    "WRN": ge.loc[idx, "WRN"], "PRMT5": ge.loc[idx, "PRMT5"]})
tab["route"] = np.select([F & H, F, H], ["both", "FOCAD_only", "MSI_only"], "neither")
tab.index.name = "ModelID"
tab.sort_index().to_csv(RES / "depmap_models.tsv", sep="\t", float_format="%.6g")

mrows = []
for subset, sub in [("all", ALL), ("held_out", test)]:
    t = tab[sub.values]
    for col, lab in [("route", "route"), ("group", "group")]:
        for gname, s in t.groupby(col):
            mrows.append(dict(subset=subset, grouping=lab, group=gname, n=len(s), PELO_mean=s.PELO.mean(),
                              PELO_median=s.PELO.median(), HBS1L_mean=s.HBS1L.mean(),
                              frac_PELO_below_m1=(s.PELO < -1).mean(),
                              n_brain=int((s.lineage == "CNS/Brain").sum()),
                              n_bowel_uterus=int(s.lineage.isin(["Bowel", "Uterus"]).sum())))
gm = pd.DataFrame(mrows).sort_values(["subset", "grouping", "group"])
gm.to_csv(RES / "depmap_group_means.tsv", sep="\t", index=False, float_format="%.6g")
log(gm.to_string())

out = pd.DataFrame(rows)
out.to_csv(RES / "depmap_contrasts.tsv", sep="\t", index=False, float_format="%.6g")
log("done")
