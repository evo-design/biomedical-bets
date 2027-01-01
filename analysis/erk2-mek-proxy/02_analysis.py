#!/usr/bin/env python3
"""Step 02: every regression, prediction and scan quoted on the page.

Reads DATA/erk2-mek-proxy/extract/ (step 01) and writes analysis/erk2-mek-proxy/results/:
  contrasts.tsv       adjusted ERK2-minus-ERK1 contrasts (rank OLS, lineage indicators, HC3) under each specification,
                      with the ERK2 and ERK1 coefficients and the ERK2 coefficient's own interval
  holdout.tsv         whole-lineage hold-out ridge predictions: percent change in RMSE when a dependency is added,
                      with lineage-bootstrap intervals
  holdout_perm.tsv    within-lineage permutation null for the ERK2 hold-out gain (GDSC2)
  scan_gdsc2.tsv      lineage-adjusted partial Spearman of every gene's CRISPR effect with GDSC2 MEK-panel sensitivity
  concordance.tsv     agreement of MAPK1 and MAPK3 scores between CRISPR pipelines and RNAi
  assay_scores.tsv    per-line Chronos, DEMETER2 and Project Score values for MAPK1 and MAPK3 (figure 2)
  numbers_02.json     every value quoted in the text

Eligible lines (step 01), then: Tahoe-100M donors excluded (the discovery set) unless stated; one model per donor (first
ModelID); lineages with at least 3 donors (drug-response analyses only; the assay-agreement comparisons and
the spread of Chronos scores include Tahoe-100M donors and use no minimum lineage size). Rank regression: all
variables ranked and standardized, ordinary least squares with lineage indicators, HC3 errors. Prediction: ridge
(penalty 3, train-fold standardization, train-fold outcome mean), each lineage held out in turn; outcome mean -AUC over
the complete MEK panel.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS  # statsmodels.api fails to import under pandas 3
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
EXT = DATA / "erk2-mek-proxy" / "extract"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

COV = ["MPAS", "prolif", "RNA_MAPK1", "RNA_MAPK3", "mut_KRAS", "mut_NRAS", "mut_HRAS", "mut_BRAF"]
FIVE = ["dep_KRAS", "dep_BRAF", "dep_MAP2K1", "dep_MAP2K2", "dep_SHOC2"]
BASE = ["prolif", "MPAS", "RNA_MAPK1", "RNA_MAPK3", "mut_KRAS", "mut_NRAS", "mut_HRAS", "mut_BRAF"]
LAMBDA = 3.0
NBOOT = 2000
NPERM = 1000
N = {}

z = pd.read_csv(EXT / "lines.tsv", sep="\t", index_col=0, low_memory=False)
z.index = z.index.astype(object)
for c in ("PatientID", "OncotreeLineage", "SangerModelID"):
    z[c] = z[c].astype(object)
z = z.sort_index()
nt = z[~z.tahoe]
N["n_eligible_models"] = len(z)
N["n_tahoe_donors"] = int(z.loc[z.tahoe, "PatientID"].nunique())


def one_per_donor(t, cols):
    q = t.dropna(subset=cols).sort_index().drop_duplicates("PatientID")
    return q[q.groupby("OncotreeLineage").PatientID.transform("size") >= 3]


# ---------------------------------------------------------------- rank regressions
rows = []


def joint(t, k, gen, cov, label):
    cols = [f"y{k}", f"bg{k}"] + cov + [gen + "_MAPK1", gen + "_MAPK3"]
    q = one_per_donor(t, cols)
    X = q[cols].rank()
    X = (X - X.mean()) / X.std().replace(0, 1)
    D = pd.get_dummies(q.OncotreeLineage, dtype=float)
    Xr = pd.concat([X.drop(columns=f"y{k}"), D], axis=1)
    fit = OLS(X[f"y{k}"], Xr).fit(cov_type="HC3")
    names = list(fit.params.index)
    c = np.zeros(len(names))
    c[names.index(gen + "_MAPK1")] = 1
    c[names.index(gen + "_MAPK3")] = -1
    tt = fit.t_test(c)
    lo, hi = tt.conf_int()[0]
    ci = fit.conf_int().loc[gen + "_MAPK1"]
    r = dict(screen=f"GDSC{k}", label=label, n=len(q), lineages=q.OncotreeLineage.nunique(),
             b_erk2=float(fit.params[gen + "_MAPK1"]), b_erk2_lo=float(ci.iloc[0]), b_erk2_hi=float(ci.iloc[1]),
             b_erk1=float(fit.params[gen + "_MAPK3"]), diff=float(tt.effect.item()), lo=float(lo), hi=float(hi),
             p=float(tt.pvalue.item()))
    rows.append(r)
    print(f"GDSC{k} {label}: n={r['n']} diff={r['diff']:.4f} [{lo:.4f}, {hi:.4f}] bERK2={r['b_erk2']:.4f}", flush=True)


for k in (2, 1):
    joint(nt, k, "dep", COV, "full")
    joint(nt, k, "dep", ["MPAS", "prolif"], "lineage_background_prolif_mpas")
    joint(nt, k, "dep", [], "lineage_background")
    joint(nt, k, "rnai", COV, "rnai_full")
    joint(nt[(nt.OncotreeLineage != "Skin") & (nt.mut_BRAF.fillna(0) == 0)], k, "dep", COV, "no_skin_no_braf_hotspot")
    joint(nt, k, "dep", COV + FIVE, "plus_five")
    for g in FIVE + ["dep_RAF1"]:
        joint(nt, k, "dep", COV + [g], "plus_" + g.replace("dep_", ""))
    joint(z, k, "dep", COV, "full_including_tahoe")
    joint(nt, k, "ps", COV, "projectscore_full")
    joint(nt, k, "ps", [], "projectscore_lineage_background")
    joint(nt[nt.ps_MAPK1.notna()], k, "dep", COV, "chronos_on_projectscore_lines")
    if k == 2:
        # which CRISPR libraries underlie DepMap's Chronos scores for the Project Score comparison lines
        qps = one_per_donor(nt, ["y2", "bg2"] + COV + ["ps_MAPK1", "ps_MAPK3", "dep_MAPK1", "dep_MAPK3"])
        lib = qps.crispr_libraries.fillna("none")
        N["ps_lines_n"] = len(qps)
        N["ps_lines_ky_only"] = int((lib == "KY").sum())
        N["ps_lines_with_avana"] = int(lib.str.contains("AV").sum())
        N["ps_lines_with_ky"] = int(lib.str.contains("KY").sum())
ct = pd.DataFrame(rows).sort_values(["screen", "label"])
ct.to_csv(RES / "contrasts.tsv", sep="\t", index=False, float_format="%.6g")


# ---------------------------------------------------------------- whole-lineage hold-out ridge
def cv_pred(q, ycol, feats):
    res = pd.Series(np.nan, index=q.index, dtype=float)
    lin = q.OncotreeLineage.to_numpy(dtype=object)
    for L in sorted(set(lin)):
        te = lin == L
        tr = ~te
        Xa = q[feats].to_numpy(dtype=float)
        mu = Xa[tr].mean(0)
        sd = Xa[tr].std(0, ddof=1)
        sd[sd == 0] = 1
        Xtr = (Xa[tr] - mu) / sd
        Xte = (Xa[te] - mu) / sd
        yv = q[ycol].to_numpy(dtype=float)
        ym = yv[tr].mean()
        b = np.linalg.solve(Xtr.T @ Xtr + LAMBDA * np.eye(len(feats)), Xtr.T @ (yv[tr] - ym))
        res.iloc[np.where(te)[0]] = ym + Xte @ b
    return res


def boot_gain(q, e0, e1, seed=11):
    rng = np.random.default_rng(seed)
    lins = q.OncotreeLineage.to_numpy(dtype=object)
    ul = np.array(sorted(set(lins)), dtype=object)
    idx = {L: np.where(lins == L)[0] for L in ul}
    bs = np.empty(NBOOT)
    for i in range(NBOOT):
        s = np.concatenate([idx[L] for L in rng.choice(ul, len(ul))])
        a0 = np.sqrt(np.mean(e0[s] ** 2))
        a1 = np.sqrt(np.mean(e1[s] ** 2))
        bs[i] = 100 * (a0 - a1) / a0
    return float(np.quantile(bs, 0.025)), float(np.quantile(bs, 0.975))


hrows = []


def gain(q, ycol, base, add, screen, label):
    y = q[ycol].to_numpy(dtype=float)
    e0 = y - cv_pred(q, ycol, base).to_numpy()
    e1 = y - cv_pred(q, ycol, base + add).to_numpy()
    r0 = np.sqrt(np.mean(e0 ** 2))
    r1 = np.sqrt(np.mean(e1 ** 2))
    g = 100 * (r0 - r1) / r0
    lo, hi = boot_gain(q, e0, e1)
    hrows.append(dict(screen=screen, label=label, n=len(q), lineages=q.OncotreeLineage.nunique(), rmse_base=r0,
                      rmse_new=r1, gain_pct=g, lo=lo, hi=hi))
    print(f"{screen} {label}: n={len(q)} gain={g:.2f}% [{lo:.2f}, {hi:.2f}]", flush=True)
    return g


holdsets = {}
for k in (2, 1):
    qh = one_per_donor(nt, [f"raw{k}"] + BASE + FIVE + ["dep_MAPK1", "dep_MAPK3"])
    if qh.dep_RAF1.isna().any():
        raise SystemExit("RAF1 effect missing in the hold-out set")
    holdsets[k] = qh
    s = f"GDSC{k}"
    y = f"raw{k}"
    gain(qh, y, BASE, ["dep_MAPK1"], s, "add_ERK2")
    gain(qh, y, BASE, ["dep_MAPK3"], s, "add_ERK1")
    for g in FIVE + ["dep_RAF1"]:
        gain(qh, y, BASE, [g], s, "add_" + g.replace("dep_", ""))
    gain(qh, y, BASE, FIVE, s, "add_five")
    gain(qh, y, BASE + FIVE, ["dep_MAPK1"], s, "add_ERK2_after_five")
    gain(qh, y, BASE + ["dep_MAPK1"], FIVE, s, "add_five_after_ERK2")
    gain(qh, y, BASE + FIVE, ["dep_MAPK3"], s, "add_ERK1_after_five")
# control outcome panels (GDSC2): direct ERK inhibitors (positive) and cytotoxic drugs (negative)
for name in ("erk", "cyto"):
    qc = one_per_donor(nt, [f"raw2_{name}"] + BASE + FIVE + ["dep_MAPK1", "dep_MAPK3"])
    gain(qc, f"raw2_{name}", BASE, ["dep_MAPK1"], f"GDSC2_{name}", "add_ERK2")
    gain(qc, f"raw2_{name}", BASE, FIVE, f"GDSC2_{name}", "add_five")
    gain(qc, f"raw2_{name}", BASE + FIVE, ["dep_MAPK1"], f"GDSC2_{name}", "add_ERK2_after_five")
ht = pd.DataFrame(hrows).sort_values(["screen", "label"])
ht.to_csv(RES / "holdout.tsv", sep="\t", index=False, float_format="%.6g")

# within-lineage permutation null for the ERK2 gain (GDSC2)
qh = holdsets[2]
y = qh["raw2"].to_numpy(dtype=float)
e0 = y - cv_pred(qh, "raw2", BASE).to_numpy()
r0 = np.sqrt(np.mean(e0 ** 2))
obs = float(ht[(ht.screen == "GDSC2") & (ht.label == "add_ERK2")].gain_pct.iloc[0])
rng = np.random.default_rng(20261225)
lin = qh.OncotreeLineage.to_numpy(dtype=object)
groups = [np.where(lin == L)[0] for L in sorted(set(lin))]
perm = np.empty(NPERM)
for i in range(NPERM):
    v = qh["dep_MAPK1"].to_numpy(dtype=float).copy()
    for gidx in groups:
        v[gidx] = v[rng.permutation(gidx)]
    qp = qh.copy()
    qp["perm_ERK2"] = v
    e1 = y - cv_pred(qp, "raw2", BASE + ["perm_ERK2"]).to_numpy()
    perm[i] = 100 * (r0 - np.sqrt(np.mean(e1 ** 2))) / r0
pd.DataFrame({"perm": np.arange(NPERM), "gain_pct": perm}).to_csv(RES / "holdout_perm.tsv", sep="\t", index=False,
                                                                  float_format="%.6g")
N["perm_n"] = NPERM
N["perm_max_gain"] = float(perm.max())
N["perm_median_gain"] = float(np.median(perm))
N["perm_n_ge_obs"] = int((perm >= obs).sum())
N["perm_p"] = (1 + N["perm_n_ge_obs"]) / (1 + NPERM)
print("permutation null: max", perm.max(), "median", np.median(perm), "n>=obs", N["perm_n_ge_obs"], flush=True)

# ---------------------------------------------------------------- genome-wide scan (GDSC2, lineage-adjusted)
G0 = pd.read_parquet(EXT / "crispr_scan.parquet")
G0.index = G0.index.astype(object)
# keep lines with CRISPR scores for at least 90% of genes first, then one line per donor and lineages with >= 3 donors
crispr_ok = G0.index[G0.notna().mean(axis=1) >= 0.9]
dd = nt[nt.index.isin(crispr_ok)].dropna(subset=["y2"]).sort_index().drop_duplicates("PatientID")
dd = dd[dd.groupby("OncotreeLineage").PatientID.transform("size") >= 3]
G = G0.reindex(dd.index)
G = G.loc[:, G.notna().all(axis=0)]
Dm = pd.get_dummies(dd.OncotreeLineage, dtype=float).values
H = Dm @ np.linalg.pinv(Dm)
ry = stats.rankdata(dd.y2.to_numpy(dtype=float))
ey = ry - H @ ry
RG = np.apply_along_axis(stats.rankdata, 0, G.to_numpy(dtype=float))
EG = RG - H @ RG
rho = (EG * ey[:, None]).sum(0) / np.sqrt((EG ** 2).sum(0) * (ey ** 2).sum())
scan = pd.DataFrame({"gene": G.columns.astype(str), "rho": rho})
scan = scan.sort_values(["rho", "gene"], ascending=[False, True]).reset_index(drop=True)
scan["rank"] = [int((scan.rho >= r).sum()) for r in scan.rho]
scan.to_csv(RES / "scan_gdsc2.tsv", sep="\t", index=False, float_format="%.6g")
N["scan_n_lines"] = int(len(dd))
N["scan_n_genes"] = int(len(scan))
N["scan_n_lineages"] = int(dd.OncotreeLineage.nunique())
sc = scan.set_index("gene")
for g in ["MAPK1", "MAPK3", "SHOC2", "RAF1", "BRAF", "KRAS", "NRAS", "MAP2K1", "MAP2K2", "PTPN11", "DUSP4"]:
    N[f"scan_rank_{g}"] = int(sc.loc[g, "rank"])
    N[f"scan_rho_{g}"] = float(sc.loc[g, "rho"])
N["scan_top10"] = scan.head(10).gene.tolist()

# ---------------------------------------------------------------- assay agreement for MAPK1 and MAPK3
crow = []
sets = {
    "crispr_rnai_all_donors": (z, ["dep_MAPK1", "dep_MAPK3", "rnai_MAPK1", "rnai_MAPK3"], "rnai", True),
    "crispr_rnai_non_tahoe": (nt, ["dep_MAPK1", "dep_MAPK3", "rnai_MAPK1", "rnai_MAPK3"], "rnai", True),
    "chronos_projectscore_all_donors": (z, ["dep_MAPK1", "dep_MAPK3", "ps_MAPK1", "ps_MAPK3"], "ps", True),
    "chronos_projectscore_all_models": (z, ["dep_MAPK1", "dep_MAPK3", "ps_MAPK1", "ps_MAPK3"], "ps", False),
}
for name, (t, cols, other, dedup) in sets.items():
    q = t.dropna(subset=cols).sort_index()
    if dedup:
        q = q.drop_duplicates("PatientID")
    r1 = stats.spearmanr(q.dep_MAPK1, q[f"{other}_MAPK1"]).statistic
    r3 = stats.spearmanr(q.dep_MAPK3, q[f"{other}_MAPK3"]).statistic
    crow.append(dict(comparison=name, n=len(q), rho_MAPK1=r1, rho_MAPK3=r3))
    print(name, len(q), round(r1, 3), round(r3, 3), flush=True)
cc = pd.DataFrame(crow)
cc.to_csv(RES / "concordance.tsv", sep="\t", index=False, float_format="%.6g")
# spread of Chronos effects across eligible donors with CRISPR data
qd = z.dropna(subset=["dep_MAPK1", "dep_MAPK3"]).sort_index().drop_duplicates("PatientID")
N["sd_n"] = len(qd)
N["sd_chronos_MAPK1"] = float(qd.dep_MAPK1.std())
N["sd_chronos_MAPK3"] = float(qd.dep_MAPK3.std())
N["mean_chronos_MAPK1"] = float(-qd.dep_MAPK1.mean())
N["mean_chronos_MAPK3"] = float(-qd.dep_MAPK3.mean())
qr = z.dropna(subset=["dep_MAPK1", "dep_MAPK3", "rnai_MAPK1", "rnai_MAPK3"]).sort_index().drop_duplicates("PatientID")
N["sd_rnai_n"] = len(qr)
N["sd_rnai_MAPK1"] = float(qr.rnai_MAPK1.std())
N["sd_rnai_MAPK3"] = float(qr.rnai_MAPK3.std())
# per-line scores on the original scale (more negative = more dependent), all eligible models with Chronos data;
# the figure keeps one model per donor among lines with both CRISPR and RNAi scores, as in concordance.tsv
sc_cols = ["dep_MAPK1", "dep_MAPK3", "rnai_MAPK1", "rnai_MAPK3", "ps_MAPK1", "ps_MAPK3"]
assay = z[["PatientID"] + sc_cols].dropna(subset=["dep_MAPK1"]).sort_index()
assay[sc_cols] = -assay[sc_cols]
assay.rename(columns=lambda c: c.replace("dep_", "chronos_")).to_csv(RES / "assay_scores.tsv", sep="\t",
                                                                     float_format="%.6g")

# ---------------------------------------------------------------- numbers
for r in ct.to_dict("records"):
    key = f"ct__{r['screen']}__{r['label']}"
    for f in ("n", "lineages", "b_erk2", "b_erk2_lo", "b_erk2_hi", "b_erk1", "diff", "lo", "hi", "p"):
        N[f"{key}__{f}"] = r[f]
for r in ht.to_dict("records"):
    key = f"ho__{r['screen']}__{r['label']}"
    for f in ("n", "lineages", "gain_pct", "lo", "hi", "rmse_base", "rmse_new"):
        N[f"{key}__{f}"] = r[f]
for r in cc.to_dict("records"):
    for f in ("n", "rho_MAPK1", "rho_MAPK3"):
        N[f"cc__{r['comparison']}__{f}"] = r[f]


def clean(v):
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return float(v)
    return v


(RES / "numbers_02.json").write_text(json.dumps({k: clean(v) for k, v in N.items()}, indent=1, sort_keys=True) + "\n")
print("done")
