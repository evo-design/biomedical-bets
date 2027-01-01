#!/usr/bin/env python3
"""Step 02: every statistic on the page.

Reads DATA/itga3-tead-marker/extract/ (step 01) and writes small tables to analysis/itga3-tead-marker/results/ and
results/numbers_02.json.

Conventions
  - Partial correlations are rank based: the outcome and the marker are ranked, both ranks are regressed on an
    intercept, lineage indicators and the ranks of the listed continuous covariates, and the Pearson correlation of
    the two residuals is reported. Lineages with fewer than 3 lines are pooled into one "other" indicator. The 95%
    interval is Fisher's, with standard error 1 / sqrt(n - 3 - q) for q covariates (indicators included).
  - Signature scores (Kanai et al. 2024 YAP/TAZ up genes; Cordenonsi et al. 2011 YAP conserved genes) are the mean of
    gene z scores of log2(TPM + 1), z computed across all DepMap 24Q4 models with RNA. The four-gene score in DepMap
    RNA is the mean log2(TPM + 1) of CCN1, CCN2, ANKRD1 and AMOTL2; in the IAG933 data the published score (geometric
    mean of the four genes from the source data) is used.
  - IAG933: GI50 = 30 uM is the ceiling of the data (no half-maximal inhibition in the tested range).
  - One model per patient everywhere (lowest ModelID kept).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, norm, rankdata, spearmanr
from scipy.stats.contingency import odds_ratio

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "itga3-tead-marker"
HERE = Path(__file__).resolve().parent
EXT = DATA / SLUG / "extract"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
CEIL = 30.0
BLOOD = {"Myeloid", "Lymphoid"}
FOUR = ["CCN1", "CCN2", "ANKRD1", "AMOTL2"]
N = {}  # numbers for numbers_02.json
GZ = {"method": "gzip", "mtime": 0}  # no timestamp in gzip headers


def obj_index(df):
    df.index = pd.Index([str(i) for i in df.index], dtype=object)
    return df


# ------------------------------------------------------------------ helpers
def design(d, covs, lin=True, min_lin=3):
    cols = [np.ones(len(d))]
    if lin:
        lin_s = d["OncotreeLineage"].astype(object)
        vc = lin_s.value_counts()
        lin_s = lin_s.where(lin_s.map(vc) >= min_lin, "other")
        D = pd.get_dummies(lin_s, drop_first=True, dtype=float)
        cols += [D[c].values for c in sorted(D.columns)]
    for c in covs:
        cols.append(rankdata(d[c].values))
    return np.column_stack(cols)


def resid(Z, V):
    return V - Z @ np.linalg.lstsq(Z, V, rcond=None)[0]


def partial(df, y, x, covs=(), lin=True, min_lin=3):
    covs = list(covs)
    d = df.dropna(subset=[y, x] + covs)
    Z = design(d, covs, lin, min_lin)
    a = resid(Z, rankdata(d[y].values))
    b = resid(Z, rankdata(d[x].values))
    r = float(np.corrcoef(a, b)[0, 1])
    q = Z.shape[1] - 1
    se = 1 / np.sqrt(len(d) - 3 - q)
    z = np.arctanh(r)
    return {"n": len(d), "rho": r, "lo": float(np.tanh(z - 1.96 * se)), "hi": float(np.tanh(z + 1.96 * se)),
            "p": float(2 * norm.sf(abs(z) / se)), "q": q}


def partial_dropsmall(df, y, x, covs=(), min_lin=3):
    """Partial correlation after dropping lineages with fewer than min_lin lines (instead of pooling them)."""
    vc = df.OncotreeLineage.value_counts()
    d = df[df.OncotreeLineage.map(vc) >= min_lin]
    return partial(d, y, x, covs, True, 0)


def partial_matrix(d, y, X, covs=(), lin=True):
    """Partial correlation of outcome y with every column of matrix X (no missing values allowed)."""
    Z = design(d, list(covs), lin)
    a = resid(Z, rankdata(d[y].values))
    R = rankdata(X, axis=0)
    B = resid(Z, R)
    a = (a - a.mean()) / np.linalg.norm(a - a.mean())
    B = B - B.mean(axis=0)
    nb = np.linalg.norm(B, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (a @ B) / nb
    return r


def auc(score, label):
    """Probability that a random positive has a higher score than a random negative (ties count one half)."""
    s, l = np.asarray(score, float), np.asarray(label, bool)
    pos, neg = s[l], s[~l]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    r = rankdata(np.concatenate([pos, neg]))
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def auc_within(score, label, group):
    """AUC over positive-negative pairs from the same group only."""
    num, den = 0.0, 0
    score, label = np.asarray(score, float), np.asarray(label, bool)
    for g in np.unique(group):
        k = group == g
        s, l = score[k], label[k]
        npos, nneg = l.sum(), (~l).sum()
        if npos == 0 or nneg == 0:
            continue
        num += auc(s, l) * npos * nneg
        den += npos * nneg
    return num / den if den else np.nan


def put(prefix, res):
    for k, v in res.items():
        N[f"{prefix}_{k}"] = v


# ------------------------------------------------------------------ load
models = pd.read_csv(EXT / "models.tsv", sep="\t", dtype=str, keep_default_na=False)
models = obj_index(models.set_index("ModelID", drop=False))
ex = obj_index(pd.read_parquet(EXT / "expr.parquet"))
ge = obj_index(pd.read_parquet(EXT / "crispr.parquet"))
sigs = json.loads((EXT / "signatures.json").read_text())

# signature scores over all models with RNA
mu, sd = ex.mean(), ex.std()
score = pd.DataFrame(index=ex.index)
for k in ("kanai_up", "cordenonsi"):
    genes = [g for g in sigs[k] if g in ex.columns and sd[g] > 0]
    N[f"sig_{k}_n_genes"] = len(sigs[k])
    N[f"sig_{k}_n_used"] = len(genes)
    if "ITGA3" in sigs[k]:
        raise ValueError(f"ITGA3 is in {k}")
    score[k] = ((ex[genes] - mu[genes]) / sd[genes]).mean(axis=1)
score["four_rna"] = ex[FOUR].mean(axis=1)
score["ITGA3"] = ex["ITGA3"]
N["sig_overlap_kanai_cord"] = len(set(sigs["kanai_up"]) & set(sigs["cordenonsi"]))

# ================================================================== A. IAG933 (Chapeau et al. 2024, Fig. 1i)
iag = pd.read_csv(EXT / "iag933.tsv", sep="\t")
N["iag_n_source"] = len(iag)
N["iag_n_ceiling_source"] = int((iag.GI50 >= CEIL - 1e-9).sum())
N["iag_gi50_max"] = float(iag.GI50.max())
N["iag_rho_fourpub_gi50_all"] = float(spearmanr(iag.four_pub, iag.GI50).statistic)      # positive control
N["iag_rho_fourpub_amax_all"] = float(spearmanr(iag.four_pub, iag.Amax).statistic)
if iag.key.duplicated().any():
    raise ValueError("duplicated names in the source data")

mk = models[models.in_expr == "1"].copy()
mk["key"] = mk.StrippedCellLineName.str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
mk = mk[(mk.key != "") & ~mk.key.duplicated(keep=False)]
d = iag.merge(mk[["ModelID", "key", "PatientID", "OncotreeLineage", "OncotreePrimaryDisease", "CellLineName"]],
              on="key", how="left")
unmatched = d[d.ModelID.isna()][["name"]].sort_values("name")
unmatched.to_csv(RES / "iag933_unmatched.tsv", sep="\t", index=False)
d = d.dropna(subset=["ModelID"])
N["iag_n_matched_models"] = len(d)
d = d.sort_values("ModelID").drop_duplicates("PatientID")
d = obj_index(d.set_index("ModelID", drop=False))
d = d.join(score)
d["ceiling"] = (d.GI50 >= CEIL - 1e-9).astype(int)
d["log_gi50"] = np.log10(d.GI50)
d["blood"] = d.OncotreeLineage.isin(BLOOD).astype(int)
N["iag_n"] = len(d)
N["iag_n_ceiling"] = int(d.ceiling.sum())
N["iag_n_lineages"] = int(d.OncotreeLineage.nunique())
N["iag_n_blood"] = int(d.blood.sum())
N["iag_n_blood_ceiling"] = int(d[d.blood == 1].ceiling.sum())
N["iag_n_solid"] = int((d.blood == 0).sum())
N["iag_n_solid_ceiling"] = int(d[d.blood == 0].ceiling.sum())
N["iag_rho_fourpub_gi50_matched"] = float(spearmanr(d.four_pub, d.GI50).statistic)
N["iag_rho_fourrna_fourpub"] = float(spearmanr(d.four_pub, d.four_rna).statistic)
N["iag_rho_itga3_gi50_raw"] = float(spearmanr(d.ITGA3, d.GI50).statistic)


def quartile_table(df, label):
    q = pd.qcut(df.ITGA3.rank(method="first"), 4, labels=[1, 2, 3, 4]).astype(int)
    rows = []
    for k in (1, 2, 3, 4):
        s = df[q == k]
        rows.append({"set": label, "quartile": k, "n": len(s), "n_ceiling": int(s.ceiling.sum()),
                     "n_blood": int(s.blood.sum()), "median_gi50": float(s.GI50.median()),
                     "itga3_min": float(s.ITGA3.min()), "itga3_max": float(s.ITGA3.max())})
    return pd.DataFrame(rows), q


qt_all, q_all = quartile_table(d, "all")
d["itga3_quartile"] = q_all
solid = d[d.blood == 0].copy()
qt_solid, q_solid = quartile_table(solid, "solid")
qt = pd.concat([qt_all, qt_solid])
qt.to_csv(RES / "iag933_quartiles.tsv", sep="\t", index=False, float_format="%.6g")
for lab, t in (("all", qt_all), ("solid", qt_solid)):
    for _, r in t.iterrows():
        k = int(r.quartile)
        N[f"iag_q{k}_{lab}_n"] = int(r.n)
        N[f"iag_q{k}_{lab}_ceiling"] = int(r.n_ceiling)
        N[f"iag_q{k}_{lab}_blood"] = int(r.n_blood)
        N[f"iag_q{k}_{lab}_median_gi50"] = float(r.median_gi50)
    lo, hi = t[t.quartile == 1].iloc[0], t[t.quartile == 4].iloc[0]
    tab = np.array([[lo.n_ceiling, lo.n - lo.n_ceiling], [hi.n_ceiling, hi.n - hi.n_ceiling]])
    orr = odds_ratio(tab)
    ci = orr.confidence_interval(0.95)
    N[f"iag_q1q4_{lab}_or"] = float(orr.statistic)
    N[f"iag_q1q4_{lab}_or_lo"] = float(ci.low)
    N[f"iag_q1q4_{lab}_or_hi"] = float(ci.high)
    N[f"iag_q1q4_{lab}_fisher_p"] = float(fisher_exact(tab).pvalue)

# partial correlations of ITGA3 with GI50, Amax and ceiling status
adj = {"none": ([], False), "lineage": ([], True), "lineage+four_pub": (["four_pub"], True),
       "lineage+four_rna": (["four_rna"], True), "lineage+kanai": (["kanai_up"], True),
       "lineage+kanai+four_pub": (["kanai_up", "four_pub"], True), "lineage+cord": (["cordenonsi"], True),
       "lineage+cord+four_pub": (["cordenonsi", "four_pub"], True),
       "lineage+kanai+cord+four_pub": (["kanai_up", "cordenonsi", "four_pub"], True)}
rows = []
for y in ("GI50", "Amax", "ceiling"):
    for a, (covs, lin) in adj.items():
        r = partial(d, y, "ITGA3", covs, lin)
        rows.append({"outcome": y, "adjustment": a, **r})
        put(f"iag_pr_{y}_{a.replace('+', '_')}", r)
    r = partial(d[d.blood == 0], y, "ITGA3", ["four_pub"], True)
    rows.append({"outcome": y, "adjustment": "solid only: lineage+four_pub", **r})
    put(f"iag_pr_{y}_solid_lineage_four_pub", r)
    r = partial_dropsmall(d, y, "ITGA3", ["four_pub"])
    rows.append({"outcome": y, "adjustment": "lineage (lineages < 3 dropped)+four_pub", **r})
    put(f"iag_pr_{y}_dropsmall_lineage_four_pub", r)
# below the ceiling only (selects on the outcome; reported as a limitation)
r = partial(d[d.ceiling == 0], "GI50", "ITGA3", ["four_pub"], True)
rows.append({"outcome": "GI50 below ceiling", "adjustment": "lineage+four_pub", **r})
put("iag_pr_GI50_below_ceiling_lineage_four_pub", r)
# each score alone, lineage adjusted
for s in ("ITGA3", "four_pub", "four_rna", "kanai_up", "cordenonsi"):
    r = partial(d, "GI50", s, [], True)
    rows.append({"outcome": "GI50", "adjustment": f"score alone ({s})+lineage", **r})
    put(f"iag_score_{s}_lineage", r)
# the reverse question: does each broad score add to ITGA3?
for s in ("four_pub", "kanai_up", "cordenonsi"):
    r = partial(d, "GI50", s, ["ITGA3"], True)
    rows.append({"outcome": "GI50", "adjustment": f"{s} given lineage+ITGA3", **r})
    put(f"iag_rev_{s}_given_itga3", r)
pd.DataFrame(rows).to_csv(RES / "iag933_partial.tsv", sep="\t", index=False, float_format="%.6g")

# leave one lineage out (lineage + published score)
rows = []
for L, n in d.OncotreeLineage.value_counts().sort_index().items():
    if n < 5:
        continue
    r = partial(d[d.OncotreeLineage != L], "GI50", "ITGA3", ["four_pub"], True)
    rows.append({"dropped": L, "n_dropped": int(n), **r})
lolo = pd.DataFrame(rows)
lolo.to_csv(RES / "iag933_leave_lineage_out.tsv", sep="\t", index=False, float_format="%.6g")
N["iag_lolo_rho_min"] = float(lolo.rho.min())
N["iag_lolo_rho_max"] = float(lolo.rho.max())
N["iag_lolo_n_lineages"] = len(lolo)

# permutation null: ITGA3 shuffled within lineage
rng = np.random.default_rng(20261225)
obs = N["iag_pr_GI50_lineage+four_pub_rho".replace("+", "_")]
perm = []
dd = d.copy()
codes = pd.factorize(dd.OncotreeLineage.astype(object), sort=True)[0]
members = [np.flatnonzero(codes == c) for c in range(codes.max() + 1)]
vals = dd.ITGA3.to_numpy(dtype=float)
for _ in range(1000):
    v = vals.copy()
    for ix in members:
        v[ix] = vals[rng.permutation(ix)]
    dd["perm"] = v
    perm.append(partial(dd, "GI50", "perm", ["four_pub"], True)["rho"])
perm = np.array(perm)
N["iag_perm_n"] = len(perm)
N["iag_perm_n_le_obs"] = int((perm <= obs).sum())
N["iag_perm_p"] = float((1 + (perm <= obs).sum()) / (1 + len(perm)))
N["iag_perm_sd"] = float(perm.std())
N["iag_perm_q025"] = float(np.quantile(perm, 0.025))
N["iag_perm_q975"] = float(np.quantile(perm, 0.975))

# discordant strata: lines that the published score calls active
med = d.four_pub.median()
d["four_high"] = (d.four_pub > med).astype(int)
rows = []
for fh in (1, 0):
    for k in (1, 2, 3, 4):
        s = d[(d.four_high == fh) & (d.itga3_quartile == k)]
        rows.append({"four_high": fh, "itga3_quartile": k, "n": len(s), "n_ceiling": int(s.ceiling.sum()),
                     "n_blood": int(s.blood.sum())})
        N[f"iag_strata_four{fh}_q{k}_n"] = len(s)
        N[f"iag_strata_four{fh}_q{k}_ceiling"] = int(s.ceiling.sum())
pd.DataFrame(rows).to_csv(RES / "iag933_strata.tsv", sep="\t", index=False)
N["iag_four_median"] = float(med)
N["iag_n_four_high"] = int(d.four_high.sum())

# leave-one-lineage-out prediction of log10 GI50; does adding ITGA3 help?
d["log_four_pub"] = np.log10(d.four_pub)
sets = {"four": ["log_four_pub"], "four+ITGA3": ["log_four_pub", "ITGA3"], "kanai": ["kanai_up"],
        "kanai+ITGA3": ["kanai_up", "ITGA3"], "cord": ["cordenonsi"], "cord+ITGA3": ["cordenonsi", "ITGA3"],
        "ITGA3": ["ITGA3"], "four+kanai+cord": ["log_four_pub", "kanai_up", "cordenonsi"],
        "four+kanai+cord+ITGA3": ["log_four_pub", "kanai_up", "cordenonsi", "ITGA3"]}
pred = pd.DataFrame(index=d.index)
for name, cols in sets.items():
    p = pd.Series(np.nan, index=d.index)
    for L in sorted(d.OncotreeLineage.unique()):
        tr, te = d[d.OncotreeLineage != L], d[d.OncotreeLineage == L]
        Xtr = np.column_stack([np.ones(len(tr))] + [tr[c].values for c in cols])
        Xte = np.column_stack([np.ones(len(te))] + [te[c].values for c in cols])
        b = np.linalg.lstsq(Xtr, tr.log_gi50.values, rcond=None)[0]
        p[te.index] = Xte @ b
    pred[name] = p
pred["log_gi50"] = d.log_gi50
pred["ceiling"] = d.ceiling
pred["lineage"] = d.OncotreeLineage
pred.sort_index().to_csv(RES / "iag933_lolo_predictions.tsv", sep="\t", float_format="%.6g")
grp = pd.factorize(d.OncotreeLineage.astype(object), sort=True)[0]   # integer codes (fast indexing)
lab = d.ceiling.values.astype(bool)
P = {name: pred[name].to_numpy(dtype=float) for name in sets}
Y = pred.log_gi50.to_numpy(dtype=float)


def metrics(idx):
    out = {}
    for name in sets:
        s = P[name][idx]
        out[name] = (spearmanr(s, Y[idx]).statistic, auc(s, lab[idx]), auc_within(s, lab[idx], grp[idx]))
    return out


base = metrics(np.arange(len(d)))
rows = [{"set": k, "spearman": v[0], "auc": v[1], "auc_within_lineage": v[2]} for k, v in base.items()]
for k, v in base.items():
    N[f"pred_{k.replace('+', '_')}_spearman"] = float(v[0])
    N[f"pred_{k.replace('+', '_')}_auc"] = float(v[1])
    N[f"pred_{k.replace('+', '_')}_auc_within"] = float(v[2])
pairs = [("four", "four+ITGA3"), ("kanai", "kanai+ITGA3"), ("cord", "cord+ITGA3"),
         ("four+kanai+cord", "four+kanai+cord+ITGA3")]
rng = np.random.default_rng(7)
boots = {p: [] for p in pairs}
for _ in range(2000):
    idx = rng.integers(0, len(d), len(d))
    m_ = metrics(idx)
    for a, b in pairs:
        boots[(a, b)].append([m_[b][i] - m_[a][i] for i in range(3)])
gain_rows = []
for a, b in pairs:
    bb = np.array(boots[(a, b)])
    for i, met in enumerate(("spearman", "auc", "auc_within")):
        g = base[b][i] - base[a][i]
        lo, hi = np.nanquantile(bb[:, i], [0.025, 0.975])
        gain_rows.append({"base": a, "with_itga3": b, "metric": met, "gain": g, "lo": lo, "hi": hi})
        key = f"gain_{a.replace('+', '_')}_{met}"
        N[key], N[key + "_lo"], N[key + "_hi"] = float(g), float(lo), float(hi)
pd.DataFrame(rows).to_csv(RES / "iag933_prediction.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(gain_rows).to_csv(RES / "iag933_prediction_gain.tsv", sep="\t", index=False, float_format="%.6g")

# genome-wide: every expressed gene against GI50 after lineage and the published score
X = ex.loc[d.index]
keep = (X.mean() >= 1) & (X.std() > 0)
X = X.loc[:, keep]
rows = []
for a, covs in (("lineage+four_pub", ["four_pub"]), ("lineage", [])):
    r = partial_matrix(d, "GI50", X.values.astype(float), covs, True)
    s = pd.Series(r, index=X.columns).dropna().sort_values()
    rank = int((s <= s["ITGA3"]).sum())
    N[f"gw_iag_{a.replace('+', '_')}_n_genes"] = len(s)
    N[f"gw_iag_{a.replace('+', '_')}_itga3_rank"] = rank
    N[f"gw_iag_{a.replace('+', '_')}_itga3_pct"] = 100 * rank / len(s)
    top = s.head(50)
    N[f"gw_iag_{a.replace('+', '_')}_top50_in_kanai_or_cord"] = int(
        sum(g in set(sigs["kanai_up"]) | set(sigs["cordenonsi"]) for g in top.index))
    rows.append(pd.DataFrame({"adjustment": a, "gene": s.index, "rho": s.values, "rank": np.arange(1, len(s) + 1)}))
gw = pd.concat(rows)
gw["in_kanai_up"] = gw.gene.isin(sigs["kanai_up"]).astype(int)
gw["in_cordenonsi"] = gw.gene.isin(sigs["cordenonsi"]).astype(int)
gw.to_csv(RES / "genomewide_iag933.tsv.gz", sep="\t", index=False, float_format="%.5f", compression=GZ)
d.drop(columns=[c for c in d.columns if c in ("perm",)]).sort_index().to_csv(
    RES / "iag933_matched.tsv", sep="\t", index=False, float_format="%.6g")

# ================================================================== B. CRISPR (DepMap 24Q4 Chronos)
don = models[models.group.isin(["discovery", "holdout"])].copy()
don = don.join(score).join(ge[["TEAD1", "TEAD2", "TEAD3", "TEAD4", "YAP1", "WWTR1", "ITGA3", "ITGB1"]]
                           .add_suffix("_ko"))
N["crispr_n_donors"] = len(don)
N["crispr_n_holdout"] = int((don.group == "holdout").sum())
N["crispr_n_discovery"] = int((don.group == "discovery").sum())
N["crispr_n_lineages"] = int(don.OncotreeLineage.nunique())
N["crispr_n_screened_models"] = int(len(ge))
disc, hold = don[don.group == "discovery"], don[don.group == "holdout"]
cut_lo, cut_hi = float(disc.ITGA3.quantile(0.15)), float(disc.ITGA3.quantile(0.85))
N["crispr_cut_lo"], N["crispr_cut_hi"] = cut_lo, cut_hi
for lab_, s in (("holdout", hold), ("discovery", disc), ("all", don)):
    lo_, hi_ = s[s.ITGA3 <= cut_lo], s[s.ITGA3 >= cut_hi]
    N[f"tail_{lab_}_low_n"], N[f"tail_{lab_}_low_dep"] = len(lo_), int((lo_.TEAD1_ko <= -0.5).sum())
    N[f"tail_{lab_}_high_n"], N[f"tail_{lab_}_high_dep"] = len(hi_), int((hi_.TEAD1_ko <= -0.5).sum())
    mid = s[(s.ITGA3 > cut_lo) & (s.ITGA3 < cut_hi)]
    N[f"tail_{lab_}_mid_n"], N[f"tail_{lab_}_mid_dep"] = len(mid), int((mid.TEAD1_ko <= -0.5).sum())
    N[f"tail_{lab_}_n_dep_total"] = int((s.TEAD1_ko <= -0.5).sum())
tab = np.array([[N["tail_holdout_high_dep"], N["tail_holdout_high_n"] - N["tail_holdout_high_dep"]],
                [N["tail_holdout_low_dep"], N["tail_holdout_low_n"] - N["tail_holdout_low_dep"]]])
N["tail_holdout_fisher_p"] = float(fisher_exact(tab).pvalue)
N["holdout_rho_itga3_tead1_raw"] = float(spearmanr(hold.ITGA3, hold.TEAD1_ko).statistic)
N["all_rho_itga3_tead1_raw"] = float(spearmanr(don.ITGA3, don.TEAD1_ko).statistic)
N["holdout_tead1_median"] = float(hold.TEAD1_ko.median())

rows = []
cadj = {"none": ([], False), "lineage": ([], True), "lineage+four_rna": (["four_rna"], True),
        "lineage+kanai": (["kanai_up"], True), "lineage+kanai+four_rna": (["kanai_up", "four_rna"], True),
        "lineage+cord": (["cordenonsi"], True), "lineage+cord+four_rna": (["cordenonsi", "four_rna"], True),
        "lineage+kanai+cord+four_rna": (["kanai_up", "cordenonsi", "four_rna"], True)}
for lab_, s in (("holdout", hold), ("discovery", disc), ("all", don)):
    for a, (covs, lin) in cadj.items():
        r = partial(s, "TEAD1_ko", "ITGA3", covs, lin)
        rows.append({"set": lab_, "outcome": "TEAD1", "adjustment": a, **r})
        put(f"tead1_{lab_}_{a.replace('+', '_')}", r)
    for sc in ("ITGA3", "four_rna", "kanai_up", "cordenonsi"):
        r = partial(s, "TEAD1_ko", sc, [], True)
        rows.append({"set": lab_, "outcome": "TEAD1", "adjustment": f"score alone ({sc})+lineage", **r})
        put(f"tead1_{lab_}_score_{sc}", r)
# specificity: other knockouts, all donors and held-out donors, lineage adjusted
for lab_, s in (("all", don), ("holdout", hold)):
    for ko in ("TEAD1", "TEAD2", "TEAD3", "TEAD4", "YAP1", "WWTR1", "ITGA3", "ITGB1"):
        for sc in ("ITGA3", "four_rna", "kanai_up", "cordenonsi"):
            r = partial(s, f"{ko}_ko", sc, [], True)
            rows.append({"set": lab_, "outcome": ko, "adjustment": f"marker {sc}+lineage", **r})
            put(f"spec_{lab_}_{ko}_{sc}", r)
pd.DataFrame(rows).to_csv(RES / "crispr_partial.tsv", sep="\t", index=False, float_format="%.6g")

# leave one lineage out in held-out donors (lineage-adjusted)
rows = []
for L, n in hold.OncotreeLineage.value_counts().sort_index().items():
    r = partial(hold[hold.OncotreeLineage != L], "TEAD1_ko", "ITGA3", [], True)
    rows.append({"dropped": L, "n_dropped": int(n), **r})
lolo_c = pd.DataFrame(rows)
lolo_c.to_csv(RES / "crispr_leave_lineage_out.tsv", sep="\t", index=False, float_format="%.6g")
N["tead1_lolo_rho_min"], N["tead1_lolo_rho_max"] = float(lolo_c.rho.min()), float(lolo_c.rho.max())

# genome-wide, marker-centric: ITGA3 RNA against every knockout (held-out and discovery donors)
for lab_, s in (("holdout", hold), ("discovery", disc)):
    G = ge.loc[s.index]
    G = G.loc[:, G.notna().all() & (G.std() > 0)]
    tmp = s[["ITGA3", "OncotreeLineage"]].copy()
    r = partial_matrix(tmp.assign(y=tmp.ITGA3), "y", G.values.astype(float), [], True)
    sr = pd.Series(r, index=G.columns).dropna().sort_values()
    N[f"gw_ko_{lab_}_n_genes"] = len(sr)
    N[f"gw_ko_{lab_}_tead1_rank"] = int((sr <= sr["TEAD1"]).sum())
    N[f"gw_ko_{lab_}_tead1_rho"] = float(sr["TEAD1"])
    sr.rename("rho").reset_index().rename(columns={"index": "knockout"}).to_csv(
        RES / f"genomewide_ko_{lab_}.tsv.gz", sep="\t", index=False, float_format="%.5f", compression=GZ)
# named knockouts: focal-adhesion genes, YAP/TAZ-TEAD genes, and integrin alpha3 and beta1 themselves
KOS_SHOW = ["ILK", "TLN1", "VCL", "PTK2", "WWTR1", "TEAD1", "YAP1", "TEAD3", "TEAD2", "TEAD4", "ITGA3", "ITGB1"]
rows = []
for lab_, s in (("holdout", hold), ("discovery", disc), ("all", don)):
    sr = pd.read_csv(RES / f"genomewide_ko_{lab_}.tsv.gz", sep="\t").set_index("knockout").rho if lab_ != "all" else None
    for ko in KOS_SHOW:
        tmp = s[["OncotreeLineage", "ITGA3"]].join(ge[[ko]].rename(columns={ko: "ko"}))
        r = partial(tmp, "ko", "ITGA3", [], True)
        rank = int((sr <= sr[ko]).sum()) if sr is not None and ko in sr.index else -1
        rows.append({"set": lab_, "knockout": ko, "genomewide_rank": rank, **r})
        put(f"ko_{lab_}_{ko}", {**r, "rank": rank})
pd.DataFrame(rows).to_csv(RES / "crispr_ko_panel.tsv", sep="\t", index=False, float_format="%.6g")
# genome-wide, dependency-centric: every expressed gene against TEAD1 knockout (held-out donors)
for lab_, s in (("holdout", hold), ("discovery", disc)):
    X = ex.loc[s.index]
    X = X.loc[:, (X.mean() >= 1) & (X.std() > 0)]
    r = partial_matrix(s, "TEAD1_ko", X.values.astype(float), [], True)
    sr = pd.Series(r, index=X.columns).dropna().sort_values()
    N[f"gw_rna_{lab_}_n_genes"] = len(sr)
    N[f"gw_rna_{lab_}_itga3_rank"] = int((sr <= sr["ITGA3"]).sum())
    N[f"gw_rna_{lab_}_top50_in_kanai_or_cord"] = int(
        sum(g in set(sigs["kanai_up"]) | set(sigs["cordenonsi"]) for g in sr.head(50).index))
    sr.rename("rho").reset_index().rename(columns={"index": "gene"}).to_csv(
        RES / f"genomewide_rna_tead1_{lab_}.tsv.gz", sep="\t", index=False, float_format="%.5f", compression=GZ)
hold[["PatientID", "OncotreeLineage", "ITGA3", "four_rna", "kanai_up", "cordenonsi", "TEAD1_ko"]].sort_index() \
    .to_csv(RES / "crispr_holdout.tsv", sep="\t", float_format="%.6g")

# ================================================================== C. RNAi (DEMETER2) and DepMap 26Q1
d2 = obj_index(pd.read_parquet(EXT / "d2.parquet"))
r2 = models.loc[models.index.intersection(d2.index)]
r2 = r2[(r2.in_expr == "1") & ~r2.OncotreeLineage.isin(["Fibroblast", "Normal", ""])].sort_index()
r2 = r2.drop_duplicates("PatientID").join(score).join(d2[["TEAD1"]].rename(columns={"TEAD1": "TEAD1_rnai"}))
r2 = r2.dropna(subset=["TEAD1_rnai"])
N["rnai_n"] = len(r2)
N["rnai_rho_raw"] = float(spearmanr(r2.ITGA3, r2.TEAD1_rnai).statistic)
put("rnai_lineage", partial(r2, "TEAD1_rnai", "ITGA3", [], True))
put("rnai_lineage_four_rna", partial(r2, "TEAD1_rnai", "ITGA3", ["four_rna"], True))
put("rnai_lineage_cord", partial(r2, "TEAD1_rnai", "ITGA3", ["cordenonsi"], True))
put("rnai_lineage_kanai", partial(r2, "TEAD1_rnai", "ITGA3", ["kanai_up"], True))
new_pat = r2[~r2.PatientID.isin(set(don.PatientID))]
N["rnai_n_not_in_crispr_donors"] = len(new_pat)
if len(new_pat) >= 20:
    put("rnai_new_lineage", partial(new_pat, "TEAD1_rnai", "ITGA3", [], True))
r2[["PatientID", "OncotreeLineage", "ITGA3", "TEAD1_rnai"]].to_csv(RES / "rnai_tead1.tsv", sep="\t",
                                                                   float_format="%.6g")

g26 = obj_index(pd.read_parquet(EXT / "g26.parquet"))
new = g26.loc[~g26.index.isin(ge.index), ["TEAD1"]]
new = new.join(score[["ITGA3"]], how="inner").dropna(subset=["TEAD1", "ITGA3"])
new = new.join(models[["PatientID", "OncotreeLineage"]])
new = new[~new.PatientID.isin(set(don.PatientID))]
N["new26_n"] = len(new)
N["new26_rho"] = float(spearmanr(new.ITGA3, new.TEAD1).statistic) if len(new) >= 5 else np.nan
N["new26_n_dep"] = int((new.TEAD1 <= -0.5).sum())
new[["OncotreeLineage", "ITGA3", "TEAD1"]].sort_index().to_csv(RES / "new26q1_tead1.tsv", sep="\t",
                                                               float_format="%.6g")

# ================================================================== D. TCGA: bulk ITGA3 and tumour purity
tc = pd.read_csv(EXT / "tcga.tsv", sep="\t", index_col=0).dropna(subset=["purity"])
rows = []
for t, g in tc.groupby("cancer_type"):
    if len(g) < 30:
        continue
    rows.append({"cancer_type": t, "n": len(g), "rho_itga3": spearmanr(g.ITGA3, g.purity).statistic,
                 "rho_four": spearmanr(g.four, g.purity).statistic, "median_itga3": g.ITGA3.median()})
tp = pd.DataFrame(rows).sort_values("cancer_type").reset_index(drop=True)
tp.to_csv(RES / "tcga_purity.tsv", sep="\t", index=False, float_format="%.6f")
N["tcga_n_types"] = len(tp)
N["tcga_n_tumours"] = int(tp.n.sum())
N["tcga_n_types_itga3_flatter"] = int((tp.rho_itga3.abs() < tp.rho_four.abs()).sum())
N["tcga_n_types_four_negative"] = int((tp.rho_four < 0).sum())
N["tcga_n_types_itga3_abs_lt_0.1"] = int((tp.rho_itga3.abs() < 0.1).sum())
N["tcga_median_rho_itga3"] = float(tp.rho_itga3.median())
N["tcga_median_rho_four"] = float(tp.rho_four.median())
for t in ("BRCA", "MESO", "ESCA", "STAD"):
    r = tp[tp.cancer_type == t].iloc[0]
    N[f"tcga_{t}_n"], N[f"tcga_{t}_rho_itga3"], N[f"tcga_{t}_rho_four"] = int(r.n), float(r.rho_itga3), float(r.rho_four)

# ================================================================== E. Tumour-derived organoids (Sanger biobank)
og = pd.read_csv(EXT / "organoids.tsv", sep="\t", index_col=0)
og = obj_index(og)
N["org_n_with_rna_crispr"] = len(og)
N["org_n_depmap_overlap"] = int((og.overlap_Broad_DepMap == "Yes").sum())
og = og[og.overlap_Broad_DepMap != "Yes"].sort_index().drop_duplicates("individual_ID").copy()
og["OncotreeLineage"] = og.primary_tumour_type.astype(object)
og["lib"] = (og.library == og.library.mode().iloc[0]).astype(int)
og["four_rna"] = og[FOUR].mean(axis=1)
for k in ("kanai_up", "cordenonsi"):
    genes = [g for g in sigs[k] if g in og.columns and og[g].std() > 0]
    og[k] = ((og[genes] - og[genes].mean()) / og[genes].std()).mean(axis=1)
N["org_n"] = len(og)
for t, n in og.OncotreeLineage.value_counts().items():
    N[f"org_n_{t.replace(' ', '_').replace('/', '_')}"] = int(n)
N["org_n_tissues"] = int(og.OncotreeLineage.nunique())
N["org_libraries"] = int(og.library.nunique())
N["org_n_tead1_lfc_le_-0.5"] = int((og.TEAD1_lfc <= -0.5).sum())
N["org_tead1_lfc_min"] = float(og.TEAD1_lfc.min())
rows = []
for sc in ("ITGA3", "four_rna", "kanai_up", "cordenonsi"):
    N[f"org_raw_{sc}"] = float(spearmanr(og[sc], og.TEAD1_lfc).statistic)
    for a, covs in (("tissue", []), ("tissue+library", ["lib"])):
        r = partial(og, "TEAD1_lfc", sc, covs, True)
        rows.append({"marker": sc, "adjustment": a, **r})
        put(f"org_{sc}_{a.replace('+', '_')}", r)
r = partial(og, "TEAD1_lfc", "ITGA3", ["lib", "four_rna"], True)
rows.append({"marker": "ITGA3", "adjustment": "tissue+library+four_rna", **r})
put("org_ITGA3_tissue_library_four", r)
for ko in ("WWTR1", "YAP1"):
    r = partial(og, f"{ko}_lfc", "ITGA3", ["lib"], True)
    rows.append({"marker": "ITGA3", "adjustment": f"{ko} knockout: tissue+library", **r})
    put(f"org_ITGA3_{ko}", r)
pd.DataFrame(rows).to_csv(RES / "organoid_partial.tsv", sep="\t", index=False, float_format="%.6g")
og[["individual_ID", "OncotreeLineage", "library", "ITGA3", "four_rna", "TEAD1_lfc"]].sort_index().to_csv(
    RES / "organoid_tead1.tsv", sep="\t", float_format="%.6g")

(RES / "numbers_02.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: N[k] for k in sorted(N) if not k.endswith(("_p", "_q"))}, indent=0)[:6000])
print("02_analysis: done", flush=True)
