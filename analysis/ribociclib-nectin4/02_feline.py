"""NECTIN4 in malignant nuclei of the FELINE trial: day-14 and day-180 change by randomized arm, with checks.

Inputs: the pseudobulk from 01_pseudobulk.py, the 72-target ADC panel of Borremans et al. 2025 (Supplementary Data 2).
Unit of analysis: one patient. For each patient, visit, and cell type, counts are summed over nuclei and expressed as
log2(1 + counts per million), with the group's total matrix counts as denominator. Change = day 14 (or day 180) minus
day 0. Patients need at least 30 malignant nuclei at both visits. Arms B and C (ribociclib plus letrozole, intermittent
or continuous) form the combination group and arm A (letrozole alone) the control group.

Writes results/*.tsv and results/numbers_feline.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from scipy import stats
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

PB = DATA / "ribociclib-nectin4" / "pseudobulk"
DL = DATA / "ribociclib-nectin4" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
CUT = 30
GENE = "NECTIN4"
LUMINAL = ["KRT8", "KRT18", "KRT19", "TFF1", "EPCAM", "CDH1"]
MITOTIC = ["CCNB1", "CDK1", "CDC20", "FOXM1"]
OTHER = ["TACSTD2", "ERBB3", "ERBB2", "MKI67", "ESR1", "PGR"]
N_PERM = 20000
NUM = {}


def load(tag):
    z = np.load(PB / f"{tag}.npz", allow_pickle=True)
    g = pd.read_csv(PB / f"{tag}_groups.tsv", sep="\t")
    g["combo"] = g["arm"].isin(["B", "C"]).astype(float)
    if not set(g["arm"]) <= {"A", "B", "C"}:
        raise ValueError(f"{tag}: unexpected arm labels {set(g['arm'])}")
    return z["sums"], list(z["symbol"]), g


S1, sym1, g1 = load("s1")
S2, sym2, g2 = load("s2")
# Arm labels must agree with the treatment text (letrozole alone = arm A).
for g in (g1, g2):
    lone = g["treatment"].str.lower().str.contains("ribo")
    if not ((g["arm"] == "A") == ~lone).all():
        raise ValueError("arm and treatment labels disagree")


def first_index(sym):
    idx = {}
    for i, s in enumerate(sym):
        if isinstance(s, str) and s and s not in idx:
            idx[s] = i
    return idx


ix1, ix2 = first_index(sym1), first_index(sym2)
SER = {"S1": (S1, ix1, g1), "S2": (S2, ix2, g2)}


def logcpm(S, gi, col, denom):
    return np.log2(1 + 1e6 * S[gi, col] / denom)


def pairs(series, celltype="Cancer cells", day1=14, cut=CUT):
    """Patients with >= cut nuclei of `celltype` at day 0 and day1; one row each with the two group columns."""
    S, ix, g = SER[series]
    m = g[g["celltype"] == celltype]
    rows = []
    for p, d in m.groupby("patient"):
        d = d.set_index("day")
        if 0 in d.index and day1 in d.index and d.loc[0, "n_cells"] >= cut and d.loc[day1, "n_cells"] >= cut:
            rows.append({"patient": p, "series": series, "arm": d.loc[0, "arm"], "combo": d.loc[0, "combo"],
                         "col0": int(d.loc[0, "group"]), "col1": int(d.loc[day1, "group"]),
                         "tot0": d.loc[0, "matrix_total"], "tot1": d.loc[day1, "matrix_total"],
                         "nc0": d.loc[0, "ncount_sum"], "nc1": d.loc[day1, "ncount_sum"],
                         "n0": int(d.loc[0, "n_cells"]), "n1": int(d.loc[day1, "n_cells"])})
    return pd.DataFrame(rows)


def changes(day1=14, cut=CUT, gene=GENE):
    out = []
    for s in ("S1", "S2"):
        S, ix, _ = SER[s]
        pr = pairs(s, day1=day1, cut=cut)
        pr["y0"] = logcpm(S, ix[gene], pr["col0"].values, pr["tot0"].values)
        pr["y1"] = logcpm(S, ix[gene], pr["col1"].values, pr["tot1"].values)
        out.append(pr)
    c = pd.concat(out, ignore_index=True)
    c["delta"] = c["y1"] - c["y0"]
    c["s2"] = (c["series"] == "S2").astype(float)
    return c


def hc3(y, X, k=1):
    """OLS with HC3 standard errors and a t reference; returns estimate, CI, P for column k."""
    fit = OLS(np.asarray(y, float), np.asarray(X, float)).fit(cov_type="HC3", use_t=True)
    lo, hi = fit.conf_int()[k]
    return float(fit.params[k]), float(lo), float(hi), float(fit.pvalues[k])


def pooled(c, y="delta", extra=()):
    X = np.column_stack([np.ones(len(c)), c["combo"], c["s2"]] + [c[e] for e in extra])
    return hc3(c[y], X)


def welch(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    d = a.mean() - b.mean()
    q = stats.t.ppf(0.975, df)
    return float(d), float(d - q * se), float(d + q * se), float(2 * stats.t.sf(abs(d / se), df))


def one_sample(x):
    x = np.asarray(x, float)
    m, se = x.mean(), x.std(ddof=1) / np.sqrt(len(x))
    q = stats.t.ppf(0.975, len(x) - 1)
    return float(m), float(m - q * se), float(m + q * se), float(stats.ttest_1samp(x, 0).pvalue)


def put(key, est):
    NUM[key] = {"est": est[0], "lo": est[1], "hi": est[2], "p": est[3]}


# ------------------------------------------------------------------ primary contrast, day 14
c14 = changes(14)
c14.drop(columns=["col0", "col1"]).sort_values(["series", "patient"]).to_csv(
    RES / "nectin4_day14_patients.tsv", sep="\t", index=False, float_format="%.6g")
n_c, n_l = int(c14["combo"].sum()), int((c14["combo"] == 0).sum())
NUM["n_combo"], NUM["n_letrozole"], NUM["n_patients"] = n_c, n_l, n_c + n_l
put("pooled_d14", pooled(c14))
rows = []
for s in ("S1", "S2"):
    cs = c14[c14["series"] == s]
    w = welch(cs.loc[cs.combo == 1, "delta"], cs.loc[cs.combo == 0, "delta"])
    h = hc3(cs["delta"], np.column_stack([np.ones(len(cs)), cs["combo"]]))
    put(f"{s}_d14_hc3", h)
    put(f"{s}_d14_welch", w)
    NUM[f"{s}_n_combo"], NUM[f"{s}_n_letrozole"] = int(cs["combo"].sum()), int((cs["combo"] == 0).sum())
    NUM[f"{s}_mean_combo"] = float(cs.loc[cs.combo == 1, "delta"].mean())
    NUM[f"{s}_mean_letrozole"] = float(cs.loc[cs.combo == 0, "delta"].mean())
# within-arm changes
for lab, sel in (("combo", c14.combo == 1), ("letrozole", c14.combo == 0)):
    x = c14.loc[sel, "delta"]
    put(f"within_{lab}", one_sample(x))
    up = int((x > 0).sum())
    NUM[f"within_{lab}_n_up"] = up
    NUM[f"within_{lab}_n"] = int(len(x))
    NUM[f"within_{lab}_sign_p"] = float(stats.binomtest(up, len(x), 0.5).pvalue)
for arm in ("A", "B", "C"):
    x = c14.loc[c14.arm == arm, "delta"]
    NUM[f"arm{arm}_mean"], NUM[f"arm{arm}_n"] = float(x.mean()), int(len(x))
# nuclei behind the estimate, and in each deposited series
NUM["malignant_nuclei_d0_d14"] = int((c14["n0"] + c14["n1"]).sum())
NUM["s1_nuclei_total"] = int(g1["n_cells"].sum())
NUM["s2_nuclei_total"] = int(g2["n_cells"].sum())

# ------------------------------------------------------------------ sensitivity
anc = hc3(c14["y1"], np.column_stack([np.ones(len(c14)), c14["combo"], c14["s2"], c14["y0"]]))
put("ancova_d14", anc)
cut_rows = []
for cut in (1, 10, 30, 100, 300):
    cc = changes(14, cut)
    e = pooled(cc)
    cut_rows.append({"cutoff": cut, "n_combo": int(cc.combo.sum()), "n_letrozole": int((cc.combo == 0).sum()),
                     "est": e[0], "lo": e[1], "hi": e[2], "p": e[3]})
    put(f"cutoff{cut}", e)
    NUM[f"cutoff{cut}_n_combo"], NUM[f"cutoff{cut}_n_letrozole"] = int(cc.combo.sum()), int((cc.combo == 0).sum())
pd.DataFrame(cut_rows).to_csv(RES / "nucleus_cutoffs.tsv", sep="\t", index=False, float_format="%.6g")
loo = [pooled(c14.drop(index=i).reset_index(drop=True))[0] for i in range(len(c14))]
NUM["loo_min"], NUM["loo_max"] = float(min(loo)), float(max(loo))
# within-series permutation of arm labels (OLS coefficient, two-sided)
rng = np.random.default_rng(20261224)
X = np.column_stack([np.ones(len(c14)), c14["combo"], c14["s2"]])
obs = np.linalg.lstsq(X, c14["delta"].values, rcond=None)[0][1]
perm_cnt = 0
idx = {s: np.where(c14["series"].values == s)[0] for s in ("S1", "S2")}
y = c14["delta"].values
for _ in range(N_PERM):
    combo = c14["combo"].values.copy()
    for s, ii in idx.items():
        combo[ii] = rng.permutation(combo[ii])
    Xp = np.column_stack([np.ones(len(y)), combo, c14["s2"].values])
    b = np.linalg.lstsq(Xp, y, rcond=None)[0][1]
    perm_cnt += abs(b) >= abs(obs) - 1e-12
NUM["perm_p"] = float((perm_cnt + 1) / (N_PERM + 1))
NUM["n_perm"] = N_PERM


# ------------------------------------------------------------------ all genes: delta matrices on common genes
def delta_matrix(c, genes):
    blocks = []
    for s in ("S1", "S2"):
        S, ix, _ = SER[s]
        cs = c[c.series == s]
        rows = [ix[g_] for g_ in genes]
        y0 = np.log2(1 + 1e6 * S[np.ix_(rows, cs["col0"].values)] / cs["tot0"].values)
        y1 = np.log2(1 + 1e6 * S[np.ix_(rows, cs["col1"].values)] / cs["tot1"].values)
        blocks.append((y0, y1))
    y0 = np.hstack([b[0] for b in blocks])
    y1 = np.hstack([b[1] for b in blocks])
    return y0, y1


def unique_symbols(sym):
    s = pd.Series([x for x in sym if isinstance(x, str) and x])
    return set(s[~s.duplicated(keep=False)])


c14p = pairs("S1").assign(series="S1")
c14p = pd.concat([c14p, pairs("S2").assign(series="S2")], ignore_index=True)
assert (c14p[["patient", "series"]].values == c14[["patient", "series"]].values).all()
common = sorted(unique_symbols(sym1) & unique_symbols(sym2))
Y0, Y1 = delta_matrix(c14, common)
D = Y1 - Y0
expressed = Y0.mean(axis=1) >= 1
Xd = np.column_stack([np.ones(len(c14)), c14["combo"], c14["s2"]])
XtXi = np.linalg.inv(Xd.T @ Xd)
De = D[expressed]
B = XtXi @ Xd.T @ De.T                      # 3 x expressed genes
E = De.T - Xd @ B                           # residuals, patients x genes
h = np.einsum("ij,jk,ik->i", Xd, XtXi, Xd)  # leverages
A = XtXi @ Xd.T                             # 3 x patients
var = (A[1][:, None] ** 2 * (E ** 2 / (1 - h[:, None]) ** 2)).sum(axis=0)   # HC3 variance of the arm coefficient
if (var <= 0).any():
    raise ValueError(f"{int((var <= 0).sum())} expressed genes have zero residual variance")
pval = 2 * stats.t.sf(np.abs(B[1] / np.sqrt(var)), len(c14) - 3)
ex = pd.DataFrame({"gene": np.array(common)[expressed], "est": B[1], "p": pval,
                   "baseline_mean": Y0.mean(axis=1)[expressed]})
ex["q"] = multipletests(ex["p"], method="fdr_bh")[1]
ex = ex.sort_values("est", ascending=False).reset_index(drop=True)
ex.to_csv(RES / "genome_wide_effects.tsv", sep="\t", index=False, float_format="%.6g")
k = ex.index[ex.gene == GENE][0]
NUM["n_expressed_genes"] = int(len(ex))
NUM["nectin4_percentile"] = float((ex["est"] < ex.loc[k, "est"]).mean() * 100)
NUM["genes_larger_than_nectin4"] = int((ex["est"] > ex.loc[k, "est"]).sum())
NUM["median_gene_effect"] = float(ex["est"].median())
NUM["nectin4_q_genome"] = float(ex.loc[k, "q"])
NUM["min_q_genome"] = float(ex["q"].min())
NUM["n_genes_q05"] = int((ex["q"] < 0.05).sum())
if not (np.isclose(ex.loc[k, "est"], NUM["pooled_d14"]["est"]) and np.isclose(ex.loc[k, "p"], NUM["pooled_d14"]["p"])):
    raise AssertionError("vectorized and statsmodels NECTIN4 estimates differ")

# luminal-score adjustment and other genes
ci = {g_: i for i, g_ in enumerate(common)}
c14["luminal"] = D[[ci[g_] for g_ in LUMINAL]].mean(axis=0)
put("luminal_adjusted", pooled(c14, extra=("luminal",)))
for g_ in OTHER:
    cg = changes(14, gene=g_)
    put(f"gene_{g_}", pooled(cg))

# mitotic score and NECTIN4 rise
c14["mitotic"] = D[[ci[g_] for g_ in MITOTIC]].mean(axis=0)
put("mitotic_change_diff", pooled(c14, y="mitotic"))
for lab, armv in (("combo", 1.0), ("letrozole", 0.0)):
    x = c14[c14.combo == armv]
    up, down = x["delta"] > 0, x["mitotic"] < 0
    NUM[f"joint_{lab}_obs"] = int((up & down).sum())
    NUM[f"joint_{lab}_exp"] = float(up.sum() * down.sum() / len(x))
    NUM[f"joint_{lab}_spearman"] = float(stats.spearmanr(x["delta"], x["mitotic"])[0])

# ------------------------------------------------------------------ 72-target ADC panel
panel = pd.read_excel(DL / "borremans2025" / "41467_2025_67840_MOESM4_ESM.xlsx", header=1)["Gene_Symbol"].dropna()
panel = [str(x).strip() for x in panel]
if len(panel) != 72:
    raise ValueError(f"expected 72 panel genes, got {len(panel)}")
prow = []
for g_ in panel:
    if g_ not in ix1 or g_ not in ix2:
        prow.append({"gene": g_, "in_both_matrices": False, "measured": False})
        continue
    cg = changes(14, gene=g_)
    measured = bool(((2 ** cg["y0"] - 1) >= 1).mean() >= 0.5)
    r = {"gene": g_, "in_both_matrices": True, "measured": measured}
    if measured:
        e = pooled(cg)
        r.update({"est": e[0], "lo": e[1], "hi": e[2], "p": e[3]})
    prow.append(r)
pr = pd.DataFrame(prow)
meas = pr[pr.measured].copy()
meas["q_measured"] = multipletests(meas["p"], method="fdr_bh")[1]
pr["q72"] = multipletests(pr["p"].fillna(1.0).values, method="fdr_bh")[1]
pr = pr.merge(meas[["gene", "q_measured"]], on="gene", how="left").sort_values(["measured", "p", "gene"],
                                                                               ascending=[False, True, True])
pr.to_csv(RES / "adc_panel.tsv", sep="\t", index=False, float_format="%.6g")
NUM["panel_n"] = len(panel)
NUM["panel_measured"] = int(pr.measured.sum())
NUM["panel_absent"] = int((~pr.in_both_matrices).sum())
top = pr[pr.measured].iloc[0]
NUM["panel_top_gene_is_nectin4"] = bool(top.gene == GENE)
NUM["panel_nectin4_q_measured"] = float(pr.loc[pr.gene == GENE, "q_measured"].iloc[0])
NUM["panel_nectin4_q72"] = float(pr.loc[pr.gene == GENE, "q72"].iloc[0])
NUM["panel_n_p05"] = int((pr.measured & (pr.p < 0.05)).sum())

# ------------------------------------------------------------------ day 180
c180 = changes(180)
c180.drop(columns=["col0", "col1"]).sort_values(["series", "patient"]).to_csv(
    RES / "nectin4_day180_patients.tsv", sep="\t", index=False, float_format="%.6g")
put("pooled_d180", pooled(c180))
NUM["d180_n_combo"], NUM["d180_n_letrozole"] = int(c180.combo.sum()), int((c180.combo == 0).sum())

# ------------------------------------------------------------------ malignant vs normal-labelled epithelium (series 2)
S, ix, g = SER["S2"]
pm = pairs("S2", "Cancer cells")
pe = pairs("S2", "Normal epithelial cells")
sp = pm.merge(pe, on=["patient", "series", "arm", "combo"], suffixes=("_m", "_e"))
gi = ix[GENE]
for den, lab in (("nc", "ncount"), ("tot", "matrix")):
    sp[f"d_mal_{lab}"] = (logcpm(S, gi, sp["col1_m"].values, sp[f"{den}1_m"].values)
                         - logcpm(S, gi, sp["col0_m"].values, sp[f"{den}0_m"].values))
    sp[f"d_epi_{lab}"] = (logcpm(S, gi, sp["col1_e"].values, sp[f"{den}1_e"].values)
                         - logcpm(S, gi, sp["col0_e"].values, sp[f"{den}0_e"].values))
    sp[f"d_diff_{lab}"] = sp[f"d_mal_{lab}"] - sp[f"d_epi_{lab}"]
    for y_ in ("d_mal", "d_epi", "d_diff"):
        put(f"spec_{y_}_{lab}", hc3(sp[f"{y_}_{lab}"], np.column_stack([np.ones(len(sp)), sp["combo"]])))
NUM["spec_n_combo"], NUM["spec_n_letrozole"] = int(sp.combo.sum()), int((sp.combo == 0).sum())
for lab, armv in (("combo", 1.0), ("letrozole", 0.0)):
    x = sp[sp.combo == armv]
    NUM[f"spec_{lab}_mean_mal"] = float(x["d_mal_ncount"].mean())
    NUM[f"spec_{lab}_mean_epi"] = float(x["d_epi_ncount"].mean())
sp[["patient", "arm", "combo", "n0_m", "n1_m", "n0_e", "n1_e", "d_mal_ncount", "d_epi_ncount", "d_diff_ncount",
    "d_mal_matrix", "d_epi_matrix", "d_diff_matrix"]].sort_values("patient").to_csv(
    RES / "specificity_patients.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ retention: who had enough malignant nuclei
ret = []
for s in ("S1", "S2"):
    _, _, g = SER[s]
    m = g[g.celltype == "Cancer cells"]
    for armv, lab in ((1.0, "combination"), (0.0, "letrozole")):
        pts = m[m.combo == armv]["patient"].unique()
        both = 0
        for p in pts:
            d = m[m.patient == p].set_index("day")
            if 0 in d.index and 14 in d.index:
                both += 1
        ok = int(((c14.series == s) & (c14.combo == armv)).sum())
        ret.append({"series": s, "group": lab, "patients_with_any_malignant_nuclei": len(pts),
                    "with_day0_and_day14": both, "meeting_cutoff": ok})
pd.DataFrame(ret).to_csv(RES / "retention.tsv", sep="\t", index=False)
for r in ret:
    NUM[f"ret_{r['series']}_{r['group']}_d0d14"] = r["with_day0_and_day14"]
    NUM[f"ret_{r['series']}_{r['group']}_ok"] = r["meeting_cutoff"]

json.dump(NUM, open(RES / "numbers_feline.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: NUM[k] for k in ("n_combo", "n_letrozole", "pooled_d14", "S1_d14_welch", "S2_d14_welch",
                                       "within_combo", "within_letrozole", "pooled_d180", "spec_d_diff_ncount",
                                       "nectin4_percentile", "n_expressed_genes", "panel_measured",
                                       "panel_nectin4_q_measured", "perm_p", "loo_min", "loo_max")}, indent=1))
