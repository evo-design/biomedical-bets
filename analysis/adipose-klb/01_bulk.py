#!/usr/bin/env python3
"""Paired within-person changes of adipose KLB relative to FGFR1 and to adipocyte and lipogenic genes in seven
public bulk cohorts (two surgical early, three diet, three late surgical; see README).

Writes results/bulk_contrasts.tsv (one row per cohort, phase and contrast), results/bulk_subsets.tsv (KLB minus every
non-empty subset of the structural adipocyte genes), results/person_changes.tsv (per-person changes used in the
figures) and results/n01.json (counts, regressions and cohort facts)."""
import gzip

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from scipy import stats

from common import (ADI3, GEO, LIPO, PANEL, RES, STRUCT, IMMUNE, char, dump, gene_matrix, read_platform_table,
                    read_series_matrix, subset_medians, summ)

ROWS, SUBS, PERSON = [], [], []
OUT = {}


def contrasts(cohort, phase, d, struct_ok=True):
    """d: people x genes paired changes (later minus earlier, log2). Record the standard contrasts."""
    d = d.copy()
    cols = {"KLB-FGFR1": d["KLB"] - d["FGFR1"], "KLB": d["KLB"]}
    if "FGFR1" in d:
        cols["FGFR1"] = d["FGFR1"]
    a3 = [g for g in ADI3 if g in d]
    if a3:
        cols["KLB-ADI3"] = d["KLB"] - d[a3].mean(axis=1)
    st = [g for g in STRUCT if g in d]
    if struct_ok and len(st) >= 6:
        cols["KLB-STRUCT"] = d["KLB"] - d[st].mean(axis=1)
    lp = [g for g in LIPO if g in d]
    if len(lp) >= 3:
        cols["KLB-LIPO"] = d["KLB"] - d[lp].mean(axis=1)
    for g in STRUCT + LIPO + IMMUNE + ["PDGFRA", "DCN", "PECAM1"]:
        if g in d:
            cols[g] = d[g]
            if g in LIPO + STRUCT:
                cols[f"KLB-{g}"] = d["KLB"] - d[g]
    if "LEP" in d and "ADIPOQ" in d:
        cols["LEP-ADIPOQ"] = d["LEP"] - d["ADIPOQ"]
    for name, x in cols.items():
        s = summ(x.values)
        ROWS.append({"cohort": cohort, "phase": phase, "contrast": name, **s})
    for person, v in cols["KLB-FGFR1"].items():
        PERSON.append({"cohort": cohort, "phase": phase, "person": str(person), "contrast": "KLB-FGFR1",
                       "value": float(v)})
    if "KLB-STRUCT" in cols:
        genes, meds = subset_medians(d, STRUCT)
        SUBS.append({"cohort": cohort, "phase": phase, "n_genes": len(genes), "genes": ",".join(genes),
                     "n_subsets": len(meds), "n_neg": int((meds < 0).sum()), "n_pos": int((meds > 0).sum()),
                     "min": float(meds.min()), "max": float(meds.max()), "median": float(np.median(meds)),
                     "n_single_neg": int(sum(np.nanmedian(d["KLB"] - d[g]) < 0 for g in genes)),
                     "n_single_pos": int(sum(np.nanmedian(d["KLB"] - d[g]) > 0 for g in genes))})
    return cols


def reversal(cohort, early, later, total, key):
    a = pd.concat([early[key], later[key], total[key]], axis=1, keys=["e", "l", "t"]).dropna()
    fr = (a.e < 0) & (a.l > 0)
    OUT.setdefault("reversal", {})[f"{cohort}:{key}"] = {
        "n": int(len(a)), "fell_then_rose": int(fr.sum()), "fell_then_rose_above_baseline": int((fr & (a.t > 0)).sum()),
        "fell": int((a.e < 0).sum()), "rose": int((a.l > 0).sum())}


# --------------------------------------------------------------------------------------------------------------
# GSE65540: subcutaneous fat RNA-seq before and 3 months after gastric bypass or banding (22 people)
x = pd.read_csv(GEO / "GSE65540_SAT_processed_counts.txt.gz", sep="\t")
x = x.drop(columns=["Ensembl Gene ID"]).groupby("Gene Name").sum()
lg = np.log2(x / x.sum(axis=0) * 1e6 + 1)
subj = sorted({c.split("_")[0] for c in lg.columns})
assert all(f"{s}_T0" in lg and f"{s}_T3" in lg for s in subj)
delta = pd.DataFrame(lg[[s + "_T3" for s in subj]].values - lg[[s + "_T0" for s in subj]].values,
                     index=lg.index, columns=subj)
expr = lg.mean(axis=1)
struct_ok = [g for g in STRUCT if expr[g] > 3]
assert struct_ok == STRUCT, struct_ok
d = delta.loc[[g for g in PANEL if g in delta.index]].T
contrasts("GSE65540", "3 months", d)
# genome-wide rank of the KLB fall among expressed genes (mean log2 CPM above 2)
dm = delta[expr > 2].median(axis=1)
OUT["GSE65540"] = {"n_expressed": int((expr > 2).sum()),
                   "klb_pct_rank": float((dm < dm["KLB"]).mean() * 100),
                   "klb_mean_log2cpm": float(expr["KLB"]), "fgfr1_mean_log2cpm": float(expr["FGFR1"])}

# --------------------------------------------------------------------------------------------------------------
# GSE77962 (Yoyo): baseline, after 5-week very-low-calorie or 12-week low-calorie diet, after 4 weeks weight-stable
x, m = read_series_matrix(GEO / "GSE77962_series_matrix.txt.gz")
sym = read_platform_table(GEO / "GPL11532.annot.gz", "ID", "Gene symbol")
G = gene_matrix(x, sym, "mean")
tp = char(m, "time point").map({"at study start": "S", "after weight loss period": "WL",
                                 "after weight stable period": "WS"})
assert tp.notna().all()
sid = char(m, "subject_id")
diet = char(m, "treatment")
wt = pd.to_numeric(char(m, "weight (kg)"), errors="coerce")
piv = pd.DataFrame({"gsm": m.index, "sid": sid.values, "tp": tp.values}).pivot(index="sid", columns="tp", values="gsm")
piv = piv.dropna()
piv.index = piv.index.astype(int)
piv = piv.sort_index()
dietp = pd.Series(diet.values, index=sid.values.astype(int)).groupby(level=0).first().loc[piv.index]
OUT["GSE77962"] = {"n_three_visits": int(len(piv)),
                   "n_vlcd": int((dietp == "very-low-calorie diet").sum()),
                   "n_lcd": int((dietp == "low-calorie diet").sum()),
                   "n_samples": int(m.shape[0])}
genes = [g for g in PANEL if g in G.index]
yoyo = {}
for grp, people in [("pooled", piv.index), ("VLCD", piv.index[dietp == "very-low-calorie diet"]),
                    ("LCD", piv.index[dietp == "low-calorie diet"])]:
    p = piv.loc[people]
    for a, b, ph in [("S", "WL", "weight loss"), ("WL", "WS", "weight stable"), ("S", "WS", "start to end")]:
        d = pd.DataFrame(G.loc[genes, p[b].values].values - G.loc[genes, p[a].values].values,
                         index=genes, columns=p.index).T
        cohort = "GSE77962" if grp == "pooled" else f"GSE77962 {grp}"
        yoyo[(grp, ph)] = contrasts(cohort, ph, d, struct_ok=True)
        # body weight change in the same phase (kg and percent)
        w = pd.Series(wt.loc[p[b].values].values - wt.loc[p[a].values].values, index=p.index)
        wp = 100 * w / pd.Series(wt.loc[p[a].values].values, index=p.index)
        ROWS.append({"cohort": cohort, "phase": ph, "contrast": "weight_kg", **summ(w.values)})
        ROWS.append({"cohort": cohort, "phase": ph, "contrast": "weight_pct", **summ(wp.values)})
        if grp == "pooled":
            for person, v in wp.items():
                PERSON.append({"cohort": "GSE77962", "phase": ph, "person": str(person), "contrast": "weight_pct",
                               "value": float(v)})
reversal("GSE77962", yoyo[("pooled", "weight loss")], yoyo[("pooled", "weight stable")],
         yoyo[("pooled", "start to end")], "KLB-FGFR1")
# does the size of the dip follow the size of the weight loss? (Spearman, pooled)
wl = pd.Series(wt.loc[piv["WL"].values].values - wt.loc[piv["S"].values].values, index=piv.index)
wlp = 100 * wl / pd.Series(wt.loc[piv["S"].values].values, index=piv.index)
r = stats.spearmanr(wlp.values, yoyo[("pooled", "weight loss")]["KLB-FGFR1"].loc[piv.index].values)
OUT["GSE77962"]["spearman_dip_vs_weight_pct"] = {"rho": float(r.statistic), "p": float(r.pvalue)}
# the two diets differ in both dip and weight loss, so also within each diet and adjusted for diet (partial rank
# correlation: ranks of both variables regressed on a diet indicator, residuals correlated, t test on n - 3 df)
dip = yoyo[("pooled", "weight loss")]["KLB-FGFR1"].loc[piv.index]
for arm, label in [("VLCD", "very-low-calorie diet"), ("LCD", "low-calorie diet")]:
    idx = piv.index[dietp == label]
    r = stats.spearmanr(wlp.loc[idx].values, dip.loc[idx].values)
    OUT["GSE77962"][f"spearman_dip_vs_weight_pct_{arm}"] = {"rho": float(r.statistic), "p": float(r.pvalue),
                                                             "n": int(len(idx))}
X = np.c_[np.ones(len(piv)), (dietp == "very-low-calorie diet").astype(float).values]
res = [v - X @ np.linalg.lstsq(X, v, rcond=None)[0] for v in (stats.rankdata(wlp.values), stats.rankdata(dip.values))]
rp = float(np.corrcoef(res[0], res[1])[0, 1])
tp_ = rp * np.sqrt((len(piv) - 3) / (1 - rp ** 2))
OUT["GSE77962"]["spearman_dip_vs_weight_pct_diet_adjusted"] = {"rho": rp, "p": float(2 * stats.t.sf(abs(tp_), len(piv) - 3))}

# --------------------------------------------------------------------------------------------------------------
# GSE60946 (DiOGenes qPCR panel, GUSB-normalised): baseline C1, after 8-week restriction C2, after 26-week maintenance C3
x, m = read_series_matrix(GEO / "GSE60946_series_matrix.txt.gz")
sym = read_platform_table(GEO / "GPL19141_table.txt", "ID", "Symbol")
assert sym.get("A125") == "KLB", sym.get("A125")
keep = [p for p in x.index if p in sym.index and sym[p] in PANEL]
assert (x.loc[keep] > 0).all().all()
G = np.log2(x.loc[keep]).groupby(sym.loc[keep].values).mean()
ids = m["title"].str.extract(r"^(\d+)C(\d)\b")
assert ids.notna().all().all()
person, visit = ids[0].values, ids[1].astype(int).values
dio = {}
for v in (1, 2, 3):
    sel = visit == v
    dio[v] = pd.DataFrame(G.loc[:, sel].values.T, index=person[sel], columns=G.index)
common_ids = sorted(set(dio[1].index) & set(dio[2].index) & set(dio[3].index))
OUT["GSE60946"] = {"n_three_visits": len(common_ids), "genes_on_panel": sorted(G.index.tolist())}
dsets = {}
for a, b, ph in [(1, 2, "restriction"), (2, 3, "maintenance"), (1, 3, "start to end")]:
    d = dio[b].loc[common_ids] - dio[a].loc[common_ids]
    # no FGFR1 on this panel: KLB alone and KLB against the panel's adipocyte and lipogenic genes
    cols = {"KLB": d["KLB"]}
    for g in ["SLC2A4", "LEP", "FASN", "SCD", "DGAT2", "CIDEA", "CIDEC", "LIPE", "PNPLA2", "CD68", "CD163"]:
        if g in d:
            cols[g] = d[g]
            cols[f"KLB-{g}"] = d["KLB"] - d[g]
    lp = [g for g in LIPO if g in d]
    cols["KLB-LIPO"] = d["KLB"] - d[lp].mean(axis=1)
    st = [g for g in STRUCT if g in d]
    cols["KLB-STRUCT"] = d["KLB"] - d[st].mean(axis=1)
    OUT["GSE60946"]["lipo_genes"] = lp
    OUT["GSE60946"]["struct_genes"] = st
    for name, xx in cols.items():
        ROWS.append({"cohort": "GSE60946", "phase": ph, "contrast": name, **summ(xx.values)})
    for p_, v in cols["KLB"].items():
        PERSON.append({"cohort": "GSE60946", "phase": ph, "person": str(p_), "contrast": "KLB", "value": float(v)})
    dsets[ph] = cols
reversal("GSE60946", dsets["restriction"], dsets["maintenance"], dsets["start to end"], "KLB")

# --------------------------------------------------------------------------------------------------------------
# GSE11975 (Prague): two-colour arrays, each contrast hybridised directly with a dye swap. Deposited values are
# log ratios of channel 1 over channel 2 (log base not stated); orient each array to later minus earlier phase and
# average the dye-swap pair within person. Probes collapsed to genes by the median.
x, m = read_series_matrix(GEO / "GSE11975_series_matrix.txt.gz")
sym = read_platform_table(GEO / "GPL1708.annot.gz", "ID", "Gene symbol")
sym.index = sym.index.astype(str)
G = gene_matrix(x, sym, "median")
order = {"Basal": 0, "Energy restriction": 1, "Weight stabilization": 2}
s1 = m["source_name_ch1"].str.rsplit("-", n=1).str[0].map(order)
s2 = m["source_name_ch2"].str.rsplit("-", n=1).str[0].map(order)
who1 = m["source_name_ch1"].str.rsplit("-", n=1).str[1]
who2 = m["source_name_ch2"].str.rsplit("-", n=1).str[1]
assert s1.notna().all() and s2.notna().all() and (who1 == who2).all()
sign = np.sign(s1 - s2)
genes = [g for g in PANEL if g in G.index]
Y = G.loc[genes].mul(sign.values, axis=1).T
Y["who"] = who1.values
prague = {}
for i, j, ph in [(0, 1, "restriction"), (1, 2, "stabilisation"), (0, 2, "start to end")]:
    sel = (((s1 == i) & (s2 == j)) | ((s1 == j) & (s2 == i))).values
    z = Y.loc[sel]
    assert (z.groupby("who").size() == 2).all()
    d = z.groupby("who").mean()
    d.index = d.index.astype(int)
    d = d.sort_index()
    prague[ph] = contrasts("GSE11975", ph, d, struct_ok=True)
reversal("GSE11975", prague["restriction"], prague["stabilisation"], prague["start to end"], "KLB-FGFR1")
OUT["GSE11975"] = {"n_people": int(len(prague["restriction"]["KLB"])),
                   "n_arrays": int(m.shape[0])}

# --------------------------------------------------------------------------------------------------------------
# GSE199063: women before and 2 and 5 years after gastric bypass (Clariom D, SST-RMA log2)
x, m = read_series_matrix(GEO / "GSE199063_series_matrix.txt.gz")
lab = {}
with gzip.open(GEO / "GPL23126_genes.txt.gz", "rt") as fh:
    for line in fh:
        if line.startswith("ID\t"):
            break
    for line in fh:
        if line.startswith("!platform_table_end"):
            break
        q = line.rstrip("\n").split("\t")
        if len(q) < 2:
            continue
        syms = {a.split(" // ")[1].strip() for a in q[1].split(" /// ") if a.count(" // ") >= 1}
        if len(syms) == 1:
            s = syms.pop()
            if s in PANEL:
                lab[q[0]] = s
sym = pd.Series(lab)
G = gene_matrix(x, sym, "mean")
OUT["GSE199063"] = {"probesets": {g: int((sym == g).sum()) for g in ["KLB", "FGFR1"]}}
tpt = char(m, "time_point")
sid = char(m, "subject_id")
sex = char(m, "gender")
OUT["GSE199063"]["sexes"] = sorted(sex.unique().tolist())
OUT["GSE199063"]["samples_by_time"] = {k: int(v) for k, v in tpt.value_counts().sort_index().items()}
piv = pd.DataFrame({"gsm": m.index, "sid": sid.values, "tp": tpt.values})
piv = piv[piv.tp.isin(["Baseline", "2_year", "5_year"])].pivot(index="sid", columns="tp", values="gsm")
late = {}
for tpn, ph in [("2_year", "2 years"), ("5_year", "5 years")]:
    p = piv[["Baseline", tpn]].dropna().sort_index()
    genes = [g for g in PANEL if g in G.index]
    d = pd.DataFrame(G.loc[genes, p[tpn].values].values - G.loc[genes, p["Baseline"].values].values,
                     index=genes, columns=p.index).T
    late[ph] = contrasts("GSE199063", ph, d)
    late[ph]["_d"] = d
# CIDEA rises after surgery and during weight loss in every cohort that measures it (bulk_contrasts.tsv), so the
# late structural-gene contrast is also reported without it (the other 11 structural genes and all their subsets)
OUT["GSE199063"]["struct_without_cidea"] = {}
for ph in ("2 years", "5 years"):
    d = late[ph]["_d"]
    st11 = [g for g in STRUCT if g in d and g != "CIDEA"]
    genes11, meds11 = subset_medians(d, st11)
    s11 = summ((d["KLB"] - d[st11].mean(axis=1)).values)
    OUT["GSE199063"]["struct_without_cidea"][ph] = {
        "n_genes": len(genes11), "n": s11["n"], "median": s11["median"], "ci": [s11["lo"], s11["hi"]],
        "n_up": s11["n_up"], "n_subsets": int(len(meds11)), "n_pos": int((meds11 > 0).sum()),
        "frac_pos_pct": float(100 * (meds11 > 0).mean())}
# composition regression (the primary composition test, reported with its failed positive control):
# change in KLB-FGFR1 on change in an adipocyte-minus-stromal index, 5 years; PLIN4 as positive control
d = late["5 years"]["_d"]
idx = d[["ADIPOQ", "PLIN1", "FABP4", "LIPE"]].mean(axis=1) - d[["PDGFRA", "DCN", "PTPRC", "CD68"]].mean(axis=1)
X = np.column_stack([np.ones(len(idx)), idx.values])
f = OLS((d["KLB"] - d["FGFR1"]).values, X).fit(cov_type="HC3")
fp = OLS(d["PLIN4"].values, X).fit(cov_type="HC3")
OUT["GSE199063"]["composition_regression"] = {
    "n": int(len(d)), "slope": float(f.params[1]), "slope_ci": [float(v) for v in f.conf_int()[1]],
    "intercept": float(f.params[0]), "plin4_slope": float(fp.params[1]),
    "plin4_slope_ci": [float(v) for v in fp.conf_int()[1]]}

# --------------------------------------------------------------------------------------------------------------
# GSE72158: subcutaneous fat before and 1 year after bariatric surgery (Illumina HT-12, quantile-normalised signal)
x, m = read_series_matrix(GEO / "GSE72158_series_matrix.txt.gz")
sym = read_platform_table(GEO / "GPL10558.annot.gz", "ID", "Gene symbol")
assert (x.min().min() > 0)
G = gene_matrix(np.log2(x), sym, "mean")
sid = char(m, "subject id")
tpt = char(m, "time point")
piv = pd.DataFrame({"gsm": m.index, "sid": sid.values, "tp": tpt.values}).pivot(index="sid", columns="tp", values="gsm")
p = piv[["0 days", "1 year"]].dropna().sort_index()
genes = [g for g in PANEL if g in G.index]
d = pd.DataFrame(G.loc[genes, p["1 year"].values].values - G.loc[genes, p["0 days"].values].values,
                 index=genes, columns=p.index).T
contrasts("GSE72158", "1 year", d)

# GSE66921: subcutaneous fat before and 2 years after bypass, Agilent two-colour (after vs before on one array);
# deposited log ratios of Cy5 over Cy3 oriented to after minus before
x, m = read_series_matrix(GEO / "GSE66921_series_matrix.txt.gz")
assert (m["label_ch1"] == "Cy5").all()
sym = read_platform_table(GEO / "GPL13607_table.txt", "ID", "GeneName")
sym.index = sym.index.astype(str)
G = gene_matrix(x, sym, "median")
after1 = m["source_name_ch1"].str.contains("after").values
after2 = m["source_name_ch2"].str.contains("after").values
assert (after1 != after2).all()
genes = [g for g in PANEL if g in G.index]
d = G.loc[genes].mul(np.where(after1, 1, -1), axis=1).T
d.index = m["title"].values
contrasts("GSE66921", "2 years", d)

# --------------------------------------------------------------------------------------------------------------
cols = ["cohort", "phase", "contrast", "n", "median", "lo", "hi", "n_down", "n_up", "p", "mean"]
pd.DataFrame(ROWS)[cols].to_csv(RES / "bulk_contrasts.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(SUBS).to_csv(RES / "bulk_subsets.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(PERSON).sort_values(["cohort", "phase", "contrast", "person"]).to_csv(
    RES / "person_changes.tsv", sep="\t", index=False, float_format="%.6g")
dump(OUT, RES / "n01.json")
print("done", len(ROWS), "contrasts")
