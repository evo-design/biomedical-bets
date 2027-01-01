"""IL13RA2 RNA in ulcerative colitis (UC) colon biopsies: every number of the bet from six GEO series and GTEx.

Reads the GEO series matrices and platform annotations downloaded by fetch_data.sh (DATA/il13ra2-colitis/geo) and the
GTEx v8 median TPM record (DATA/il13ra2-colitis/gtex). Writes small tables to analysis/il13ra2-colitis/results/.

    python3 -I analysis/il13ra2-colitis/01_expression.py

Scales. GSE206285, GSE92415 (RMA) and GSE73661 (RMA) are deposited as log2 values and used as they are. GSE16879 and
GSE23597 (GCOS/MAS5) are deposited as linear intensities and are log2-transformed with a floor of 1. GSE179285
(two-colour Agilent) is deposited as linear test/reference ratios, although its processing text says log2; the scale
check below shows this, and the paired-site differences are computed on log2 of the ratios. Gene values average all
probes annotated to the gene symbol (after log2).
"""
import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

GEO = DATA / "il13ra2-colitis" / "geo"
GTEX = DATA / "il13ra2-colitis" / "gtex" / "IL13RA2_gtex_v8_median_tpm.json"
OUT = REPO / "analysis" / "il13ra2-colitis" / "results"
OUT.mkdir(parents=True, exist_ok=True)

GENES = ["IL13RA2", "S100A8", "S100A9", "COL1A1", "DCN", "FAP"]
NBOOT = 2000
SEED = 2026


# ------------------------------------------------------------------ parsing
def annot(gpl):
    """probe id -> gene symbol for GENES, from the 'Gene symbol' column of the GEO annotation file."""
    out = {}
    with gzip.open(GEO / f"{gpl}.annot.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                header = next(f).rstrip("\n").split("\t")
                break
        ix = header.index("Gene symbol")
        for line in f:
            if line.startswith("!platform_table_end"):
                break
            r = line.rstrip("\n").split("\t")
            if len(r) > ix and r[ix] in GENES:
                out[r[0]] = r[ix]
    missing = sorted(set(GENES) - set(out.values()))
    if missing:
        print(f"WARNING {gpl}: no probes for {missing}")
    return out


def series(gse, gpl, log2_floor1=False):
    """Return (metadata, gene-level values) for one series matrix."""
    probes = annot(gpl)
    meta, chars = {}, []
    vals = {}
    with gzip.open(GEO / f"{gse}_series_matrix.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                k, *v = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                if k == "!Sample_characteristics_ch1":
                    chars.append(v)
                else:
                    meta[k] = v
        cols = next(csv.reader([next(f).rstrip("\n")], delimiter="\t"))[1:]
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            k, rest = line.split("\t", 1)
            k = k.strip('"')
            if k in probes:
                vals[k] = np.array([float(x) if x.strip().strip('"') not in ("", "null", "NA") else np.nan
                                    for x in rest.rstrip("\n").split("\t")])
    md = pd.DataFrame({k: v for k, v in meta.items() if len(v) == len(cols)}, index=cols)
    for row in chars:                      # characteristics rows can mix keys across samples: parse per cell
        for s, cell in zip(cols, row):
            if ": " in cell:
                key, val = cell.split(": ", 1)
                md.loc[s, key.strip()] = val.strip()
    X = pd.DataFrame(vals, index=cols)
    if log2_floor1:
        X = np.log2(X.clip(lower=1))
    G = X.T.groupby(pd.Series(probes)).mean().T
    return md, G, sorted(k for k, v in probes.items() if v == "IL13RA2")


# ------------------------------------------------------------------ statistics
def auc(pos, neg):
    a, b = np.asarray(pos, float), np.asarray(neg, float)
    return float(((a[:, None] > b) + 0.5 * (a[:, None] == b)).mean())


def auc_boot(pos, neg):
    """Percentile 95% interval of the AUROC from NBOOT resamples within each group (fixed seed per call)."""
    rng = np.random.default_rng(SEED)
    a, b = np.asarray(pos, float), np.asarray(neg, float)
    m = (a[:, None] > b) + 0.5 * (a[:, None] == b)
    i = rng.integers(len(a), size=(NBOOT, len(a), 1))
    j = rng.integers(len(b), size=(NBOOT, 1, len(b)))
    v = m[i, j].mean((1, 2))
    return [float(x) for x in np.quantile(v, [0.025, 0.975])]


def contrast_rows(cohort, G, y):
    """Group contrasts (y = 1 non-responder / case, 0 responder / reference) for IL13RA2 and controls."""
    rows = []
    y = pd.Series(np.asarray(y, int), index=G.index)
    for g in ["IL13RA2", "S100A8", "FAP"]:
        s = G[g]
        pos, neg = s[y == 1], s[y == 0]
        lo, hi = auc_boot(pos, neg)
        rows.append(dict(cohort=cohort, measure=g, n_case=len(pos), n_ref=len(neg), diff=pos.mean() - neg.mean(),
                         auc=auc(pos, neg), lo=lo, hi=hi,
                         p=mannwhitneyu(pos, neg, alternative="two-sided").pvalue))
    cov = pd.DataFrame({"NR": y, "matrix": G[["COL1A1", "DCN"]].mean(axis=1), "inflam": G[["S100A8", "S100A9"]].mean(axis=1)})
    fit = OLS(G["IL13RA2"].values, add_constant(cov.values.astype(float))).fit(cov_type="HC3")
    ci = fit.conf_int()
    rows.append(dict(cohort=cohort, measure="IL13RA2_adjusted", n_case=int((y == 1).sum()), n_ref=int((y == 0).sum()),
                     diff=fit.params[1], auc=np.nan, lo=ci[1, 0], hi=ci[1, 1], p=fit.pvalues[1]))
    return rows


rows, samples, extra = [], [], {}

# ------------------------------------------------------------------ GSE206285: UNIFI baseline biopsies
md, G, pr = series("GSE206285", "GPL13158")
extra["unifi_il13ra2_probes"] = pr
dx = md["diagnosis"].str.lower()
uc, hc = dx == "ulcerative colitis", dx == "healthy control"
assert uc.sum() + hc.sum() == len(md), dx.value_counts()
u, h = G.loc[uc, "IL13RA2"], G.loc[hc, "IL13RA2"]
lo, hi = auc_boot(u, h)
rows.append(dict(cohort="GSE206285_UC_vs_healthy", measure="IL13RA2", n_case=len(u), n_ref=len(h), diff=u.mean() - h.mean(),
                 auc=auc(u, h), lo=lo, hi=hi, p=mannwhitneyu(u, h, alternative="two-sided").pvalue))
s8u, s8h = G.loc[uc, "S100A8"], G.loc[hc, "S100A8"]
lo, hi = auc_boot(s8u, s8h)
rows.append(dict(cohort="GSE206285_UC_vs_healthy", measure="S100A8", n_case=len(s8u), n_ref=len(s8h), diff=s8u.mean() - s8h.mean(),
                 auc=auc(s8u, s8h), lo=lo, hi=hi, p=mannwhitneyu(s8u, s8h, alternative="two-sided").pvalue))
extra["unifi_n_uc_above_max_control"] = int((u > h.max()).sum())
extra["unifi_n_uc_above_max_control_s100a8"] = int((s8u > s8h.max()).sum())
extra["unifi_median_uc_minus_median_control"] = float(u.median() - h.median())
extra["unifi_spearman_il13ra2_s100a8_uc"] = float(spearmanr(u, s8u).correlation)
heal = md["mucosal healing at week 8"]
trt = md["treatment"]
for arm, sel in [("pooled", uc), ("ustekinumab", uc & trt.str.startswith("Ustekinumab")), ("placebo", uc & trt.str.startswith("Placebo"))]:
    no, yes = sel & (heal == "N"), sel & (heal == "Y")
    rows.append(dict(cohort=f"GSE206285_healing_{arm}", measure="IL13RA2", n_case=int(no.sum()), n_ref=int(yes.sum()),
                     diff=G.loc[no, "IL13RA2"].mean() - G.loc[yes, "IL13RA2"].mean(),
                     auc=auc(G.loc[no, "IL13RA2"], G.loc[yes, "IL13RA2"]), lo=np.nan, hi=np.nan,
                     p=mannwhitneyu(G.loc[no, "IL13RA2"], G.loc[yes, "IL13RA2"], alternative="two-sided").pvalue))
    rows.append(dict(cohort=f"GSE206285_healing_{arm}", measure="S100A8", n_case=int(no.sum()), n_ref=int(yes.sum()),
                     diff=G.loc[no, "S100A8"].mean() - G.loc[yes, "S100A8"].mean(),
                     auc=auc(G.loc[no, "S100A8"], G.loc[yes, "S100A8"]), lo=np.nan, hi=np.nan,
                     p=mannwhitneyu(G.loc[no, "S100A8"], G.loc[yes, "S100A8"], alternative="two-sided").pvalue))
extra["unifi_treatments"] = {k: int(v) for k, v in trt[uc].value_counts().sort_index().items()}
extra["unifi_healing_labels"] = {k: int(v) for k, v in heal[uc].value_counts().sort_index().items()}
for s in md.index[uc | hc]:
    samples.append(dict(cohort="GSE206285", sample=s, group="UC" if uc[s] else "healthy",
                        IL13RA2=G.loc[s, "IL13RA2"], S100A8=G.loc[s, "S100A8"], healing=heal[s]))

# ------------------------------------------------------------------ GSE16879: Leuven infliximab, colon biopsies
md, G, pr = series("GSE16879", "GPL570", log2_floor1=True)
extra["leuven_il13ra2_probes"] = pr
dis, when, resp, tis = md["disease"], md["before or after first infliximab treatment"], md["response to infliximab"], md["tissue"]
ucc = (dis == "UC")
ctrl = (dis == "Control") & (tis == "Colon")
after = ucc & when.str.startswith("After")
before = ucc & when.str.startswith("Before")
rows += contrast_rows("GSE16879_IFX_after", G[after], (resp[after] == "No").astype(int))
rows += contrast_rows("GSE16879_IFX_before", G[before], (resp[before] == "No").astype(int))
cmax = G.loc[ctrl, "IL13RA2"].max()
extra["leuven_n_colon_controls"] = int(ctrl.sum())
extra["leuven_after_nr_above_max_control"] = int((G.loc[after & (resp == "No"), "IL13RA2"] > cmax).sum())
extra["leuven_after_r_above_max_control"] = int((G.loc[after & (resp == "Yes"), "IL13RA2"] > cmax).sum())
r_after, c = G.loc[after & (resp == "Yes"), "IL13RA2"], G.loc[ctrl, "IL13RA2"]
lo, hi = auc_boot(r_after, c)
rows.append(dict(cohort="GSE16879_IFX_after_R_vs_control", measure="IL13RA2", n_case=len(r_after), n_ref=len(c),
                 diff=r_after.mean() - c.mean(), auc=auc(r_after, c), lo=lo, hi=hi,
                 p=mannwhitneyu(r_after, c, alternative="two-sided").pvalue))
for s in md.index[after | ctrl]:
    samples.append(dict(cohort="GSE16879", sample=s, group="control" if ctrl[s] else ("NR" if resp[s] == "No" else "R"),
                        IL13RA2=G.loc[s, "IL13RA2"], S100A8=G.loc[s, "S100A8"], healing=""))

# ------------------------------------------------------------------ GSE23597: ACT1 infliximab arm, week 8
md, G, pr = series("GSE23597", "GPL570", log2_floor1=True)
extra["act1_il13ra2_probes"] = pr
w8 = (md["time"] == "W8") & (md["dose"] != "placebo")
y = (md.loc[w8, "wk8 response"] == "No").astype(int)
assert md.loc[w8, "subject"].nunique() == w8.sum()
rows += contrast_rows("GSE23597_IFX_w8", G[w8], y)
for s in md.index[w8]:
    samples.append(dict(cohort="GSE23597", sample=s, group="NR" if y[s] else "R",
                        IL13RA2=G.loc[s, "IL13RA2"], S100A8=G.loc[s, "S100A8"], healing=""))

# ------------------------------------------------------------------ GSE73661: vedolizumab, week 6, endoscopic subscore
md, G, pr = series("GSE73661", "GPL6244")
extra["vdz_il13ra2_probes"] = pr
arm = md["induction therapy_maintenance therapy"]
wk = md["week (w)"]
mayo = pd.to_numeric(md["mayo endoscopic subscore"], errors="coerce")
sel = arm.str.startswith("vdz") & (wk == "W6")
assert mayo[sel].notna().all()
y = (mayo[sel] >= 2).astype(int)
rows += contrast_rows("GSE73661_VDZ_w6", G[sel], y)
ctrl = arm == "CO"
extra["vdz_n_controls"] = int(ctrl.sum())
healed, c = G.loc[sel & (mayo <= 1), "IL13RA2"], G.loc[ctrl, "IL13RA2"]
lo, hi = auc_boot(healed, c)
rows.append(dict(cohort="GSE73661_VDZ_w6_healed_vs_control", measure="IL13RA2", n_case=len(healed), n_ref=len(c),
                 diff=healed.mean() - c.mean(), auc=auc(healed, c), lo=lo, hi=hi,
                 p=mannwhitneyu(healed, c, alternative="two-sided").pvalue))
extra["vdz_healed_above_max_control"] = int((healed > c.max()).sum())
extra["vdz_active_above_max_control"] = int((G.loc[sel & (mayo >= 2), "IL13RA2"] > c.max()).sum())
for s in md.index[sel | ctrl]:
    samples.append(dict(cohort="GSE73661", sample=s, group="control" if ctrl[s] else ("NR" if mayo[s] >= 2 else "R"),
                        IL13RA2=G.loc[s, "IL13RA2"], S100A8=G.loc[s, "S100A8"], healing=""))

# ------------------------------------------------------------------ GSE92415: golimumab, week 6 (and week 0)
md, G, pr = series("GSE92415", "GPL13158")
extra["gol_il13ra2_probes"] = pr
ctrl = (md["disease"] == "Healthy") & (md["treatment"] == "Healthy")      # 21 healthy-subject colon biopsies
assert ctrl.sum() == (md["disease"] == "Healthy").sum()
extra["gol_n_controls"] = int(ctrl.sum())
for visit in ["Week 6", "Week 0"]:
    sel = (md["treatment"] == "golimumab") & (md["visit"] == visit) & md["wk6response"].isin(["Yes", "No"])
    assert md.loc[sel, "subject"].nunique() == sel.sum()
    y = (md.loc[sel, "wk6response"] == "No").astype(int)
    rows += contrast_rows(f"GSE92415_GOL_{visit.replace(' ', '').lower()}", G[sel], y)
    if visit == "Week 6":
        r6, c = G.loc[sel & (md["wk6response"] == "Yes"), "IL13RA2"], G.loc[ctrl, "IL13RA2"]
        lo, hi = auc_boot(r6, c)
        rows.append(dict(cohort="GSE92415_GOL_w6_R_vs_control", measure="IL13RA2", n_case=len(r6), n_ref=len(c),
                         diff=r6.mean() - c.mean(), auc=auc(r6, c), lo=lo, hi=hi,
                         p=mannwhitneyu(r6, c, alternative="two-sided").pvalue))
        r8, c8 = G.loc[sel & (md["wk6response"] == "Yes"), "S100A8"], G.loc[ctrl, "S100A8"]
        rows.append(dict(cohort="GSE92415_GOL_w6_R_vs_control", measure="S100A8", n_case=len(r8), n_ref=len(c8),
                         diff=r8.mean() - c8.mean(), auc=auc(r8, c8), lo=np.nan, hi=np.nan,
                         p=mannwhitneyu(r8, c8, alternative="two-sided").pvalue))
        extra["gol_w6_r_above_max_control"] = int((r6 > c.max()).sum())
        extra["gol_w6_nr_above_max_control"] = int((G.loc[sel & (md["wk6response"] == "No"), "IL13RA2"] > c.max()).sum())
        for s in md.index[sel | ctrl]:
            samples.append(dict(cohort="GSE92415", sample=s, group="control" if ctrl[s] else ("NR" if y[s] else "R"),
                                IL13RA2=G.loc[s, "IL13RA2"], S100A8=G.loc[s, "S100A8"], healing=""))

# ------------------------------------------------------------------ GSE179285: scale check and paired sigmoid sites
# every value of the deposited matrix (lines starting with "!" are metadata; the table header starts with ID_REF)
M = pd.read_csv(GEO / "GSE179285_series_matrix.txt.gz", sep="\t", comment="!", index_col=0,
                na_values=["", "null", "NA"], low_memory=False)
allv = M.to_numpy(dtype=float).ravel()
allv = allv[np.isfinite(allv)]
scale = dict(n_values=int(allv.size), n_nonpositive=int((allv <= 0).sum()), median=float(np.median(allv)),
             max=float(allv.max()), min=float(allv.min()), n_probes=int(M.shape[0]), n_samples=int(M.shape[1]),
             frac_between_0_and_2=float(((allv > 0) & (allv < 2)).mean()))
del allv, M

md, G, pr = series("GSE179285", "GPL6480")        # linear ratios, probe-averaged
extra["paired_il13ra2_probes"] = pr
title = md["!Sample_title"]
ucs = (md["diagnosis"] == "Ulcerative colitis") & title.str.contains("sigmoid", case=False)
d = pd.DataFrame({"patient": title[ucs].str.split("_").str[0], "site": md.loc[ucs, "inflammation"],
                  "batch": md.loc[ucs, "batch"]})
for g in ["IL13RA2", "S100A8", "FAP"]:
    d[g] = G.loc[ucs, g]
assert not d.duplicated(["patient", "site"]).any()
inf = d[d.site == "Inflamed"].set_index("patient")
un = d[d.site == "Uninflamed"].set_index("patient")
both = sorted(inf.index.intersection(un.index))
pairs = pd.DataFrame({"patient": both, "batch_inflamed": inf.loc[both, "batch"].values,
                      "batch_uninflamed": un.loc[both, "batch"].values})
for g in ["IL13RA2", "S100A8", "FAP"]:
    pairs[f"{g}_ratio_inflamed"] = inf.loc[both, g].values
    pairs[f"{g}_ratio_uninflamed"] = un.loc[both, g].values
    pairs[f"{g}_log2_diff"] = np.log2(inf.loc[both, g].values) - np.log2(un.loc[both, g].values)
    pairs[f"{g}_linear_diff"] = inf.loc[both, g].values - un.loc[both, g].values
paired = {}
for g in ["IL13RA2", "S100A8", "FAP"]:
    x = pairs[f"{g}_log2_diff"]
    paired[g] = dict(n=int(len(x)), n_positive=int((x > 0).sum()), median_log2=float(x.median()),
                     min_log2=float(x.min()), max_log2=float(x.max()), wilcoxon_p=float(wilcoxon(x).pvalue),
                     median_linear_diff=float(pairs[f"{g}_linear_diff"].median()))
same = pairs.batch_inflamed == pairs.batch_uninflamed
xs = pairs.loc[same, "IL13RA2_log2_diff"]
paired["IL13RA2_same_batch"] = dict(n=int(len(xs)), n_positive=int((xs > 0).sum()), median_log2=float(xs.median()))
yy = (d.site == "Inflamed")
paired["unpaired"] = dict(n_inflamed=int(yy.sum()), n_uninflamed=int((~yy).sum()), n_patients=int(d.patient.nunique()),
                          auc_il13ra2=auc(d.IL13RA2[yy], d.IL13RA2[~yy]), auc_s100a8=auc(d.S100A8[yy], d.S100A8[~yy]))
# healthy controls' sigmoid colon in the same series (the UC site, one biopsy per donor), as the reference for UC
# sigmoid sites; most donors also gave an ascending/descending biopsy, which is not used
hcc = ((md["diagnosis"] == "Healthy control") & (md["tissue"] == "Colon")
       & title.str.contains("sigmoid", case=False))
assert not title[hcc].str.split("_").str[0].duplicated().any()
paired["healthy_sigmoid"] = dict(n=int(hcc.sum()), median_ratio=float(G.loc[hcc, "IL13RA2"].median()),
                                 max_ratio=float(G.loc[hcc, "IL13RA2"].max()))
paired["uc_sigmoid_median_ratio"] = dict(inflamed=float(d.IL13RA2[yy].median()), uninflamed=float(d.IL13RA2[~yy].median()))
paired["auc_uninflamed_vs_healthy_sigmoid"] = auc(d.IL13RA2[~yy], G.loc[hcc, "IL13RA2"])
paired["auc_inflamed_vs_healthy_sigmoid"] = auc(d.IL13RA2[yy], G.loc[hcc, "IL13RA2"])
for s in md.index[hcc]:
    samples.append(dict(cohort="GSE179285", sample=s, group="healthy_sigmoid", IL13RA2=G.loc[s, "IL13RA2"],
                        S100A8=G.loc[s, "S100A8"], healing=""))
for s in d.index:
    samples.append(dict(cohort="GSE179285", sample=s, group="UC_sigmoid_" + d.loc[s, "site"].lower(),
                        IL13RA2=G.loc[s, "IL13RA2"], S100A8=G.loc[s, "S100A8"], healing=""))

# ------------------------------------------------------------------ GTEx v8 healthy tissues
gt = pd.DataFrame(json.load(open(GTEX))["data"])[["tissueSiteDetailId", "median"]]
gt = gt.rename(columns={"tissueSiteDetailId": "tissue", "median": "median_tpm"})
gt = gt.sort_values(["median_tpm", "tissue"], ascending=[False, True]).reset_index(drop=True)
gt["rank"] = np.arange(1, len(gt) + 1)

# ------------------------------------------------------------------ write
R = pd.DataFrame(rows)
R.to_csv(OUT / "contrasts.tsv", sep="\t", index=False, float_format="%.6g")
S = pd.DataFrame(samples).sort_values(["cohort", "group", "sample"]).reset_index(drop=True)
S.to_csv(OUT / "samples.tsv", sep="\t", index=False, float_format="%.6g")
pairs.to_csv(OUT / "paired_sites.tsv", sep="\t", index=False, float_format="%.6g")
gt.to_csv(OUT / "gtex_il13ra2.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(dict(scale_check=scale, paired=paired, extra=extra), open(OUT / "summary.json", "w"), indent=1, sort_keys=True)
pd.set_option("display.width", 200)
print(R.round(4).to_string(index=False))
print(json.dumps(dict(scale_check=scale, paired=paired, extra=extra), indent=1, sort_keys=True))
