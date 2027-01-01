#!/usr/bin/env python3
"""GTEx v8 (recount3 junctions via Snaptron): FMO3 exon 6 skip fraction by tissue, in paired organs of the same donors,
and against age.

Samples: the GTEx RNA-seq analysis freeze (SMAFRZE = RNASEQ), cultured cells excluded, one row per GTEx sample ID (the
deepest run). Skip fraction = exon 5-7 reads / (exon 5-7 + exon 5-6 reads), in samples with at least 5 such reads.
Outputs: results/gtex_samples.tsv.gz, gtex_tissues.tsv, gtex_pairs.tsv, gtex_age.tsv.
"""
from scipy.stats import binomtest, spearmanr
import statsmodels.formula.api as smf
from common import *

RES.mkdir(parents=True, exist_ok=True)
cols = ["rail_id", "SAMPID", "SUBJID", "SEX", "AGE", "SMTSD", "SMAFRZE", "star.number_of_input_reads_both"]
s = pd.read_csv(SNAP / "gtexv2_samples.tsv", sep="\t", usecols=cols, low_memory=False)
s = s.rename(columns={"star.number_of_input_reads_both": "n_input_reads"})
s = s[(s.SMAFRZE == "RNASEQ") & ~s.SMTSD.fillna("NA").str.startswith("Cells")]
s = s.sort_values(["SAMPID", "n_input_reads", "rail_id"]).drop_duplicates("SAMPID", keep="last")
jt = junction_table("gtexv2")
s = s.join(jt, on="rail_id")
s[list(J)] = s[list(J)].fillna(0.0)
s = add_skip(s).sort_values("rail_id").reset_index(drop=True)
print(f"GTEx samples {len(s)}, donors {s.SUBJID.nunique()}, tissues {s.SMTSD.nunique()}", flush=True)
s[["rail_id", "SAMPID", "SUBJID", "SEX", "AGE", "SMTSD", "skip", "inc5", "inc7", "local", "frac"]].to_csv(
    RES / "gtex_samples.tsv.gz", sep="\t", index=False, compression=GZ, float_format="%.6g")

# ---------------------------------------------------------------- per tissue
rows = []
for t, g in s.groupby("SMTSD"):
    gi = g[g.local >= MIN_LOCAL]
    rows.append(dict(tissue=t, n=len(g), n_inf=len(gi), median=gi.frac.median() if len(gi) else np.nan,
                     q25=gi.frac.quantile(0.25) if len(gi) else np.nan, q75=gi.frac.quantile(0.75) if len(gi) else np.nan,
                     pooled=g.skip.sum() / g.local.sum() if g.local.sum() else np.nan,
                     skip_sum=int(g.skip.sum()), inc5_sum=int(g.inc5.sum())))
tt = pd.DataFrame(rows).sort_values(["median", "tissue"], ascending=[False, True])
tt.to_csv(RES / "gtex_tissues.tsv", sep="\t", index=False, float_format="%.6g")
print(tt.to_string(index=False), flush=True)

# ---------------------------------------------------------------- paired organs of the same donors
out = []
for a, b in PAIRS:
    for thr in (MIN_LOCAL, MIN_AGE):
        x = s[(s.SMTSD == a) & (s.local >= thr)].set_index("SUBJID")
        y = s[(s.SMTSD == b) & (s.local >= thr)].set_index("SUBJID")
        com = sorted(set(x.index) & set(y.index))
        d = (x.loc[com, "frac"] - y.loc[com, "frac"]).values
        gt, lt = int((d > 0).sum()), int((d < 0).sum())
        med, lo, hi = boot_median(d)
        out.append(dict(first=a, second=b, min_reads=thr, pairs=len(com), higher=gt, lower=lt, tied=int((d == 0).sum()),
                        med_first=float(x.loc[com, "frac"].median()), med_second=float(y.loc[com, "frac"].median()),
                        med_diff=med, diff_lo=lo, diff_hi=hi, sign_p=binomtest(gt, gt + lt).pvalue))
po = pd.DataFrame(out)
po.to_csv(RES / "gtex_pairs.tsv", sep="\t", index=False, float_format="%.6g")
print(po.to_string(index=False), flush=True)
# per-donor lung and liver values for the figure
x = s[(s.SMTSD == "Lung") & (s.local >= MIN_LOCAL)].set_index("SUBJID")
y = s[(s.SMTSD == "Liver") & (s.local >= MIN_LOCAL)].set_index("SUBJID")
com = sorted(set(x.index) & set(y.index))
pd.DataFrame({"SUBJID": com, "lung": x.loc[com, "frac"].values, "liver": y.loc[com, "frac"].values}).to_csv(
    RES / "gtex_lung_liver_pairs.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- age (decade midpoints), samples with >= 10 local reads
rows = []
for t, g in s[s.local >= MIN_AGE].groupby("SMTSD"):
    g = g.copy().reset_index(drop=True)
    g["age10"] = g.AGE.map(AGE_MID) / 10
    if len(g) < 30 or g.age10.nunique() < 3:
        continue
    r = spearmanr(g.age10, g.frac)
    form = "frac ~ age10" + (" + C(SEX)" if g.SEX.nunique() > 1 else "")
    m = smf.ols(form, data=g).fit()
    rows.append(dict(tissue=t, n=len(g), slope_per_decade=m.params["age10"], slope_p=m.pvalues["age10"],
                     rho=r.statistic, rho_p=r.pvalue))
ag = pd.DataFrame(rows).sort_values("tissue")
ag.to_csv(RES / "gtex_age.tsv", sep="\t", index=False, float_format="%.6g")
print(ag.to_string(index=False), flush=True)
# age-bin medians for the figure
rows = []
for t in ["Lung", "Artery - Tibial", "Liver"]:
    g = s[(s.SMTSD == t) & (s.local >= MIN_AGE)]
    for a, gg in g.groupby("AGE"):
        rows.append(dict(tissue=t, age=a, n=len(gg), median=gg.frac.median(), q25=gg.frac.quantile(0.25),
                         q75=gg.frac.quantile(0.75)))
pd.DataFrame(rows).to_csv(RES / "gtex_age_bins.tsv", sep="\t", index=False, float_format="%.6g")
