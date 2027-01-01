"""FMO3 exon 6 skipping in GTEx lung and liver, from recount3 junction counts served by Snaptron (gtexv2, GTEx v8).

    python3 analysis/fmo3-age-rise/10_exon6.py

Two junctions on the plus strand of chr1 (hg38, 1-based intron coordinates): exon 5 to exon 7 (171108222-171114006,
exon 6 skipped) and exon 5 to exon 6 (171108222-171110797, exon 6 included). Exon 6 is 200 nt, so skipping shifts the
reading frame. The skip fraction of a sample is skipped / (skipped + included) reads. Samples of the RNA-seq freeze
are kept, one run per sample (the run with the most input reads), with a minimum of 5 local reads; lung and liver are
compared within donors who have both (sign test). Lung skipping against age uses samples with at least 10 local reads
and the GTEx tissue-model covariates (sex, death class, center, RIN, ischemic time).

Writes results/exon6_samples.tsv (tissue, age bracket, counts; no sample IDs) and results/exon6_summary.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from scipy.stats import t as tdist

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
S = DATA / "fmo3-age-rise" / "dl" / "snaptron"
G = DATA / "fmo3-age-rise" / "dl" / "gtex"
JX = {"skip": "171108222_171114006", "incl": "171108222_171110797"}
MIN_PAIR, MIN_AGE = 5, 10

counts = {}
for name, co in JX.items():
    j = pd.read_csv(S / f"gtexv2_chr1_{co}.tsv", sep="\t")
    j = j[(j.strand == "+") & (j.start == int(co.split("_")[0])) & (j.end == int(co.split("_")[1]))]
    assert len(j) == 1, (name, len(j))
    c = {}
    for tok in j.samples.iloc[0].strip(",").split(","):
        rid, v = tok.split(":")
        c[int(rid)] = c.get(int(rid), 0) + int(v)
    counts[name] = pd.Series(c)
s = pd.read_csv(S / "gtexv2_samples.tsv", sep="\t", low_memory=False,
                usecols=["rail_id", "SAMPID", "SUBJID", "SMAFRZE", "star.number_of_input_reads"])
s = s[s.SMAFRZE == "RNASEQ"].sort_values(["star.number_of_input_reads", "rail_id"]) \
    .drop_duplicates("SAMPID", keep="last")
sa = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", index_col=0, low_memory=False)
sp = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t", index_col=0)
s = s.join(sa[["SMTSD", "SMRIN", "SMTSISCH", "SMCENTER"]], on="SAMPID").join(sp, on="SUBJID")
s["skip"] = s.rail_id.map(counts["skip"]).fillna(0).astype(int)
s["incl"] = s.rail_id.map(counts["incl"]).fillna(0).astype(int)
s["local"] = s.skip + s.incl
s["frac"] = np.where(s.local > 0, s.skip / s.local.replace(0, np.nan), np.nan)
out = s[s.SMTSD.isin(["Lung", "Liver"])][["SMTSD", "AGE", "skip", "incl"]].sort_values(["SMTSD", "AGE", "skip", "incl"])
out.to_csv(R / "exon6_samples.tsv", sep="\t", index=False)

summ = {}
x = s[(s.SMTSD == "Lung") & (s.local >= MIN_PAIR)].drop_duplicates("SUBJID").set_index("SUBJID").frac
y = s[(s.SMTSD == "Liver") & (s.local >= MIN_PAIR)].drop_duplicates("SUBJID").set_index("SUBJID").frac
com = x.index.intersection(y.index)
diff = x[com] - y[com]
gt, lt = int((diff > 0).sum()), int((diff < 0).sum())
summ.update(pairs=len(com), lung_higher=gt, lung_lower=lt, ties=int((diff == 0).sum()), lung_median=x[com].median(),
            liver_median=y[com].median(), sign_p=binomtest(gt, gt + lt).pvalue,
            lung_samples=int((s.SMTSD == "Lung").sum()), lung_pooled=s.loc[s.SMTSD == "Lung", "skip"].sum() /
            s.loc[s.SMTSD == "Lung", "local"].sum())

lu = s[(s.SMTSD == "Lung") & (s.local >= MIN_AGE)].dropna(subset=["SMRIN", "SMTSISCH"]).copy()
lu["age_dec"] = (lu.AGE.str[:2].astype(float) + 5 - 45) / 10
z = pd.get_dummies(lu[["SEX", "DTHHRDY", "SMCENTER"]].fillna(-1).astype(str), drop_first=True, dtype=float)
X = np.column_stack([lu.age_dec.values, np.ones(len(lu)), lu.SMRIN.values, lu.SMTSISCH.values / 60, z.values])
b, *_ = np.linalg.lstsq(X, lu.frac.values, rcond=None)
e = lu.frac.values - X @ b
dfree = len(lu) - np.linalg.matrix_rank(X)
se = np.sqrt(e @ e / dfree * np.linalg.pinv(X.T @ X)[0, 0])
summ.update(lung_age_n=len(lu), lung_age_slope=b[0], lung_age_p=2 * tdist.sf(abs(b[0] / se), dfree))
pd.Series(summ).to_csv(R / "exon6_summary.tsv", sep="\t", header=["value"], float_format="%.6g")
print(pd.Series(summ).to_string())
