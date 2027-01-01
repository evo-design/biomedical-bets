"""IL-13 and FMO3 RNA in human airway epithelium: two donor-paired culture series, nasal brushings of 695 people, and
nasal brushings from a randomized dupilumab trial.

    python3 analysis/fmo3-age-rise/08_il13.py

GSE240741: differentiated airway epithelial cultures from eight donor series, each with a control (DMSO), two days of
IL-13, and three weeks of IL-13; kallisto abundances against RefSeq. TPM is recomputed from estimated counts and
effective lengths and summed over the four FMO3 RefSeq transcripts (and, as a check, the two that encode the reference
protein) and over the three FMO2 transcripts; values are log2(1 + TPM). The three-week change is a paired t test.
GSE185200: bulk airway cultures of six donors, untreated or IL-13; median-of-ratios size factors over genes counted in
every sample; log2(1 + normalized count); paired change.
GALA II (GSE152004): nasal brushings of 695 participants (raw counts); median-of-ratios size factors over genes counted
in every sample, log2(1 + normalized count). The type 2 (IL-13) score is the mean z score of POSTN, CLCA1, and
SERPINB2, three genes induced by IL-13 in airway epithelium; Spearman correlation with FMO3.
SINUS-52 (GSE267331): nasal brushings before and after 24 weeks of dupilumab or placebo in chronic rhinosinusitis with
nasal polyps (Affymetrix arrays, deposited normalized values). FMO3 is the mean of probe sets 206496_at and 40665_at.
For participants with both samples, the drug-placebo difference in change (Welch test) and the baseline-adjusted
difference (post ~ arm + pre, HC3 errors).

Writes results/il13_gse240741.tsv, results/il13_gse185200.tsv, results/il13_gala.tsv (no participant IDs),
results/il13_sinus52_pairs.tsv (no participant IDs), and results/il13_summary.tsv.
"""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
G = DATA / "fmo3-age-rise" / "dl" / "geo"
summ = {}

# ---------------- GSE240741 ----------------
arms = ["DMSO", "IL13_2d", "IL13_3w"]
titles = [f"donor{d}_{c}" for d in range(1, 9) for c in arms]
gsms = [f"GSM{7708549 + i}" for i in range(24)]
tpm = {}
with tarfile.open(G / "GSE240741_RAW.tar") as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        with h5py.File(io.BytesIO(tf.extractfile(m).read()), "r") as h:
            tid = np.array([x.decode() for x in h["aux/ids"][:]])
            cnt, el = h["est_counts"][:], h["aux/eff_lengths"][:]
        rate = np.where(el > 0, cnt / el, 0)
        tpm[titles[gsms.index(m.name.split("_")[0])]] = pd.Series(rate / rate.sum() * 1e6, index=tid)
T = pd.DataFrame(tpm)
sets = {"FMO3": ("NM_001002294", "NM_001319173", "NM_001319174", "NM_006894"),
        "FMO3_coding": ("NM_001002294", "NM_006894"), "FMO2": ("NM_001460", "NM_001301347", "NM_001365900")}
out = []
for name, ids in sets.items():
    tx = [i for i in T.index if i.split(".")[0] in ids]
    assert len(tx) == len(ids), (name, tx)
    v = np.log2(1 + T.loc[tx].sum(axis=0))
    for d in range(1, 9):
        out.append(dict(gene=name, donor=d, **{c: v[f"donor{d}_{c}"] for c in arms}))
K = pd.DataFrame(out)
K.to_csv(R / "il13_gse240741.tsv", sep="\t", index=False, float_format="%.6g")
for name in sets:
    k = K[K.gene == name]
    d3 = k.IL13_3w - k.DMSO
    summ[f"gse240741_{name}_strict_decline"] = int(((k.DMSO > k.IL13_2d) & (k.IL13_2d > k.IL13_3w)).sum())
    summ[f"gse240741_{name}_lower_3w"] = int((d3 < 0).sum())
    summ[f"gse240741_{name}_change_3w"] = d3.mean()
    summ[f"gse240741_{name}_p_3w"] = stats.ttest_1samp(d3, 0).pvalue
    summ[f"gse240741_{name}_baseline_tpm_median"] = float(np.median(2 ** k.DMSO - 1))
    summ[f"gse240741_{name}_baseline_tpm_min"] = float(np.min(2 ** k.DMSO - 1))
    summ[f"gse240741_{name}_baseline_tpm_max"] = float(np.max(2 ** k.DMSO - 1))

# ---------------- GSE185200 ----------------
raw = gzip.open(G / "GSE185200_counts.STAR.HUMAN.txt.gz").read().decode().replace("\r\n", "\n").replace("\r", "\n")
c = pd.read_csv(io.StringIO(raw), sep="\t", index_col=0)
sub = c[[f"UT_{i}" for i in range(1, 7)] + [f"IL13_{i}" for i in range(1, 7)]]
pos = sub[(sub > 0).all(axis=1)]
lg = np.log(pos)
nc = np.log2(1 + sub / np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0)))
out = []
for g, e in [("FMO3", "ENSG00000007933"), ("FMO2", "ENSG00000094963"), ("SCGB1A1", "ENSG00000149021"),
             ("SPDEF", "ENSG00000124664")]:
    d = np.array([nc.loc[e, f"IL13_{i}"] - nc.loc[e, f"UT_{i}"] for i in range(1, 7)])
    for i in range(1, 7):
        out.append(dict(gene=g, donor=i, untreated=nc.loc[e, f"UT_{i}"], il13=nc.loc[e, f"IL13_{i}"]))
    summ[f"gse185200_{g}_lower"] = int((d < 0).sum())
    summ[f"gse185200_{g}_change"] = d.mean()
    summ[f"gse185200_{g}_p"] = stats.ttest_1samp(d, 0).pvalue
pd.DataFrame(out).to_csv(R / "il13_gse185200.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------- GALA II ----------------
c = pd.read_csv(G / "GSE152004_695_raw_counts.txt.gz", sep="\t", index_col=0)
pos = c[(c > 0).all(axis=1)]
lg = np.log(pos)
nc = np.log2(1 + c / np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0)))
t2 = nc.loc[["POSTN", "CLCA1", "SERPINB2"]]
t2 = t2.sub(t2.mean(axis=1), axis=0).div(t2.std(axis=1), axis=0).mean(axis=0)
gala = pd.DataFrame({"t2_score": t2.values, "FMO3": nc.loc["FMO3"].values, "FMO2": nc.loc["FMO2"].values,
                     "SCGB1A1": nc.loc["SCGB1A1"].values, "SPDEF": nc.loc["SPDEF"].values})
gala.sort_values(["t2_score", "FMO3"]).to_csv(R / "il13_gala.tsv", sep="\t", index=False, float_format="%.6g")
summ["gala_n"] = len(gala)
for g in ["FMO3", "FMO2"]:
    r = stats.spearmanr(gala.t2_score, gala[g])
    summ[f"gala_{g}_rho"], summ[f"gala_{g}_p"] = r.statistic, r.pvalue
for g in ["SCGB1A1", "SPDEF"]:
    summ[f"gala_FMO3_vs_{g}_rho"] = stats.spearmanr(gala.FMO3, gala[g]).statistic
summ["gala_fmo3_cpm_median"] = float((c.loc["FMO3"] / c.sum() * 1e6).median())

# ---------------- SINUS-52 ----------------
meta, rows = {}, []
with gzip.open(G / "GSE267331_series_matrix.txt.gz", "rt") as f:
    inmat = False
    for line in f:
        if line.startswith("!Sample_"):
            k, *v = line.rstrip("\n").split("\t")
            meta.setdefault(k, []).append([x.strip('"') for x in v])
        elif line.startswith("!series_matrix_table_begin"):
            inmat = True
            hdr = [h.strip('"') for h in next(f).rstrip("\n").split("\t")]
        elif line.startswith("!series_matrix_table_end"):
            break
        elif inmat:
            rows.append(line.rstrip("\n").split("\t"))
ch = pd.DataFrame({"gsm": meta["!Sample_geo_accession"][0]})
for vals in meta["!Sample_characteristics_ch1"]:
    ch[vals[0].split(":")[0]] = [x.split(": ", 1)[1] if ": " in x else x for x in vals]
mat = pd.DataFrame([r[1:] for r in rows], index=[r[0].strip('"') for r in rows], columns=hdr[1:]) \
    .apply(pd.to_numeric, errors="coerce")
probes = {"FMO3": ["206496_at", "40665_at"], "FMO2": ["211726_s_at", "228268_at"], "POSTN": ["210809_s_at"],
          "CLCA1": ["210107_at"], "SERPINB2": ["204614_at"]}
for g, ps in probes.items():
    ch[g] = mat.loc[ps, ch.gsm].mean(axis=0).values
tcol = [c for c in ch.columns if c.startswith("time")][0]
scol = [c for c in ch.columns if c.startswith("subject")][0]
acol = [c for c in ch.columns if c.startswith("treatment")][0]
pre = ch[ch[tcol] == "Pre-Treatment"].drop_duplicates(scol).set_index(scol)
post = ch[ch[tcol] == "Post-Treatment"].drop_duplicates(scol).set_index(scol)
both = pre.index.intersection(post.index).sort_values()
df = pd.DataFrame({"arm": pre.loc[both, acol].values, "pre": pre.loc[both, "FMO3"].values,
                   "post": post.loc[both, "FMO3"].values})
for g in ["FMO2", "POSTN", "CLCA1", "SERPINB2"]:
    df[g + "_chg"] = (post.loc[both, g] - pre.loc[both, g]).values
df["chg"] = df.post - df.pre
df["drug"] = (df.arm == "Dupilumab").astype(int)
df = df.sort_values(["arm", "pre", "post"]).reset_index(drop=True)
df.to_csv(R / "il13_sinus52_pairs.tsv", sep="\t", index=False, float_format="%.6g")
a, b = df[df.drug == 1], df[df.drug == 0]


def welch(x, y):
    return x.mean() - y.mean(), stats.ttest_ind(x, y, equal_var=False).pvalue


summ["sinus_pairs_drug"], summ["sinus_pairs_placebo"] = len(a), len(b)
summ["sinus_baseline_drug"] = int((pre[acol] == "Dupilumab").sum())
summ["sinus_baseline_placebo"] = int((pre[acol] != "Dupilumab").sum())
summ["sinus_change_drug"], summ["sinus_change_placebo"] = a.chg.mean(), b.chg.mean()
summ["sinus_change_diff"], summ["sinus_change_p"] = welch(a.chg, b.chg)
summ["sinus_baseline_diff"] = a.pre.mean() - b.pre.mean()
m = smf.ols("post ~ drug + pre", data=df).fit(cov_type="HC3")
summ["sinus_ancova_diff"], summ["sinus_ancova_p"] = m.params["drug"], m.pvalues["drug"]
summ["sinus_ancova_lo"], summ["sinus_ancova_hi"] = m.conf_int().loc["drug", 0], m.conf_int().loc["drug", 1]
summ["sinus_fmo2_change_diff"], summ["sinus_fmo2_change_p"] = welch(a.FMO2_chg, b.FMO2_chg)
summ["sinus_postn_change_diff"], summ["sinus_postn_change_p"] = welch(a.POSTN_chg, b.POSTN_chg)
t2c = (df.POSTN_chg + df.CLCA1_chg + df.SERPINB2_chg) / 3
summ["sinus_drug_fmo3_vs_t2_change_rho"] = stats.spearmanr(a.chg, t2c[df.drug == 1]).statistic
pd.Series(summ).to_csv(R / "il13_summary.tsv", sep="\t", header=["value"], float_format="%.6g")
print(pd.Series(summ).to_string())
