"""Per-cell protein, cell-size scaling, and donor age for the PAFAH1B3/PAFAH1B2 ratio.

    python3 analysis/pafah-subunit-switch/02_protein_size.py

Inputs (DATA/pafah-subunit-switch/dl, from fetch_data.sh):
  dasilvafernandes2026/  IMR-90 replicative senescence proteome and transcriptome (Supplementary Data 1 and 2):
                         equal-cell-number proteome, proteome normalized to total protein, and FPKM, stage 4 vs stage 1
  lanz2022/              protein slopes against G1 cell volume in growing primary lung fibroblasts (HLF) and hTERT
                         RPE-1 cells (Table S1, mmc2) and G1 size slopes at fixed ploidy (mmc10)
  tsitsipatis2022/       proteome of dermal fibroblasts from 82 healthy donors aged 22 to 89 (Table S2)
  GSE226189/             RNA-seq of the same 82 fibroblast lines

Steps
  1. B3/B2 (PAFAH1B3 minus PAFAH1B2, log2) slope per doubling of G1 volume, mean and each replicate.
  2. Donor proteome: OLS of B3/B2 on age (per decade), sex, BMI, and race (HC3 errors); then adding a donor size score
     (projection of each donor's centered proteome onto the external size slopes, other proteins only), for HLF, RPE-1,
     fixed-ploidy G1 size, and the ploidy slopes as a control axis; 1,000 shuffles of the HLF slopes (seed 909).
  3. Equal-cell IMR-90 proteome: observed B3/B2 change; change predicted from size scaling alone (regression of every
     other protein's change on its HLF or RPE-1 size slope, times the B3-minus-B2 slope difference), and the same after
     correcting the regression for noise in the slopes (Spearman-Brown reliability of the two replicate slopes).
     The same regression applied to the study's separate total-protein proteome (stage 4 against stage 1, 3 against 3).
  4. Same-donor RNA: B3/B2 age slope (age, sex; HC3) and Spearman correlation of RNA and protein ratios.

Writes results/size_slopes.tsv, results/donor_age.tsv, results/imr90_protein.tsv, results/donor_rna.tsv.
"""
import gzip
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from scipy.stats import pearsonr, spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / HERE.name / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
B3, B2, B1 = "Q15102", "P68402", "P43034"
CYCLE = "MKI67 CCNB1 CDC20 MCM2 PCNA TOP2A CDK1 CCNA2".split()


def sheet(path, name):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    it = wb[name].iter_rows(values_only=True)
    h = next(it)
    df = pd.DataFrame(list(it), columns=h)
    wb.close()
    return df


def num(s):
    return pd.to_numeric(s.replace({"NA": np.nan, "": np.nan}), errors="coerce")


# ---------------------------------------------------------------- 1. size slopes
size_rows = []
lz = {}
for tab, lab in [("Proteins_HLF", "HLF_G1"), ("Proteins_hTERT RPE-1", "RPE_G1")]:
    d = sheet(DL / "lanz2022" / "1-s2.0-S1097276522007134-mmc2.xlsx", tab)
    d = d[~d["Entry"].duplicated(keep=False)].set_index("Entry")
    for c in ["Mean Protein Slope", "Protein Slope (Exp #1)", "Protein Slope (Exp #2)"]:
        d[c] = num(d[c])
    lz[lab] = d
    for c, short in [("Mean Protein Slope", "mean"), ("Protein Slope (Exp #1)", "rep1"), ("Protein Slope (Exp #2)", "rep2")]:
        size_rows.append(dict(cells=lab, slope=short, B3=d.loc[B3, c], B2=d.loc[B2, c], B3_B2=d.loc[B3, c] - d.loc[B2, c]))
p10 = sheet(DL / "lanz2022" / "1-s2.0-S1097276522007134-mmc10.xlsx", "Proteins_G1size_vs_Ploidy")
p10 = p10[~p10["Entry"].duplicated(keep=False)].set_index("Entry")
for c, lab in [("Protein Slope (G1 size)", "RPE_fixed_ploidy_G1size"), ("Protein Slope (Ploidy)", "RPE_ploidy")]:
    p10[c] = num(p10[c])
    size_rows.append(dict(cells=lab, slope="mean", B3=p10.loc[B3, c], B2=p10.loc[B2, c], B3_B2=p10.loc[B3, c] - p10.loc[B2, c]))
SZ = pd.DataFrame(size_rows)
SZ["multiplier_per_doubling"] = 2 ** SZ.B3_B2
SZ.to_csv(RES / "size_slopes.tsv", sep="\t", index=False, float_format="%.6f")

# ---------------------------------------------------------------- 2. 82-donor proteome
fp = DL / "tsitsipatis2022" / "ACEL-21-e13609-s002.xlsx"
pi = sheet(fp, "Protein Intesity")
ann = sheet(fp, "Age Beta & Annotation").drop_duplicates("ProteinID").set_index("ProteinID")
meta = pi[["idno", "age", "sex", "race", "bmi"]].copy()
for c in ["age", "sex", "race", "bmi"]:
    meta[c] = pd.to_numeric(meta[c], errors="coerce")
prot = pi.iloc[:, 7:].apply(num)
prot.columns = [ann["UniprotAccession"].get(c, c) for c in prot.columns]
prot = prot.loc[:, ~pd.Index(prot.columns).duplicated(keep=False)]
y = (prot[B3] - prot[B2]).values
cyc_acc = ann.loc[ann["Gene (Primary)"].isin(CYCLE), "UniprotAccession"].tolist()


def design(extra=None):
    X = pd.DataFrame({"age10": meta.age / 10, "sex": meta.sex, "bmi": meta.bmi,
                      "race2": (meta.race == 2).astype(float), "race46": meta.race.isin([4, 6]).astype(float)})
    for k, v in (extra or {}).items():
        X[k] = v
    return add_constant(X)


donor = []


def fit(yv, X, label):
    m = OLS(yv, X, missing="drop").fit(cov_type="HC3")
    lo, hi = m.conf_int().loc["age10"]
    donor.append(dict(model=label, slope=m.params["age10"], lo=lo, hi=hi, p=m.pvalues["age10"], n=int(m.nobs)))
    return m


fit(y, design(), "B3_B2 unadjusted")
fit(prot[B3].values, design(), "PAFAH1B3 unadjusted")
fit(prot[B2].values, design(), "PAFAH1B2 unadjusted")
comp = prot.dropna(axis=1).drop(columns=[B1, B2, B3] + cyc_acc, errors="ignore")
Xc = comp - comp.mean()
axes = {"HLF_G1": lz["HLF_G1"]["Mean Protein Slope"], "RPE_G1": lz["RPE_G1"]["Mean Protein Slope"],
        "RPE_fixed_ploidy_G1size": p10["Protein Slope (G1 size)"], "RPE_ploidy": p10["Protein Slope (Ploidy)"]}
scores = {}
for lab, s in axes.items():
    s = s.dropna()
    shared = s.index.intersection(Xc.columns)
    h = s.loc[shared] - s.loc[shared].mean()
    proj = Xc[shared].values @ h.values / (h.values @ h.values)
    scores[lab] = (proj - proj.mean()) / proj.std(ddof=1)
    fit(y, design({"score": scores[lab]}), f"B3_B2 + {lab} size score")
    ms = OLS(scores[lab], design(), missing="drop").fit(cov_type="HC3")
    donor.append(dict(model=f"{lab} size score on age (SD per decade)", slope=ms.params["age10"],
                      lo=ms.conf_int().loc["age10"].iloc[0], hi=ms.conf_int().loc["age10"].iloc[1],
                      p=ms.pvalues["age10"], n=int(ms.nobs)))
rng = np.random.default_rng(909)
s = axes["HLF_G1"].dropna()
shared = s.index.intersection(Xc.columns)
h = (s.loc[shared] - s.loc[shared].mean()).values
V = Xc[shared].values
adj = OLS(y, design({"score": scores["HLF_G1"]})).fit().params["age10"]
null = []
for _ in range(1000):
    sc = V @ rng.permutation(h)
    sc = (sc - sc.mean()) / sc.std(ddof=1)
    null.append(OLS(y, design({"score": sc})).fit().params["age10"])
null = np.array(null)
donor.append(dict(model="HLF shuffles attenuating as much (count of 1000)", slope=float((null >= adj).sum()),
                  lo=np.percentile(null, 2.5), hi=np.percentile(null, 97.5), p=np.nan, n=1000))
pd.DataFrame(donor).to_csv(RES / "donor_age.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- 3. IMR-90 equal-cell proteome and size prediction
x1 = DL / "dasilvafernandes2026" / "41467_2026_77686_MOESM3_ESM.xlsx"
imr = []
eq = sheet(x1, "Proteome_equal_cell_number")
eq = eq[~eq["UniProt_ID"].duplicated(keep=False)].set_index("UniProt_ID")
a1 = [c for c in eq.columns if str(c).startswith("log2Intensity_Age1")]
a4 = [c for c in eq.columns if str(c).startswith("log2Intensity_Age4")]
chg = eq[a4].apply(num).mean(axis=1) - eq[a1].apply(num).mean(axis=1)
obs = chg[B3] - chg[B2]
imr.append(dict(quantity="equal_cell_B3", value=chg[B3], n=len(a4)))
imr.append(dict(quantity="equal_cell_B2", value=chg[B2], n=len(a4)))
imr.append(dict(quantity="equal_cell_B3_B2", value=obs, n=len(a4)))
imr.append(dict(quantity="equal_cell_proteins", value=int(chg.notna().sum()), n=len(a4)))
for lab in ["HLF_G1", "RPE_G1"]:
    d = lz[lab]
    ds = d.loc[B3, "Mean Protein Slope"] - d.loc[B2, "Mean Protein Slope"]
    sl = d["Mean Protein Slope"].drop(index=[B1, B2, B3], errors="ignore").dropna()
    bg = pd.concat([sl.rename("slope"), chg.rename("chg")], axis=1, join="inner").dropna()
    beta = OLS(bg.chg, add_constant(bg.slope)).fit().params["slope"]
    imr.append(dict(quantity=f"{lab}_background_coefficient", value=beta, n=len(bg)))
    imr.append(dict(quantity=f"{lab}_size_predicted_B3_B2", value=beta * ds, n=len(bg)))
    r = d.drop(index=[B1, B2, B3], errors="ignore")[["Protein Slope (Exp #1)", "Protein Slope (Exp #2)", "Mean Protein Slope"]].dropna()
    rr = pearsonr(r.iloc[:, 0], r.iloc[:, 1])[0]
    rel = 2 * rr / (1 + rr)
    bg2 = pd.concat([r["Mean Protein Slope"].rename("slope"), chg.rename("chg")], axis=1, join="inner").dropna()
    b2 = OLS(bg2.chg, add_constant(bg2.slope)).fit().params["slope"]
    imr.append(dict(quantity=f"{lab}_replicate_r", value=rr, n=len(r)))
    imr.append(dict(quantity=f"{lab}_reliability", value=rel, n=len(r)))
    imr.append(dict(quantity=f"{lab}_disattenuated_predicted_B3_B2", value=b2 / rel * ds, n=len(bg2)))
    # the background coefficient is the number of volume doublings implied by the proteome-wide shift
    imr.append(dict(quantity=f"{lab}_disattenuated_coefficient", value=b2 / rel, n=len(bg2)))
    imr.append(dict(quantity=f"{lab}_volume_doublings_needed", value=obs / ds, n=np.nan))
rp = sheet(x1, "Proteome_data")
rp = rp[~rp["UniProt_ID"].duplicated(keep=False)].set_index("UniProt_ID")
r1 = [c for c in rp.columns if re.fullmatch(r"Age1_GC\d", str(c))]
r4 = [c for c in rp.columns if re.fullmatch(r"Age4_GC\d", str(c))]
rchg = rp[r4].apply(num).mean(axis=1) - rp[r1].apply(num).mean(axis=1)
imr.append(dict(quantity="relative_B3", value=rchg[B3], n=len(r4)))
imr.append(dict(quantity="relative_B2", value=rchg[B2], n=len(r4)))
imr.append(dict(quantity="relative_B3_B2", value=rchg[B3] - rchg[B2], n=len(r4)))
# The total-protein proteome is a separate experiment (3 against 3). A ratio of two proteins in one sample does not
# depend on how the samples are normalized, so the same size regression is applied to it; the spread of changes over
# the proteins in both tables compares the two experiments' scales.
both_tab = pd.concat([rchg.rename("rel"), chg.rename("ecell")], axis=1, join="inner").dropna()
imr.append(dict(quantity="tables_shared_proteins", value=len(both_tab), n=np.nan))
imr.append(dict(quantity="tables_sd_equal_cell", value=both_tab.ecell.std(ddof=1), n=len(both_tab)))
imr.append(dict(quantity="tables_sd_relative", value=both_tab.rel.std(ddof=1), n=len(both_tab)))
for lab in ["HLF_G1", "RPE_G1"]:
    d = lz[lab]
    ds = d.loc[B3, "Mean Protein Slope"] - d.loc[B2, "Mean Protein Slope"]
    r = d.drop(index=[B1, B2, B3], errors="ignore")[["Protein Slope (Exp #1)", "Protein Slope (Exp #2)", "Mean Protein Slope"]].dropna()
    rr = pearsonr(r.iloc[:, 0], r.iloc[:, 1])[0]
    rel = 2 * rr / (1 + rr)
    sl = d["Mean Protein Slope"].drop(index=[B1, B2, B3], errors="ignore").dropna()
    bg = pd.concat([sl.rename("slope"), rchg.rename("chg")], axis=1, join="inner").dropna()
    beta = OLS(bg.chg, add_constant(bg.slope)).fit().params["slope"]
    imr.append(dict(quantity=f"relative_{lab}_size_predicted_B3_B2", value=beta * ds, n=len(bg)))
    bg2 = pd.concat([r["Mean Protein Slope"].rename("slope"), rchg.rename("chg")], axis=1, join="inner").dropna()
    b2 = OLS(bg2.chg, add_constant(bg2.slope)).fit().params["slope"]
    imr.append(dict(quantity=f"relative_{lab}_disattenuated_predicted_B3_B2", value=b2 / rel * ds, n=len(bg2)))
tr = sheet(DL / "dasilvafernandes2026" / "41467_2026_77686_MOESM4_ESM.xlsx", "transcriptome_data")
tr = tr[tr.Symbol.isin(["PAFAH1B3", "PAFAH1B2"])].set_index("Symbol")
t1 = [c for c in tr.columns if re.fullmatch(r"T1_\d\.robustFPKM", str(c))]
t4 = [c for c in tr.columns if re.fullmatch(r"T4_\d\.robustFPKM", str(c))]
tl = np.log2(tr[t1 + t4].astype(float) + 0.2)
td = tl[t4].mean(axis=1) - tl[t1].mean(axis=1)
imr.append(dict(quantity="transcript_B3", value=td["PAFAH1B3"], n=len(t4)))
imr.append(dict(quantity="transcript_B2", value=td["PAFAH1B2"], n=len(t4)))
imr.append(dict(quantity="transcript_B3_B2", value=td["PAFAH1B3"] - td["PAFAH1B2"], n=len(t4)))
pd.DataFrame(imr).to_csv(RES / "imr90_protein.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- 4. same-donor RNA (GSE226189)
cnt, bm = {}, []
with tarfile.open(DL / "GSE226189" / "GSE226189_RAW.tar") as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        if "geneCOUNT" not in m.name:
            continue
        parts = m.name.split("_")
        code = next(p for p in parts if re.fullmatch(r"Gt\d+", p))
        t = pd.read_csv(gzip.GzipFile(fileobj=tf.extractfile(m)), sep="\t", index_col=0)
        cnt[code] = t.iloc[:, 0]
        bm.append((code, int(next(p for p in parts if p.startswith("AGE"))[3:]), next(p for p in parts if p in ("M", "F"))))
Rn = pd.DataFrame(cnt)
Rn.index = Rn.index.astype(str).str.split(".").str[0]
Rn = Rn[Rn.index.str.startswith("ENSG")].astype(float)
lr = np.log2(Rn.loc[["ENSG00000079462", "ENSG00000168092"]].div(Rn.sum(), axis=1) * 1e6 + 0.2)
rb = pd.DataFrame(bm, columns=["code", "age", "sex"]).set_index("code")
rb["B3_B2_rna"] = lr.iloc[0] - lr.iloc[1]
Xr = add_constant(pd.DataFrame({"age10": rb.age / 10, "male": (rb.sex == "M").astype(float)}))
m = OLS(rb.B3_B2_rna, Xr).fit(cov_type="HC3")
meta["code"] = "Gt" + meta.idno.astype(str).str.split("-").str[-1]
both = meta.assign(B3_B2_prot=y).set_index("code").join(rb, rsuffix="_rna", how="inner")
if (both.age != both.age_rna).any():
    raise SystemExit("GSE226189: donor ages do not match the proteome table")
pd.DataFrame([dict(quantity="rna_age_slope", value=m.params["age10"], lo=m.conf_int().loc["age10"].iloc[0],
                   hi=m.conf_int().loc["age10"].iloc[1], n=int(m.nobs)),
              dict(quantity="rna_protein_spearman", value=spearmanr(both.B3_B2_prot, both.B3_B2_rna)[0], lo=np.nan,
                   hi=np.nan, n=len(both))]).to_csv(RES / "donor_rna.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 200)
for f in ["size_slopes", "donor_age", "imr90_protein", "donor_rna"]:
    print(f"== {f}")
    print(pd.read_csv(RES / f"{f}.tsv", sep="\t").to_string())
