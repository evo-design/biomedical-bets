"""Step 2: PIP-weighted rates of primate-specific constraint by trait class, with controls and strata.

Reads WORK/csv.parquet, WORK/studies.tsv, and results/thresholds.tsv (step 1). Writes small tables to results/:
  class_rates.tsv     every class x source (GWAS Catalog, FinnGen): PIP-weighted primate-specific constraint (psc)
                      rate with a 95% bootstrap interval over credible-set loci, PIP mass on psc bases, the rate
                      expected from the 1-Mb regional background, observed/expected, PIP shares on mammal-unconstrained
                      (mammal phyloP < median) and mammal-constrained (>= 95th percentile) bases, and the rate of
                      primate constraint among mammal-unconstrained bases
  ratios.tsv          AD and PD rates divided by each comparator rate, with bootstrap intervals
  strata.tsv          GWAS Catalog sets of the eleven named classes split or filtered by fine-mapping method, minor
                      allele frequency, study size, the HLA and APOE regions, locus-equal weighting, and the top
                      variant of each set; MAF-standardized comparator rates
  ad_subgroups.tsv    AD studies split into clinical diagnosis, family-history proxy, and biomarker or other analyses
                      (trait text and the study's sample description), overall and in studies under 50,000 people
  ad_studies.tsv      the subgroup of every AD study with scored credible sets
  pip_control.tsv     method check: within credible sets, PIP-weighted minus unweighted mean mammal phyloP
Weights are fine-mapping posterior inclusion probabilities (PIP); only SNVs with both scores are used.
"""
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import COMPARATORS, FOCUS, MAIN, N_BOOT, OT, RES, SEED_BOOT, WORK, write_tsv

thr = pd.read_csv(RES / "thresholds.tsv", sep="\t").set_index("key")["value"]
Tm, Tp, Tm95 = thr["mam_P50"], thr["pri_P95"], thr["mam_P95"]
print("thresholds: mammal P50", Tm, "mammal P95", Tm95, "primate P95", Tp, flush=True)

v = pd.read_parquet(WORK / "csv.parquet", columns=[
    "credibleSetId", "studyId", "cls", "finngen", "fineMappingMethod", "chrom", "pos", "bin", "snv",
    "posteriorProbability", "effectAlleleFrequency", "nSamples", "mam", "pri", "bg_psc"])
n0 = len(v)
v = v[v.snv & v.mam.notna() & v.pri.notna()].copy()
print("rows", n0, "-> SNVs with both scores", len(v), flush=True)
if v.empty:
    raise RuntimeError("no scored SNVs")
for col in ["credibleSetId", "studyId", "cls", "chrom", "fineMappingMethod"]:
    v[col] = v[col].astype(str)
v = v.reset_index(drop=True)
v["pip"] = v.posteriorProbability.astype(float)
v["psc"] = ((v.pri >= Tp) & (v.mam < Tm)).astype(float)
v["unc"] = (v.mam < Tm).astype(float)
v["conm"] = (v.mam >= Tm95).astype(float)
v["pri_hi"] = (v.pri >= Tp).astype(float)
v["fm"] = np.where(v.fineMappingMethod == "PICS", "PICS", "SuSiE")
v["src"] = np.where(v.finngen, "FinnGen", "GWAS Catalog")
v["maf"] = np.minimum(v.effectAlleleFrequency, 1 - v.effectAlleleFrequency)
# credible-set locus = 1-Mb bin of the set's highest-PIP variant (ties broken by position)
order = v.sort_values(["credibleSetId", "pip", "chrom", "pos"], ascending=[True, False, True, True], kind="mergesort")
top = order.drop_duplicates("credibleSetId")
v = v.merge(top[["credibleSetId", "chrom", "bin"]].rename(columns={"chrom": "tc", "bin": "tb"}), on="credibleSetId", how="left")
v["cs_locus"] = v.tc + ":" + v.tb.astype(str)
v = v.drop(columns=["tc", "tb"])


def rng_for(*key):
    return np.random.default_rng([SEED_BOOT, zlib.crc32("|".join(map(str, key)).encode())])


def rate(df, col="psc", w="pip"):
    s = df[w].sum()
    return float((df[col] * df[w]).sum() / s) if s > 0 else np.nan


def boot(df, key, col="psc"):
    """PIP-weighted rate, its 95% interval and draws, resampling credible-set loci with replacement."""
    g = df.assign(_n=df[col] * df.pip).groupby("cs_locus")
    num = g._n.sum().to_numpy()
    den = g.pip.sum().to_numpy()
    k = len(num)
    if k < 2:
        return np.nan, np.nan, None
    idx = rng_for(*key).integers(0, k, size=(N_BOOT, k))
    d = num[idx].sum(1) / den[idx].sum(1)
    lo, hi = np.percentile(d, [2.5, 97.5])
    return float(lo), float(hi), d


# ---------------------------------------------------------------- 1. class rates
rows, draws = [], {}
for (cls, src), df in v.groupby(["cls", "src"], sort=True):
    lo, hi, d = boot(df, ("class", cls, src))
    if src == "GWAS Catalog":
        draws[cls] = d
    unc = df[df.unc == 1]
    rows.append(dict(
        cls=cls, src=src, n_studies=df.studyId.nunique(), n_sets=df.credibleSetId.nunique(),
        n_loci=df.cs_locus.nunique(), n_rows=len(df), sum_pip=df.pip.sum(), psc=rate(df), psc_lo=lo, psc_hi=hi,
        psc_pipmass=(df.psc * df.pip).sum(), exp_bg=rate(df, "bg_psc"), oe=rate(df) / rate(df, "bg_psc"),
        share_unc=rate(df, "unc"), share_conm=rate(df, "conm"), cond_pri_given_unc=rate(unc, "pri_hi"),
        frac_pics=float((df.drop_duplicates("credibleSetId").fm == "PICS").mean()),
        med_nsamples=float(df.drop_duplicates("studyId").nSamples.median())))
C = pd.DataFrame(rows).sort_values(["src", "psc", "cls"]).reset_index(drop=True)
C["rank_low"] = C.groupby("src").psc.rank(method="min").astype(int)
write_tsv(C, RES / "class_rates.tsv")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
print(C[["cls", "src", "n_sets", "n_loci", "psc", "psc_lo", "psc_hi", "oe", "rank_low"]].to_string(), flush=True)

# ---------------------------------------------------------------- 2. rate ratios
rr = []
for a in FOCUS:
    for b in COMPARATORS:
        ra = C[(C.cls == a) & (C.src == "GWAS Catalog")].psc.item()
        rb = C[(C.cls == b) & (C.src == "GWAS Catalog")].psc.item()
        d = draws[a] / draws[b]
        rr.append(dict(num=a, den=b, ratio=ra / rb, lo=float(np.percentile(d, 2.5)), hi=float(np.percentile(d, 97.5)),
                       fold=rb / ra, p_boot_ge1=float((d >= 1).mean())))
R = pd.DataFrame(rr)
write_tsv(R, RES / "ratios.tsv")
print(R.to_string(), flush=True)

# ---------------------------------------------------------------- 3. strata (GWAS Catalog, eleven named classes)
names = [k for k, _ in MAIN]
g = v[(v.src == "GWAS Catalog") & v.cls.isin(names)].copy()
g["maf_bin"] = pd.cut(g.maf, [-0.001, 0.01, 0.05, 0.2, 0.5], labels=["<1%", "1-5%", "5-20%", "20-50%"]).astype(str)
g["n_bin"] = pd.cut(g.nSamples, [0, 50_000, 200_000, 500_000, 1e10],
                    labels=["<50k", "50-200k", "200-500k", ">500k"]).astype(str)
g["hla_apoe"] = (((g.chrom == "chr6") & g.pos.between(25_000_000, 34_000_000))
                 | ((g.chrom == "chr19") & g.pos.between(44_000_000, 46_000_000)))
srows = []


def add(stratum, level, cls, df, ci=True):
    lo, hi, _ = boot(df, ("stratum", stratum, level, cls)) if ci else (np.nan, np.nan, None)
    srows.append(dict(stratum=stratum, level=level, cls=cls, n_sets=df.credibleSetId.nunique(),
                      n_loci=df.cs_locus.nunique(), sum_pip=df.pip.sum(), psc=rate(df), lo=lo, hi=hi,
                      psc_pipmass=(df.psc * df.pip).sum(), exp_bg=rate(df, "bg_psc")))


for cls, df in g.groupby("cls", sort=True):
    for lev, x in df.groupby("fm", sort=True):
        add("fine-mapping method", lev, cls, x)
    for lev, x in df.groupby("maf_bin", sort=True):
        add("minor allele frequency", lev, cls, x)
    add("common SNVs (MAF > 5%)", "all", cls, df[df.maf > 0.05])
    for lev, x in df.groupby("n_bin", sort=True):
        add("study size", lev, cls, x)
    add("studies of at least 100,000 people", "all", cls, df[df.nSamples >= 100_000])
    add("HLA and APOE regions removed", "all", cls, df[~df.hla_apoe])
    # locus-equal weighting: the PIP-weighted rate within each credible-set locus, then the mean over loci
    per = df.assign(_n=df.psc * df.pip).groupby("cs_locus")[["_n", "pip"]].sum()
    per = per._n / per.pip
    srows.append(dict(stratum="locus-equal weighting", level="all", cls=cls, n_sets=df.credibleSetId.nunique(),
                      n_loci=len(per), sum_pip=np.nan, psc=float(per.mean()), lo=np.nan, hi=np.nan,
                      psc_pipmass=np.nan, exp_bg=np.nan))
    # top variant of each set (unweighted fraction)
    t = df.sort_values(["credibleSetId", "pip", "pos"], ascending=[True, False, True], kind="mergesort")
    t = t.drop_duplicates("credibleSetId")
    srows.append(dict(stratum="top variant per set", level="all", cls=cls, n_sets=len(t), n_loci=t.cs_locus.nunique(),
                      sum_pip=float(t.psc.sum()), psc=float(t.psc.mean()), lo=np.nan, hi=np.nan,
                      psc_pipmass=np.nan, exp_bg=np.nan))
# MAF-standardized rates: each class's rate in fine MAF bins, averaged with the AD (or PD) PIP-by-MAF weights
gm = g[g.maf.notna()].copy()
gm["mafb"] = pd.cut(gm.maf, [-0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5], labels=False)
tab = gm.assign(_n=gm.psc * gm.pip).groupby(["cls", "mafb"])[["_n", "pip"]].sum()
tab["rate"] = tab._n / tab.pip
for ref in FOCUS:
    w = tab.loc[ref, "pip"] / tab.loc[ref, "pip"].sum()
    for cls in names:
        r = tab.loc[cls, "rate"].reindex(w.index)
        ok = r.notna()
        srows.append(dict(stratum=f"MAF-standardized to {ref}", level="all", cls=cls, n_sets=np.nan, n_loci=np.nan,
                          sum_pip=np.nan, psc=float((w[ok] * r[ok]).sum() / w[ok].sum()), lo=np.nan, hi=np.nan,
                          psc_pipmass=np.nan, exp_bg=np.nan))
S = pd.DataFrame(srows).sort_values(["stratum", "level", "cls"]).reset_index(drop=True)
write_tsv(S, RES / "strata.tsv")
for s, df in S.groupby("stratum"):
    print("\n##", s)
    print(df.pivot_table(index="level", columns="cls", values="psc").round(5).to_string(), flush=True)

# ---------------------------------------------------------------- 4. AD subgroups
# Family-history proxy: the trait or the study's sample description names proxy, family-history, parental, or
# relative-reported cases (e.g., meta-analyses that add UK Biobank proxy cases to clinical cases). Biomarker or other:
# biomarker, APOE-stratified, interaction, age-of-onset, progression, subtype, polygenic-score, multi-trait (MTAG),
# pleiotropy, and self-reported dementia or medication analyses. Clinical diagnosis: the remaining case-control
# studies of diagnosed AD (clinical, late- or early-onset, ICD-10, PheCode, or registry definitions).
AD_PROXY = r"family history|parental|proxy|maternal|paternal|father|mother|sibling|illnesses of"
AD_OTHER = (r"biomarker|csf|cerebrospinal|amyloid|tau|plasma|interaction|apoe|polygenic|pleiotropy|mtag|medication|"
            r"includes alzheimer|assessment scale|cognitive|progression|progressive|psychosis|pathology|lewy|"
            r"resilience|sphingomyel|proteins|onset between|onset at|age of onset|age at onset|smok|hypertension|"
            r"posterior cortical|reflux|peptic|subgroup")
st = pd.read_csv(WORK / "studies.tsv", sep="\t", usecols=["studyId", "traitFromSource"])
samp = pd.read_parquet(OT / "study", columns=["studyId", "initialSampleSize"])
ad = g[g.cls == "AD"].merge(st, on="studyId", how="left").merge(samp, on="studyId", how="left")
tl = ad.traitFromSource.fillna("").str.lower().str.replace("\u2019", "'")
sl = ad.initialSampleSize.fillna("").str.lower()
ad["sub"] = np.where(tl.str.contains(AD_PROXY) | sl.str.contains(AD_PROXY), "family-history proxy",
                     np.where(tl.str.contains(AD_OTHER), "biomarker or other", "clinical diagnosis"))
arows = []
for s, df in ad.groupby("sub", sort=True):
    lo, hi, _ = boot(df, ("ad_sub", s))
    small = df[df.nSamples < 50_000]
    arows.append(dict(subgroup=s, n_studies=df.studyId.nunique(), n_sets=df.credibleSetId.nunique(),
                      n_loci=df.cs_locus.nunique(), psc=rate(df), lo=lo, hi=hi, psc_pipmass=(df.psc * df.pip).sum(),
                      med_nsamples=float(df.drop_duplicates("studyId").nSamples.median()),
                      n_sets_lt50k=small.credibleSetId.nunique(), psc_lt50k=rate(small)))
A = pd.DataFrame(arows)
write_tsv(A, RES / "ad_subgroups.tsv")
print(A.to_string(), flush=True)
ads = ad.groupby(["studyId", "sub"]).agg(traitFromSource=("traitFromSource", "first"), nSamples=("nSamples", "first"),
                                         n_sets=("credibleSetId", "nunique")).reset_index()
write_tsv(ads.sort_values(["sub", "studyId"])[["studyId", "sub", "n_sets", "nSamples", "traitFromSource"]],
          RES / "ad_studies.tsv")

# ---------------------------------------------------------------- 5. method check: PIP tracks mammal constraint
x = v[v.src == "GWAS Catalog"]
x = x.assign(_pm=x.pip * x.mam)
gs = x.groupby(["cls", "credibleSetId"]).agg(n=("mam", "size"), pm=("_pm", "sum"), p=("pip", "sum"), mm=("mam", "mean"))
gs = gs[(gs.n >= 2) & (gs.p > 0)]
gs["diff"] = gs.pm / gs.p - gs.mm
P = gs.groupby(level="cls").agg(n_sets=("diff", "size"), mean_diff=("diff", "mean"),
                                frac_positive=("diff", lambda d: float((d > 0).mean()))).reset_index()
P = pd.concat([P, pd.DataFrame([dict(cls="ALL", n_sets=len(gs), mean_diff=float(gs["diff"].mean()),
                                     frac_positive=float((gs["diff"] > 0).mean()))])], ignore_index=True)
write_tsv(P, RES / "pip_control.tsv")
print(P.to_string(), flush=True)
print("done", flush=True)
