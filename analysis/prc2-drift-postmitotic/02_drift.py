"""PRC2-target methylation drift in mitotic and post-mitotic tissues of the same species (GSE223748).

CpG sets
  PRC2      probes whose hg19 Ernst-lab chromatin state is bivalent promoter or Polycomb-repressed (BivProm, ReprPC),
            mapped in >= 90% of species with >= 3 samples, and with mean beta < 0.25 in young humans (<= 27 years) and
            young mice (<= 0.23 years)
  NON       the same mapping and low-baseline rules, other chromatin states
  A probe is unmapped in a species if its mean beta is within 0.02 of 0.5 and its SD < 0.01 there.
Per sample: mean beta over the set (unmapped probes of that species removed).
Samples: no intervention (or control), known age >= 0.

Drift (H1): per species x tissue stratum (>= 12 samples, age span >= 10% of maximum lifespan), slope k0 of mean PRC2
beta on log(age + gestation) and, over adults (age >= sexual maturity, >= 8 samples), the linear slope (AROCM). Per
species, the median over its mitotic and its post-mitotic strata; species with both are paired.
Dispersion (H2): per adult species x tissue cohort (>= 30 samples, age span >= 25% of maximum lifespan), residuals of
each CpG's M value (or beta) on age, age squared, and array-chip indicators (chips with >= 3 samples); dispersion =
mean absolute residual over the set; Spearman rho of dispersion with age.

Gestation: AnAge (anage49.csv) by exact Latin name, then binomial, then common name (results/gestation.tsv).

Writes results/strata_{orig_lists,strict_no_liver_fibro}.tsv, H1_paired.json, prc2_set.txt, dispersion_cohorts.tsv,
H2_dispersion.json, samples_used.tsv.gz, sets.json, gestation.tsv.
"""
import json
import time

import numpy as np
import pandas as pd
from scipy import stats

from common import ANAGE, ANNOT, MIT, MIT_STRICT, PM, RES, WORK, need

t0 = time.time()
RES.mkdir(exist_ok=True)


def log(*a):
    print(f"[{time.time() - t0:7.1f}s]", *a, flush=True)


B = np.load(need(WORK / "beta_f32.npy"))
cpgs = pd.read_csv(WORK / "cpgs.txt", header=None)[0].values
cols = pd.read_csv(WORK / "cols.txt", header=None)[0].values
meta = pd.read_csv(WORK / "meta.tsv", sep="\t", low_memory=False).set_index("sentrix").loc[cols].reset_index()
meta["age"] = pd.to_numeric(meta["age"], errors="coerce")
meta["MLS"] = pd.to_numeric(meta["maximumlifespanyears"], errors="coerce")
meta["TSM"] = pd.to_numeric(meta["ageatsexualmaturityyears"], errors="coerce")
meta["mass"] = pd.to_numeric(meta["average_adultweight"], errors="coerce")
meta["chip"] = meta["sentrix"].str.split("_").str[0]
ok_int = meta["intervention"].isna() | meta["intervention"].isin(["WT", "Control", "Normal", "1.Control"])
meta["use"] = ok_int & meta["age"].notna() & (meta["age"] >= 0)
log("samples usable", meta["use"].sum(), "of", len(meta))
an = pd.read_csv(need(ANAGE), encoding="latin-1", low_memory=False)
an["gest_days"] = pd.to_numeric(an["Gestation.Incubation..days."], errors="coerce")
an = an[an["gest_days"].notna()]


def binomial(x):
    return " ".join(str(x).lower().split()[:2])


def lookup(keys, values):
    """Key -> gestation in days, keeping only keys whose AnAge rows agree on one value."""
    d = pd.DataFrame({"k": keys, "v": values, "name": an["SpeciesLatinName"].values}).dropna(subset=["k"])
    g = d.groupby("k").agg(v=("v", "first"), nv=("v", "nunique"), name=("name", "first"))
    g = g[g["nv"] == 1]
    return dict(zip(g.index, zip(g["v"], g["name"])))


# AnAge gestation per species: exact Latin name, then the binomial (drops a subspecies on either side), then the GEO
# common name against AnAge common names, which resolves renamed genera (Notamacropus/Macropus, Osphranter/Macropus,
# Nannospalax/Spalax, and others) and the vervet, whose own AnAge row has no gestation.
by_name = lookup(an["SpeciesLatinName"].str.lower().values, an["gest_days"].values)
by_binomial = lookup(an["SpeciesLatinName"].map(binomial).values, an["gest_days"].values)
by_common = lookup(an["CommonNames"].str.lower().str.strip().values, an["gest_days"].values)
gest_rows = []
for org, com in meta.groupby("organism")["speciescommonname"].first().items():
    for src, d, k in [("latin_name", by_name, org.lower()), ("binomial", by_binomial, binomial(org)),
                      ("common_name", by_common, str(com).lower().strip())]:
        if k in d:
            gest_rows.append(dict(organism=org, gestation_days=d[k][0], source=src, anage_name=d[k][1]))
            break
    else:
        gest_rows.append(dict(organism=org, gestation_days=np.nan, source="none", anage_name=""))
G = pd.DataFrame(gest_rows)
meta["gest"] = meta["organism"].map(dict(zip(G["organism"], G["gestation_days"] / 365.25)))
Gu = G[G["organism"].isin(meta.loc[meta["use"], "organism"])].sort_values("organism")
Gu.to_csv(RES / "gestation.tsv", sep="\t", index=False)
log("gestation by source (species used):", Gu["source"].value_counts().to_dict())
if (Gu["source"] == "none").any():
    print("WARNING no AnAge gestation for", Gu.loc[Gu["source"] == "none", "organism"].tolist(), "(0.1 years used)")
meta["gest"] = meta["gest"].fillna(0.1)  # only species without any AnAge gestation (none among the species used)
a = pd.read_csv(need(ANNOT), usecols=[3, 12])
a.columns = ["probe", "vu"]
vu = pd.Series(a["vu"].values, index=a["probe"]).reindex(cpgs)
isPRC2 = vu.fillna("").str.contains(r"BivProm|ReprPC").values
species = meta["organism"].values
sp_list = pd.Series(species).value_counts()
sp_multi = sp_list[sp_list >= 3].index.tolist()
unm = {}
for s in sp_multi:
    X = B[:, np.where(species == s)[0]]
    unm[s] = (np.abs(X.mean(1) - 0.5) < 0.02) & (X.std(1) < 0.01)
univ = (1 - np.vstack([unm[s] for s in sp_multi]).mean(0)) >= 0.90
log("species >= 3 samples", len(sp_multi), "universal mapped probes", univ.sum())


def young_mean(org, maxage):
    idx = np.where((species == org) & meta["use"].values & (meta["age"].values <= maxage))[0]
    return B[:, idx].mean(1), len(idx)


yh, nh = young_mean("Homo sapiens", 27.0)
ym, nm = young_mean("Mus musculus", 0.23)
log("young human n", nh, "young mouse n", nm)
low = (yh < 0.25) & (ym < 0.25)
PRC2 = isPRC2 & univ & low
NON = (~isPRC2) & univ & low
log("PRC2 set", PRC2.sum(), "NON low-baseline set", NON.sum(), "all PRC2-state probes", isPRC2.sum())
pd.DataFrame({"cpg": cpgs[PRC2]}).to_csv(RES / "prc2_set.txt", index=False)
meanP = np.full(len(meta), np.nan)
meanN = np.full(len(meta), np.nan)
for s in pd.unique(species):
    idx = np.where(species == s)[0]
    mP, mN = PRC2.copy(), NON.copy()
    if s in unm:
        mP &= ~unm[s]
        mN &= ~unm[s]
    meanP[idx] = B[mP][:, idx].mean(0)
    meanN[idx] = B[mN][:, idx].mean(0)
meta["meanP"], meta["meanN"] = meanP, meanN
meta.loc[meta["use"], ["sentrix", "organism", "tissue", "age", "gest", "TSM", "MLS", "meanP", "meanN"]].to_csv(
    RES / "samples_used.tsv.gz", sep="\t", index=False, float_format="%.6g",
    compression={"method": "gzip", "mtime": 0})
counts = dict(n_samples_total=len(meta), n_samples_used=int(meta["use"].sum()),
              n_species_total=int(meta["organism"].nunique()), n_probes=len(cpgs), n_species_ge3=len(sp_multi),
              n_universal=int(univ.sum()), n_prc2_state=int(isPRC2.sum()), n_prc2=int(PRC2.sum()), n_non=int(NON.sum()),
              n_young_human=int(nh), n_young_mouse=int(nm))
json.dump(counts, open(RES / "sets.json", "w"), indent=1)
log(counts)


def cls(t, mit):
    if t in mit:
        return "Mit"
    if t in PM:
        return "PM"
    return None


def strata_table(mit, min_n=12, span_frac=0.1):
    rows = []
    m = meta[meta["use"]]
    for (s, t), g in m.groupby(["organism", "tissue"]):
        c = cls(t, mit)
        if c is None or len(g) < min_n:
            continue
        MLS = g["MLS"].iloc[0]
        if not np.isfinite(MLS) or (g["age"].max() - g["age"].min()) < span_frac * MLS:
            continue   # a species without a maximum lifespan cannot pass the span rule
        x = np.log(g["age"].values + g["gest"].values)
        y = g["meanP"].values
        k0 = np.polyfit(x, y, 1)[0]
        ga = g[g["age"] >= g["TSM"]]
        aroc = (np.polyfit(ga["age"].values, ga["meanP"].values, 1)[0]
                if len(ga) >= 8 and ga["age"].max() - ga["age"].min() > 0 else np.nan)
        rows.append(dict(organism=s, tissue=t, cls=c, n=len(g), k0=k0, arocm=aroc, MLS=MLS, TSM=g["TSM"].iloc[0],
                         mass=g["mass"].iloc[0], amin=g["age"].min(), amax=g["age"].max(),
                         rho_dir=stats.spearmanr(g["age"], y)[0]))
    return pd.DataFrame(rows)


def paired(st, which="k0", pos_filter=False, label=""):
    st = st.dropna(subset=[which])
    if pos_filter:
        st = st[st[which] > 0]
    sp = st.groupby(["organism", "cls"])[which].median().unstack().dropna()
    if len(sp) == 0:
        return None
    sp["ratio"] = sp["PM"] / sp["Mit"]
    sp["diff"] = sp["PM"] - sp["Mit"]
    w = stats.wilcoxon(sp["PM"], sp["Mit"], alternative="two-sided") if len(sp) >= 3 else None
    return dict(label=label, which=which, pos_filter=pos_filter, n_species=len(sp),
                n_lower=int((sp["PM"] < sp["Mit"]).sum()), median_ratio=float(sp["ratio"].median()),
                median_Mit=float(sp["Mit"].median()), median_PM=float(sp["PM"].median()),
                wilcoxon_p=float(w.pvalue) if w else None, species=sp.round(5).reset_index().to_dict("records"))


H1 = []
for mitname, mit in [("orig_lists", MIT), ("strict_no_liver_fibro", MIT_STRICT)]:
    st = strata_table(mit)
    st.to_csv(RES / f"strata_{mitname}.tsv", sep="\t", index=False, float_format="%.6g")
    for which in ["k0", "arocm"]:
        for pf in [True, False]:
            r = paired(st, which, pf, mitname)
            if r:
                H1.append(r)
                log("H1", mitname, which, "posfilter", pf, {k: v for k, v in r.items() if k != "species"})


def matched_window(mit):
    """Each species restricted to the age range covered by both its mitotic and its post-mitotic samples."""
    m = meta[meta["use"]].copy()
    m["cls"] = [cls(t, mit) for t in m["tissue"]]
    m = m[m["cls"].notna()]
    rows = []
    for s, g in m.groupby("organism"):
        if set(g["cls"]) != {"Mit", "PM"}:
            continue
        lo = max(g[g.cls == "Mit"]["age"].min(), g[g.cls == "PM"]["age"].min())
        hi = min(g[g.cls == "Mit"]["age"].max(), g[g.cls == "PM"]["age"].max())
        gg = g[(g["age"] >= lo) & (g["age"] <= hi)]
        for t, h in gg.groupby("tissue"):
            if len(h) < 12 or not np.isfinite(h["MLS"].iloc[0]) or (h["age"].max() - h["age"].min()) < 0.1 * h["MLS"].iloc[0]:
                continue
            x = np.log(h["age"].values + h["gest"].values)
            rows.append(dict(organism=s, tissue=t, cls=h["cls"].iloc[0], n=len(h),
                             k0=np.polyfit(x, h["meanP"].values, 1)[0]))
    return pd.DataFrame(rows)


mw = matched_window(MIT)
for pf in [True, False]:
    r = paired(mw, "k0", pf, "orig_lists_agewindow_matched")
    if r:
        H1.append(r)
        log("H1 matched window posfilter", pf, {k: v for k, v in r.items() if k != "species"})
json.dump(H1, open(RES / "H1_paired.json", "w"), indent=1, default=float)


def mval(x):
    x = np.clip(x, 0.001, 0.999)
    return np.log2(x / (1 - x))


rows = []
m = meta[meta["use"]]
for (s, t), g in m.groupby(["organism", "tissue"]):
    c = cls(t, MIT)
    if c is None:
        continue
    g = g[g["age"] >= g["TSM"]]
    if len(g) < 30 or not np.isfinite(g["MLS"].iloc[0]) or (g["age"].max() - g["age"].min()) < 0.25 * g["MLS"].iloc[0]:
        continue
    idx = g.index.values
    age = g["age"].values.astype(float)
    chips = g["chip"].values
    vc = pd.Series(chips).value_counts()
    keep = vc[vc >= 3].index.tolist()
    X = np.column_stack([np.ones(len(g)), age, age ** 2] + [(chips == ch).astype(float) for ch in keep[1:]])
    rec = dict(organism=s, tissue=t, cls=c, n=len(g), n_chip_dummies=len(keep[1:]), amin=age.min(), amax=age.max(),
               MLS=g["MLS"].iloc[0], rho_dir=stats.spearmanr(age, g["meanP"].values)[0])
    for setname, mask in [("PRC2", PRC2), ("NON", NON)]:
        mm = mask.copy()
        if s in unm:
            mm &= ~unm[s]
        for scale in ["M", "beta"]:
            Y = B[mm][:, idx].T.astype(float)
            if scale == "M":
                Y = mval(Y)
            R = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
            rec[f"rho_disp_{setname}_{scale}"] = stats.spearmanr(age, np.abs(R).mean(1))[0]
            # sensitivity: residuals studentized by leverage, r / sqrt(1 - h), so that samples at the ends of the age
            # range or on small chips are not shrunk toward the fit
            h = np.einsum("ij,ji->i", X, np.linalg.pinv(X))
            Rs = R / np.sqrt(np.clip(1 - h, 1e-6, None))[:, None]
            rec[f"rho_disp_{setname}_{scale}_stud"] = stats.spearmanr(age, np.abs(Rs).mean(1))[0]
            X0 = X[:, :3]
            R0 = Y - X0 @ np.linalg.lstsq(X0, Y, rcond=None)[0]
            rec[f"rho_disp_{setname}_{scale}_nochip"] = stats.spearmanr(age, np.abs(R0).mean(1))[0]
    rows.append(rec)
D = pd.DataFrame(rows)
D.to_csv(RES / "dispersion_cohorts.tsv", sep="\t", index=False, float_format="%.6g")
log("cohorts", len(D), D["cls"].value_counts().to_dict(), "species", D["organism"].nunique())
H2 = {}
for col in [c for c in D.columns if c.startswith("rho_disp") or c == "rho_dir"]:
    a_, b_ = D[D.cls == "Mit"][col].dropna(), D[D.cls == "PM"][col].dropna()
    H2[col] = dict(mit_med=float(a_.median()), mit_n=len(a_), mit_p0=float(stats.wilcoxon(a_).pvalue),
                   pm_med=float(b_.median()), pm_n=len(b_),
                   pm_p0=float(stats.wilcoxon(b_).pvalue) if len(b_) >= 5 else None,
                   mw_p=float(stats.mannwhitneyu(a_, b_, alternative="two-sided").pvalue))
    log("H2", col, H2[col])
for scale in ["M", "beta"]:
    a_ = D[D.cls == "Mit"]
    H2[f"paired_PRC2_minus_NON_mit_{scale}"] = dict(
        med=float((a_[f"rho_disp_PRC2_{scale}"] - a_[f"rho_disp_NON_{scale}"]).median()),
        p=float(stats.wilcoxon(a_[f"rho_disp_PRC2_{scale}"], a_[f"rho_disp_NON_{scale}"]).pvalue))
pmD, mitD = D[D.cls == "PM"], D[D.cls == "Mit"]
lo, hi = pmD["rho_dir"].quantile(0.1), pmD["rho_dir"].quantile(0.9)
mm_ = mitD[(mitD.rho_dir >= lo) & (mitD.rho_dir <= hi) & (mitD.n <= pmD.n.max())]
H2["matched_check"] = dict(rho_dir_range=[float(lo), float(hi)], mit_matched_n=len(mm_),
                           mit_matched_med=float(mm_["rho_disp_PRC2_M"].median()) if len(mm_) else None,
                           mw_p=float(stats.mannwhitneyu(mm_["rho_disp_PRC2_M"], pmD["rho_disp_PRC2_M"]).pvalue)
                           if len(mm_) >= 3 else None, mit_tissues=mm_["tissue"].value_counts().to_dict())
log("matched check", H2["matched_check"])
H2["by_tissue"] = D.groupby("tissue")[["rho_dir", "rho_disp_PRC2_M", "rho_disp_NON_M"]].median().round(3).to_dict("index")
H2["n_by_tissue"] = D["tissue"].value_counts().to_dict()
a_ = D[(D.cls == "Mit") & (D.tissue != "Blood")]["rho_disp_PRC2_M"]
H2["mit_noblood"] = dict(n=len(a_), med=float(a_.median()), p0=float(stats.wilcoxon(a_).pvalue),
                         mw_p=float(stats.mannwhitneyu(a_, pmD["rho_disp_PRC2_M"]).pvalue))
H2["pm_species"] = sorted(pmD.organism.unique().tolist())
json.dump(H2, open(RES / "H2_dispersion.json", "w"), indent=1, default=float)
log("DONE")
