"""Developmental change in cortical cell types against adult cortical aging change.

Steps
 1. GTEx v8 cortex aging t per gene, separately for frontal cortex (BA9) and "Brain - Cortex": OLS of log2(TPM + 1)
    on age-bracket midpoint, sex, Hardy death type, RIN, and ischemic time; t_AVG is the mean of the two t values.
 2. Developing-cortex single-nucleus data (CELLxGENE 1a38e762, 709,372 nuclei): marker-score calls of excitatory (Ex)
    and inhibitory (In) neurons among "neural cell" nuclei and of Ex layer groups (L2/3, L4, L5/6); astrocytes,
    oligodendrocytes, and microglia from the published labels. Donor x class pseudobulk (raw counts), log2 CPM.
 3. Age bins: prenatal (Pre), infant (< 3 years), child (3-12), teen (13-20), adult. For each class, the contrast
    between bin means (e.g. Pre -> Inf, Child -> Teen) is Spearman-correlated across genes with the GTEx aging t, raw
    and after removing spline fits on log10 gene span, mean developmental expression, and mean BA9 expression.
 4. Child -> Teen robustness: leave-one-donor-out range, child/teen label permutation (and, for all cohorts, one
    stratified by cohort and chemistry), and a donor bootstrap of the L2/3 minus L5/6 difference.
Writes aggregate tables to results/; large intermediates and donor-level metadata stay in DATA/cortex-aging-windows/work.
"""
import gzip
import itertools
import json
import os
import re
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.preprocessing import SplineTransformer

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

RAW = DATA / "cortex-aging-windows" / "raw"
WORK = DATA / "cortex-aging-windows" / "work"
RES = HERE / "results"
WORK.mkdir(parents=True, exist_ok=True)
RES.mkdir(exist_ok=True)
GT = RAW / "gtex"
H5 = RAW / "cortex_development_50671879.h5ad"
GTF = RAW / "gencode.v46.annotation.gtf.gz"
rng = np.random.default_rng(179)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ---------------- 1. GTEx aging statistic
gtex_cache = WORK / "gtex_cortex_age_t.tsv"
gtex_info = {}
if not gtex_cache.exists():
    sa = pd.read_csv(GT / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
    sp = pd.read_csv(GT / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
    tis = {"BA9": "Brain - Frontal Cortex (BA9)", "CTX": "Brain - Cortex"}
    sa = sa[sa.SMTSD.isin(tis.values())].copy()
    sa["SUBJID"] = sa.SAMPID.str.split("-").str[:2].str.join("-")
    sa = sa.merge(sp, on="SUBJID", how="left")
    sa["age_mid"] = sa.AGE.str.split("-").apply(lambda x: (int(x[0]) + int(x[1])) / 2)
    tpm_path = GT / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
    with gzip.open(tpm_path, "rt") as fh:
        fh.readline()
        fh.readline()
        header = fh.readline().rstrip("\n").split("\t")
    keep = [c for c in header if c in set(sa.SAMPID)]
    log("GTEx cortex samples in matrix:", len(keep))
    tpm = pd.read_csv(tpm_path, sep="\t", skiprows=2, usecols=["Name", "Description"] + keep, index_col=0)
    desc = tpm.pop("Description")
    res = {}
    for k, t in tis.items():
        s = sa[(sa.SMTSD == t) & sa.SAMPID.isin(keep)].dropna(subset=["age_mid", "SEX", "SMRIN", "SMTSISCH"]).copy()
        s["DTHHRDY"] = s.DTHHRDY.fillna(-1).astype(int)
        Y = np.log2(tpm[s.SAMPID.values].values + 1.0)
        X = pd.get_dummies(pd.DataFrame({"age": s.age_mid.values, "sex": (s.SEX.values == 2).astype(float),
                                         "rin": s.SMRIN.values, "isch": s.SMTSISCH.values,
                                         "dth": s.DTHHRDY.astype(str).values}), columns=["dth"], drop_first=True).astype(float)
        X.insert(0, "const", 1.0)
        Xm = X.values
        n, p = Xm.shape
        XtXi = np.linalg.pinv(Xm.T @ Xm)
        B = XtXi @ Xm.T @ Y.T
        R = Y.T - Xm @ B
        s2 = (R ** 2).sum(0) / (n - p)
        se = np.sqrt(s2 * XtXi[1, 1])
        res[f"t_{k}"] = B[1] / np.where(se > 0, se, np.nan)
        res[f"mean_{k}"] = Y.mean(1)
        res[f"median_tpm_{k}"] = np.median(tpm[s.SAMPID.values].values, axis=1)
        gtex_info[f"n_{k}"] = int(n)
        gtex_info[f"age_brackets_{k}"] = s.AGE.value_counts().sort_index().astype(int).to_dict()
        log(f"GTEx {k}: n samples={n}", gtex_info[f"age_brackets_{k}"])
    G = pd.DataFrame(res, index=tpm.index)
    G["symbol"] = desc.values
    G["ensg"] = G.index.str.split(".").str[0]
    G.to_csv(gtex_cache, sep="\t")
    json.dump(gtex_info, open(WORK / "gtex_info.json", "w"), indent=1)
gtex_info = json.load(open(WORK / "gtex_info.json"))
G = pd.read_csv(gtex_cache, sep="\t", index_col=0)
G = G.drop_duplicates("ensg").set_index("ensg")
G["t_AVG"] = (G["t_BA9"] + G["t_CTX"]) / 2
both = (G.median_tpm_BA9 >= 1) & (G.median_tpm_CTX >= 1)
gtex_info["rho_ba9_ctx"] = float(stats.spearmanr(G.loc[both, "t_BA9"], G.loc[both, "t_CTX"]).statistic)
gtex_info["n_genes_expressed_both"] = int(both.sum())
log("GTEx BA9 vs CTX age-t Spearman:", round(gtex_info["rho_ba9_ctx"], 3))

# gene span from the GTF
span_cache = WORK / "gene_span.tsv"
if not span_cache.exists():
    rows = []
    with gzip.open(GTF, "rt") as fh:
        for L in fh:
            if L.startswith("#"):
                continue
            p = L.split("\t", 9)
            if p[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]
            rows.append((gid, int(p[4]) - int(p[3]) + 1))
    pd.DataFrame(rows, columns=["ensg", "span"]).drop_duplicates("ensg").to_csv(span_cache, sep="\t", index=False)
SPAN = pd.read_csv(span_cache, sep="\t").set_index("ensg")["span"]

# ---------------- 2. pseudobulk from the developing-cortex data
pb_cache = WORK / "pseudobulk.npz"
if not pb_cache.exists():
    a = ad.read_h5ad(H5, backed="r")
    obs = a.obs[["donor_id", "dataset", "assay", "development_stage", "cell_type"]].copy()
    var_ensg = a.var.index.astype(str).str.split(".").str[0].values
    sym = a.var["feature_name"].astype(str).values
    X = a.raw.X
    sj = {g: j for j, g in enumerate(sym)}
    MK = {"EX": ["SATB2", "NEUROD6", "SLC17A7", "TBR1", "NEUROD2"],
          "IN": ["GAD1", "GAD2", "DLX6-AS1", "DLX1", "DLX5"],
          "L23": ["CUX2", "LAMP5", "LINC00507", "COL5A2"],
          "L4": ["RORB", "WHRN", "IL1RAPL2"],
          "L56": ["FEZF2", "BCL11B", "TLE4", "SEMA3E", "HTR2C"]}
    MKj = {k: [sj[g] for g in v if g in sj] for k, v in MK.items()}
    log("marker genes found", {k: len(v) for k, v in MKj.items()})
    n = X.shape[0]
    CH = 60000
    scores = {k: np.zeros(n, np.float32) for k in MKj}
    for st in range(0, n, CH):
        en = min(st + CH, n)
        Xc = X[st:en]
        Xc = Xc.tocsr() if sparse.issparse(Xc) else sparse.csr_matrix(Xc)
        lib = np.asarray(Xc.sum(1)).ravel()
        for k, js in MKj.items():
            sub = Xc[:, js].toarray() / np.maximum(lib, 1)[:, None] * 1e4
            scores[k][st:en] = np.log1p(sub).mean(1)
    ct = obs["cell_type"].astype(str).values
    neural = ct == "neural cell"
    ex = neural & (scores["EX"] - scores["IN"] > 0.3) & (scores["EX"] > 0.3)
    inn = neural & (scores["IN"] - scores["EX"] > 0.3) & (scores["IN"] > 0.3)
    lay = np.vstack([scores["L23"], scores["L4"], scores["L56"]])
    o = np.sort(lay, axis=0)
    margin = o[-1] - o[-2]
    lab = np.array(["L23", "L4", "L56"])[lay.argmax(0)]
    cls = np.full(n, "", dtype=object)
    cls[ex] = "Ex"
    cls[inn] = "In"
    for c, nm in [("astrocyte", "Astro"), ("oligodendrocyte", "Oligo"), ("microglial cell", "Micro")]:
        cls[ct == c] = nm
    layer = np.full(n, "", dtype=object)
    sel = ex & (margin > 0.2) & (lay.max(0) > 0.2)
    layer[sel] = "Ex_" + lab[sel]
    counts = {"class": pd.Series(cls).value_counts().to_dict(), "layer": pd.Series(layer).value_counts().to_dict(),
              "n_nuclei": int(n), "n_genes": int(X.shape[1])}
    json.dump({k: ({kk: int(vv) for kk, vv in v.items()} if isinstance(v, dict) else v) for k, v in counts.items()},
              open(WORK / "call_counts.json", "w"), indent=1)
    log("class counts", counts["class"])
    log("layer counts", counts["layer"])
    donors = obs["donor_id"].astype(str).values
    keys = {}
    gid1 = np.full(n, -1)
    gid2 = np.full(n, -1)
    for i in range(n):
        if cls[i]:
            k = (donors[i], cls[i])
            if k not in keys:
                keys[k] = len(keys)
            gid1[i] = keys[k]
        if layer[i]:
            k = (donors[i], layer[i])
            if k not in keys:
                keys[k] = len(keys)
            gid2[i] = keys[k]
    K = len(keys)
    pb = np.zeros((K, X.shape[1]), np.float64)
    ncell = np.zeros(K, int)
    for st in range(0, n, CH):
        en = min(st + CH, n)
        Xc = X[st:en]
        Xc = Xc.tocsr() if sparse.issparse(Xc) else sparse.csr_matrix(Xc)
        for ga in (gid1[st:en], gid2[st:en]):
            m = ga >= 0
            if not m.any():
                continue
            Gm = sparse.csr_matrix((np.ones(m.sum()), (ga[m], np.arange(m.sum()))), shape=(K, m.sum()))
            pb += (Gm @ Xc[m]).toarray()
            np.add.at(ncell, ga[m], 1)
    dmeta = obs.groupby("donor_id", observed=True).agg(dataset=("dataset", "first"), assay=("assay", "first"),
                                                       stage=("development_stage", "first"))
    kk = sorted(keys, key=keys.get)
    np.savez_compressed(pb_cache, pb=pb, ncell=ncell, donor=np.array([k[0] for k in kk]),
                        cls=np.array([k[1] for k in kk]), ensg=var_ensg, sym=sym)
    dmeta.to_csv(WORK / "donor_meta.tsv", sep="\t")
    a.file.close()
Z = np.load(pb_cache, allow_pickle=True)
pb, ncell, donor, cls, ensg, sym = Z["pb"], Z["ncell"], Z["donor"], Z["cls"], Z["ensg"], Z["sym"]
dmeta = pd.read_csv(WORK / "donor_meta.tsv", sep="\t", index_col=0)
dmeta.index = dmeta.index.astype(str)


def age_years(s):
    s = str(s).lower()
    if "lmp month" in s:
        return -1.0
    if "newborn" in s:
        return 0.0
    if "under-1-year" in s:
        return 0.5
    m = re.search(r"(\d+)-month", s)
    if m:
        return int(m.group(1)) / 12
    m = re.search(r"(\d+)-year", s)
    if m:
        return float(m.group(1))
    return np.nan


def bin_of(a):
    if a < 0:
        return "Pre"
    if a < 3:
        return "Inf"
    if a <= 12:
        return "Child"
    if a <= 20:
        return "Teen"
    return "Adult"


dmeta["age"] = dmeta["stage"].map(age_years)
dmeta["bin"] = dmeta["age"].map(bin_of)
if dmeta.age.isna().any():
    raise SystemExit(f"unparsed development stages: {sorted(dmeta.stage[dmeta.age.isna()].unique())}")

mt = np.array([s.startswith("MT-") or s in ("MALAT1", "NEAT1") for s in sym])
lcpm = np.log2(pb / np.maximum(pb[:, ~mt].sum(1, keepdims=True), 1) * 1e6 + 1)
PB = pd.DataFrame({"donor": donor.astype(str), "cls": cls.astype(str), "ncell": ncell})
PB = PB.join(dmeta[["dataset", "assay", "age", "bin"]], on="donor")
MINC = 20
PB = PB[PB.ncell >= MINC]
log("pseudobulks kept (>=20 nuclei):", len(PB))
cnt = PB.groupby(["dataset", "assay", "cls", "bin"]).size().unstack("bin").fillna(0).astype(int)
cnt.to_csv(RES / "pseudobulk_counts.tsv", sep="\t")
# donors per dataset/assay/bin (any class), aggregate only
PB.drop_duplicates("donor").groupby(["dataset", "assay", "bin"]).size().unstack("bin").fillna(0).astype(int) \
    .to_csv(RES / "donor_counts.tsv", sep="\t")

# ---------------- 3. correlations
gtex_cols = ["t_BA9", "t_CTX", "t_AVG"]
G_ok = G[both]


def spline_resid(y, C):
    st = SplineTransformer(n_knots=5, degree=3, include_bias=False)
    Xs = np.column_stack([np.ones(len(y))] + [st.fit_transform(C[:, [j]]) for j in range(C.shape[1])])
    b = np.linalg.lstsq(Xs, y, rcond=None)[0]
    return y - Xs @ b


def contrast(sub, b1, b2):
    i1 = sub.index[sub.bin == b1]
    i2 = sub.index[sub.bin == b2]
    if len(i1) < 2 or len(i2) < 2:
        return None
    m1 = lcpm[i1].mean(0)
    m2 = lcpm[i2].mean(0)
    return m2 - m1, 0.5 * (m1 + m2), len(i1), len(i2)


def corr_all(dv, me, ref):
    df = pd.DataFrame({"dv": dv, "me": me}, index=ensg)
    df = df[~df.index.duplicated()]
    df = df[df.me >= 1.0].join(G_ok[[ref, "mean_BA9"]], how="inner").join(SPAN, how="inner").dropna()
    r_raw = stats.spearmanr(df.dv, df[ref]).statistic
    C = np.column_stack([np.log10(df.span.values), df.me.values, df.mean_BA9.values])
    rx = spline_resid(stats.rankdata(df.dv.values).astype(float), C)
    ry = spline_resid(stats.rankdata(df[ref].values).astype(float), C)
    r_part = stats.pearsonr(rx, ry).statistic
    return r_raw, r_part, len(df)


SUBS = {"ALL": PB[PB.assay != "10x multiome"],
        "Herring_v3": PB[(PB.dataset == "Herring") & (PB.assay == "10x 3' v3")],
        "Velmeshev_v2": PB[(PB.dataset == "Velmeshev") & (PB.assay == "10x 3' v2")]}
rows = []
for sname, S in SUBS.items():
    for c in ["Ex", "Ex_L23", "Ex_L4", "Ex_L56", "In", "Astro", "Oligo", "Micro"]:
        sub = S[S.cls == c]
        for b1, b2 in [("Pre", "Inf"), ("Child", "Teen"), ("Inf", "Teen"), ("Inf", "Child")]:
            r = contrast(sub, b1, b2)
            if r is None:
                continue
            dv, me, n1, n2 = r
            for ref in gtex_cols:
                rr, rp, ng = corr_all(dv, me, ref)
                rows.append(dict(subset=sname, cls=c, window=f"{b1}->{b2}", n1=n1, n2=n2, ref=ref, rho_raw=rr,
                                 rho_partial=rp, n_genes=ng))
CORR = pd.DataFrame(rows)
CORR.to_csv(RES / "correlations.tsv", sep="\t", index=False)
log("correlations:", len(CORR))

# per-gene excitatory-neuron contrasts (all cohorts) with the aging t, for the figure
gcols = {}
for b1, b2 in [("Pre", "Inf"), ("Child", "Teen")]:
    dv, me, _, _ = contrast(SUBS["ALL"][SUBS["ALL"].cls == "Ex"], b1, b2)
    df = pd.DataFrame({"dv": dv, "me": me}, index=ensg)
    df = df[~df.index.duplicated()]
    gcols[f"{b1}_{b2}"] = df[df.me >= 1.0].dv
GC = pd.DataFrame(gcols).join(G_ok[["t_AVG"]], how="inner").join(SPAN, how="inner").dropna()
GC.index.name = "ensg"
GC.to_csv(RES / "ex_gene_contrasts.tsv", sep="\t", float_format="%.5g")

# ---------------- 4. Child -> Teen robustness
rob = []
for sname in ["ALL", "Herring_v3", "Velmeshev_v2"]:
    S = SUBS[sname]
    for c in ["Ex", "Ex_L23", "Ex_L56"]:
        sub = S[(S.cls == c) & S.bin.isin(["Child", "Teen"])]
        base = contrast(sub, "Child", "Teen")
        if base is None:
            continue
        r0 = corr_all(base[0], base[1], "t_AVG")[1]
        lodo = []
        for d in sub.donor.unique():
            r = contrast(sub[sub.donor != d], "Child", "Teen")
            if r is None:
                continue
            lodo.append(corr_all(r[0], r[1], "t_AVG")[1])
        idx = sub.index.values
        nT = int((sub.bin == "Teen").sum())
        nn = len(idx)
        combs = list(itertools.combinations(range(nn), nT))
        if len(combs) > 1000:
            combs = [tuple(rng.choice(nn, nT, replace=False)) for _ in range(1000)]
        null = []
        for cb in combs:
            mT = np.zeros(nn, bool)
            mT[list(cb)] = True
            m2 = lcpm[idx[mT]].mean(0)
            m1 = lcpm[idx[~mT]].mean(0)
            null.append(corr_all(m2 - m1, 0.5 * (m1 + m2), "t_AVG")[1])
        null = np.array(null)
        rob.append(dict(subset=sname, cls=c, n_child=nn - nT, n_teen=nT, rho_partial_tAVG=r0, lodo_min=min(lodo),
                        lodo_max=max(lodo), lodo_all_same_sign=all(np.sign(lodo) == np.sign(r0)), n_perm=len(null),
                        perm_p_ge=(np.sum(null >= r0) + 1) / (len(null) + 1), perm_null_mean=null.mean(),
                        perm_null_sd=null.std(), perm_null_p95=np.quantile(null, 0.95)))
        log("robustness", sname, c, round(r0, 4), round(rob[-1]["perm_p_ge"], 4))
pd.DataFrame(rob).to_csv(RES / "robustness.tsv", sep="\t", index=False)

bs = []
for sname in ["ALL", "Herring_v3", "Velmeshev_v2"]:
    S = SUBS[sname]
    A = S[(S.cls == "Ex_L23") & S.bin.isin(["Child", "Teen"])]
    B = S[(S.cls == "Ex_L56") & S.bin.isin(["Child", "Teen"])]
    dons = {b: sorted(set(A.donor[A.bin == b]) & set(B.donor[B.bin == b])) for b in ["Child", "Teen"]}
    if min(len(dons["Child"]), len(dons["Teen"])) < 2:
        continue
    diffs = []
    for it in range(200):
        pick = {b: rng.choice(dons[b], len(dons[b]), replace=True) for b in dons}
        if any(len(set(v)) < 2 for v in pick.values()):
            continue
        vals = []
        for T in (A, B):
            i1 = np.concatenate([T.index[T.donor == d].values for d in pick["Child"]])
            i2 = np.concatenate([T.index[T.donor == d].values for d in pick["Teen"]])
            m1 = lcpm[i1].mean(0)
            m2 = lcpm[i2].mean(0)
            vals.append(corr_all(m2 - m1, 0.5 * (m1 + m2), "t_AVG")[1])
        diffs.append(vals[0] - vals[1])
    diffs = np.array(diffs)
    bs.append(dict(subset=sname, n_child_shared=len(dons["Child"]), n_teen_shared=len(dons["Teen"]), n_boot=len(diffs),
                   diff_mean=diffs.mean(), ci_lo=np.quantile(diffs, 0.025), ci_hi=np.quantile(diffs, 0.975),
                   frac_gt0=(diffs > 0).mean()))
pd.DataFrame(bs).to_csv(RES / "l23_l56_bootstrap.tsv", sep="\t", index=False)

# all-cohort Child -> Teen permutation stratified by cohort and chemistry: the teen label is shuffled only among the
# donors of the same dataset and assay, keeping each stratum's teen count (own generator, so the draws above are
# unchanged)
rng_s = np.random.default_rng(1791)
strat = []
for c in ["Ex", "Ex_L23", "Ex_L56"]:
    sub = SUBS["ALL"][(SUBS["ALL"].cls == c) & SUBS["ALL"].bin.isin(["Child", "Teen"])]
    base = contrast(sub, "Child", "Teen")
    r0 = corr_all(base[0], base[1], "t_AVG")[1]
    idx = sub.index.values
    teen = (sub.bin == "Teen").to_numpy()
    groups = [np.flatnonzero(((sub.dataset == ds) & (sub.assay == asy)).to_numpy())
              for ds, asy in sub[["dataset", "assay"]].drop_duplicates().itertuples(index=False)]
    null = []
    for _ in range(1000):
        mT = np.zeros(len(idx), bool)
        for g in groups:
            mT[rng_s.choice(g, int(teen[g].sum()), replace=False)] = True
        m2 = lcpm[idx[mT]].mean(0)
        m1 = lcpm[idx[~mT]].mean(0)
        null.append(corr_all(m2 - m1, 0.5 * (m1 + m2), "t_AVG")[1])
    null = np.array(null)
    strat.append(dict(subset="ALL", cls=c, n_strata=len(groups), n_child=int((~teen).sum()), n_teen=int(teen.sum()),
                      rho_partial_tAVG=r0, n_perm=len(null), perm_p_ge=(np.sum(null >= r0) + 1) / (len(null) + 1),
                      perm_null_mean=null.mean(), perm_null_sd=null.std()))
    log("stratified permutation", c, round(r0, 4), round(strat[-1]["perm_p_ge"], 4))
pd.DataFrame(strat).to_csv(RES / "robustness_stratified.tsv", sep="\t", index=False)

info = dict(gtex_info)
info.update(json.load(open(WORK / "call_counts.json")))
info["n_pseudobulks"] = int(len(PB))
info["n_donors"] = int(dmeta.shape[0])
json.dump(info, open(RES / "stats.json", "w"), indent=1)
log("DONE")
