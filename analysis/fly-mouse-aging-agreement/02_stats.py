"""Agreement of brain age effects between datasets within and across species.

Each dataset gets the same per-sample pseudobulk model (samples with at least 20 cells of the class; genes with
CPM >= 1 in at least half of the samples; ordinary least squares on log2(CPM + 1); BH FDR):
  fly   AFCA head (30, 50, 70 days)       ~ age + sex; sensitivity ~ age + sex + sequencing run
        Davie whole brain (6 to 50 days)  ~ age + genotype (one sample per library; each library holds both sexes)
  mouse Ximerakis (8 young, 8 old)        ~ old
        Tabula Muris Senis Smart-seq2     ~ old (18 or 20 vs 3 months) [+ sex]
        Allen aging data, mature oligodendrocytes ~ aged + sex
  human PsychAD-A and PsychAD-B, each     ~ age + sex; four discovery cohorts pooled ~ age + sex + cohort;
        held-out datasets ~ age [+ sex], combined by Stouffer's method weighted by sqrt(donors)
Agreement between two datasets: Spearman correlation of the age t statistics over shared genes (fly-mouse genes
matched as one-to-one orthologs through human), and, for genes with FDR < 0.1 in both, the number with the same sign
(two-sided binomial test against one half).
Outputs: results/agreement.tsv, results/pairs_*.tsv.gz (gene-level t for the plotted pairs), results/stats.json"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import D, DISC, HELDOUT, RES, TMS, bh, load_pb, logcpm, ols_t

RES.mkdir(exist_ok=True)
out, rows = {}, []


def fit(C, ncell, cov, design, target):
    """Model one dataset; returns gene, t, p, fdr, mean log2 CPM and the number of samples."""
    keep = ncell >= 20
    cov = cov[keep].reset_index(drop=True)
    gk, Y = logcpm(C[keep].astype(float))
    X = pd.get_dummies(cov[design], drop_first=True, dtype=float)
    X.insert(0, "icpt", 1.0)
    X = X.loc[:, X.std(axis=0).gt(0) | (X.columns == "icpt")]
    _, _, t, p, _ = ols_t(Y, X.values, list(X.columns).index(target))
    return pd.DataFrame({"gene": np.asarray(GENES)[gk], "t": t, "p": p, "fdr": bh(p), "mean": Y.mean(0),
                         "n": int(keep.sum())})


def comp(name, group, a, b, save=None):
    d = a.merge(b, on="gene", suffixes=("_a", "_b"))
    both = d[(d.fdr_a < 0.1) & (d.fdr_b < 0.1)]
    ss = int((np.sign(both.t_a) == np.sign(both.t_b)).sum())
    r = {"comparison": name, "group": group, "n_genes": int(len(d)),
         "rho": float(stats.spearmanr(d.t_a, d.t_b).statistic), "both_fdr10": int(len(both)), "same_sign": ss,
         "binom_p": float(stats.binomtest(ss, len(both), 0.5).pvalue) if len(both) else float("nan")}
    rows.append(r)
    print(r, flush=True)
    if save:
        d[["gene", "t_a", "t_b"]].to_csv(RES / f"pairs_{save}.tsv.gz", sep="\t", index=False,
                                         compression={"method": "gzip", "mtime": 0})
    return d


def load_npz(f):
    z = np.load(f, allow_pickle=True)
    return z, {k: (z[f"k{i}_samples"], z[f"k{i}_pb"], z[f"k{i}_ncell"]) for i, k in enumerate(z["keys"])}


# fly: AFCA head
def afca_runs():
    """Sequencing run of each AFCA head sample group, (sex, age in days) -> "R<n>", parsed from the "batch:"
    characteristic of the GSE218661 series matrix (head samples only; one run per sex and age)."""
    import csv
    import gzip
    ch = {}
    with gzip.open(D / "geo/GSE218661_series_matrix.txt.gz", "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_characteristics_ch1"):
                v = next(csv.reader([line.rstrip("\n")], delimiter="\t"))[1:]
                ch[v[0].split(":")[0].strip()] = [x.split(":", 1)[1].strip() for x in v]
    runs = {}
    for sex, tissue, age, batch in zip(ch["Sex"], ch["tissue"], ch["age"], ch["batch"]):
        if tissue != "head":
            continue
        key, run = (sex.lower(), age.rstrip("d")), "R" + batch.split("RUN")[-1]
        if runs.setdefault(key, run) != run:
            raise ValueError(f"AFCA head samples of {key} span several runs")
    if len(runs) != 6:
        raise ValueError(f"expected 6 AFCA head sex x age groups in the series matrix, found {sorted(runs)}")
    return runs


RUN = afca_runs()
out["afca_runs"] = {f"{k[0]} {k[1]} d": v for k, v in sorted(RUN.items())}
z, d = load_npz(D / "fly/pb_afca_head.npz")
GENES = z["genes"]
AF = {}
for k, (s, pb, nc) in d.items():
    cov = pd.DataFrame([x.split("_") for x in s], columns=["dataset", "sex", "age", "rep"])
    m = (cov.dataset == "AFCA").values
    cov = cov[m].reset_index(drop=True)
    cov["age"] = cov.age.astype(float)
    cov["run"] = [RUN[(a, str(int(b)))] for a, b in zip(cov.sex, cov.age)]
    ct = k.split("|")[-1]
    AF[ct] = fit(pb[m], nc[m], cov, ["age", "sex"], "age")
    AF[ct + " run"] = fit(pb[m], nc[m], cov, ["age", "sex", "run"], "age")
    out[f"afca_samples_{ct}"] = int(AF[ct].n.iloc[0])

# fly: Davie
z, d = load_npz(D / "fly/pb_davie.npz")
GENES = z["genes_sym"]
DV = {}
for k, (s, pb, nc) in d.items():
    cov = pd.DataFrame([x.split("_") for x in s], columns=["age", "genotype", "rep", "sex"])
    cov["age"] = cov.age.astype(float)
    m = ((cov.age >= 6) & cov.sex.isin(["male", "female"])).values
    # Every Davie 10x library holds cells of both sexes (sex is a per-cell label), so the male and female sums of a
    # library are not independent samples: sum them into one sample per library and model age + genotype.
    cov, pb, nc = cov[m].reset_index(drop=True), pb[m], nc[m]
    lib = (cov.age.astype(int).astype(str) + "_" + cov.genotype + "_" + cov.rep).values
    libs = pd.unique(lib)
    pbl = np.vstack([pb[lib == u].sum(0) for u in libs])
    ncl = np.array([nc[lib == u].sum() for u in libs])
    covl = pd.DataFrame({"age": [float(u.split("_")[0]) for u in libs], "genotype": [u.split("_")[1] for u in libs]})
    DV[k] = fit(pbl, ncl, covl, ["age", "genotype"], "age")
    out[f"davie_libraries_{k}"] = int(DV[k].n.iloc[0])
    out[f"davie_fdr10_{k}"] = int((DV[k].fdr < 0.1).sum())

# mouse: Ximerakis
xpb = pd.read_parquet(D / "xim/pb_counts.parquet")
xmeta = pd.read_csv(D / "xim/pb_meta.tsv", sep="\t")
dx = xmeta[xmeta.ct == "OLG"]
GENES = xpb.index.values
XO = fit(xpb[dx.key.values].values.T, dx.n_cells.values, pd.DataFrame({"old": (dx.age == "old").astype(float).values}),
         ["old"], "old")
out["xim_mice"] = int(XO.n.iloc[0])

# mouse: Tabula Muris Senis
mv = pd.read_csv(D / "ref/mouse_var.tsv", sep="\t")
mid2sym = dict(zip(mv.feature_id, mv.feature_name))
g, Ct, mt = load_pb(D / "pb_heldout", TMS)
ii = np.where((mt.ct == "OLG") & mt.age.isin([3.0, 18.0, 20.0]))[0]
mt = mt.iloc[ii].reset_index(drop=True)
cov = pd.DataFrame({"old": (mt.age >= 18).astype(float), "male": (mt.sex == "male").astype(float)})
sx = mt[mt.n_cells >= 20].sex.value_counts()
des = ["old", "male"] if set(sx.index) >= {"male", "female"} and sx.min() >= 2 else ["old"]
GENES = np.array([mid2sym.get(x, x) for x in g])
TM = fit(Ct[ii], mt.n_cells.values, cov, des, "old").groupby("gene", as_index=False).first()
out["tms_mice"] = int(TM.n.iloc[0])
k20 = mt.n_cells >= 20
out["tms_young"], out["tms_old"] = int((k20 & (mt.age < 18)).sum()), int((k20 & (mt.age >= 18)).sum())

# mouse: Allen mature oligodendrocytes
Ca, ma = np.load(D / "allen/pb/donor_MOL_counts.npy"), pd.read_csv(D / "allen/pb/donor_MOL_meta.tsv", sep="\t")
GENES = pd.read_csv(D / "allen/pb/genes.tsv", sep="\t").symbol.astype(str).values
cov = pd.DataFrame({"aged": (ma.age == "aged").astype(float), "male": (ma.sex == "M").astype(float)})
AL = fit(Ca, ma.n_cells.values, cov, ["aged", "male"], "aged").groupby("gene", as_index=False).first()
out["allen_mice"] = int(AL.n.iloc[0])
k20 = ma.n_cells >= 20
out["allen_adult"], out["allen_aged"] = int((k20 & (ma.age == "adult")).sum()), int((k20 & (ma.age == "aged")).sum())
XOg = XO.groupby("gene", as_index=False).first()

# human: discovery cohorts on their shared genes
mats, metas, gl = [], [], None
for ds in DISC:
    g, C, m = load_pb(D / "pb_disc", ds)
    m["dataset_id"] = ds
    mats.append((g, C))
    metas.append(m)
    gl = set(g) if gl is None else gl & set(g)
GENES = np.array(sorted(gl))
C = np.vstack([M[:, pd.Index(g).get_indexer(GENES)] for g, M in mats])
meta = pd.concat(metas).reset_index(drop=True)
HC = {}
for ct in ["NEU", "OPC", "AST", "MG", "EC", "OLG"]:
    for ds in ["37a17b78-4864-4a42-b67b-31c00962795a", "5c97eeeb-7e52-44b3-b010-b832b1f5424c"]:
        dd = meta[(meta.ct == ct) & (meta.dataset_id == ds)]
        HC[(ct, DISC[ds])] = fit(C[dd.index.values], dd.n_cells.values, dd[["age", "sex"]].reset_index(drop=True),
                                 ["age", "sex"], "age")
d0 = meta[(meta.ct == "OLG") & (meta.n_cells >= 20)]
HP = fit(C[d0.index.values], d0.n_cells.values, d0[["age", "sex", "dataset_id"]].reset_index(drop=True),
         ["age", "sex", "dataset_id"], "age")
out["psychad_donors"] = {k[1]: int(v.n.iloc[0]) for k, v in HC.items() if k[0] == "OLG"}
out["psychad_median_age"] = {DISC[ds]: float(meta[(meta.ct == "OLG") & (meta.dataset_id == ds)
                                                  & (meta.n_cells >= 20)].age.median())
                             for ds in list(DISC)[:2]}
out["human_pooled_donors"] = int(len(d0))

# human: held-out datasets (oligodendrocytes), Stouffer z per gene
per = []
for ds, name in HELDOUT.items():
    g, Cc, m = load_pb(D / "pb_heldout", ds)
    ii = np.where((m.ct == "OLG") & (m.n_cells >= 20))[0]
    if len(ii) < 4:
        print("WARNING: held-out dataset dropped (<4 donors):", name)
        continue
    mm_ = m.iloc[ii].reset_index(drop=True)
    gkh, Yh = logcpm(Cc[ii])
    Xh = pd.DataFrame({"icpt": 1.0, "age": mm_.age.values.astype(float)})
    sx = mm_.sex.value_counts()
    if set(sx.index) >= {"male", "female"} and sx.min() >= 2:
        Xh["male"] = (mm_.sex.values == "male").astype(float)
    if Xh.shape[0] - Xh.shape[1] < 2:
        Xh = Xh[["icpt", "age"]]
    _, _, th, ph, _ = ols_t(Yh, Xh.values, 1)
    per.append(pd.DataFrame({"ensg": g[gkh], "t": th, "p": ph, "n": len(ii)}))
P = pd.concat(per)
P["z"] = np.sign(P.t) * stats.norm.isf(np.clip(P.p, 1e-300, 1) / 2)
P["w"] = np.sqrt(P.n)
P["wz"], P["w2"] = P.w * P.z, P.w ** 2
gp = P.groupby("ensg")
HO = pd.DataFrame({"gene": gp.wz.sum().index, "t": (gp.wz.sum() / np.sqrt(gp.w2.sum())).values})
HO["p"] = 2 * stats.norm.sf(np.abs(HO.t))
HO["fdr"] = bh(HO.p)
out["heldout_datasets"] = len(per)
out["heldout_donors"] = int(sum(int(x.n.iloc[0]) for x in per))

# orthologs
orth = pd.read_csv(D / "ref/ortholog_table.tsv", sep="\t", dtype=str)
o = orth.dropna(subset=["fly_sym", "mmsym"])
bridge = pd.read_csv(D / "ref/davie_afca_symbols.tsv", sep="\t", dtype=str)
dmap = dict(zip(bridge.davie_sym, bridge.afca_sym))
mm = orth.dropna(subset=["mmsym"])[["ensg", "mmsym"]].drop_duplicates("mmsym")


def to_mouse(a):
    return a.merge(o[["fly_sym", "mmsym"]], left_on="gene", right_on="fly_sym").drop(
        columns=["gene", "fly_sym"]).rename(columns={"mmsym": "gene"})


def davie_as_afca(k):
    b = DV[k].copy()
    b["gene"] = b.gene.map(lambda s: dmap.get(s, s))
    if b.gene.duplicated().any():
        raise ValueError(f"Davie {k}: {int(b.gene.duplicated().sum())} genes collide after symbol matching")
    return b


# comparisons
comp("PsychAD-A vs PsychAD-B", "human-human", HC[("OLG", "PsychAD-A")],
     HC[("OLG", "PsychAD-B")], save="psychad_olg")
for ct in ["NEU", "OPC", "AST", "MG", "EC"]:
    comp(f"PsychAD-A vs PsychAD-B {ct}", "human-human class", HC[(ct, "PsychAD-A")], HC[(ct, "PsychAD-B")])
comp("Held-out vs discovery", "human-human", HO, HP)
hm = HP.merge(mm, left_on="gene", right_on="ensg").drop(columns=["gene", "ensg"]).rename(columns={"mmsym": "gene"})
comp("Ximerakis vs human discovery", "mouse-human", XO, hm)
comp("Ximerakis vs Tabula Muris Senis", "mouse-mouse", XOg, TM, save="xim_tms")
comp("Ximerakis vs Allen", "mouse-mouse", XOg, AL, save="xim_allen")
comp("Tabula Muris Senis vs Allen", "mouse-mouse", TM, AL)
comp("AFCA vs Davie, glia", "fly-fly", AF["glial cell"], davie_as_afca("glia"))
comp("AFCA vs Davie, glia (run)", "fly-fly run", AF["glial cell run"], davie_as_afca("glia"))
comp("AFCA vs Davie, neurons", "fly-fly", AF["CNS neuron"], davie_as_afca("neuron"))
comp("AFCA vs Davie, neurons (run)", "fly-fly run", AF["CNS neuron run"], davie_as_afca("neuron"))
comp("AFCA glia vs Ximerakis", "fly-mouse", to_mouse(AF["glial cell"]), XO, save="afca_xim")
comp("AFCA glia vs Ximerakis (run)", "fly-mouse run", to_mouse(AF["glial cell run"]), XO)
comp("AFCA ensheathing glia vs Ximerakis", "fly-mouse", to_mouse(AF["ensheathing glial cell"]), XO)
comp("AFCA ensheathing glia vs Ximerakis (run)", "fly-mouse run", to_mouse(AF["ensheathing glial cell run"]), XO)
comp("Davie glia vs Ximerakis", "fly-mouse", to_mouse(davie_as_afca("glia")), XO)

# expression check: Ximerakis vs Tabula Muris Senis among genes in the top third of mean expression in both
j = XOg.merge(TM, on="gene", suffixes=("_a", "_b"))
top = j[(j.mean_a >= j.mean_a.quantile(2 / 3)) & (j.mean_b >= j.mean_b.quantile(2 / 3))]
out["xim_tms_top_tertile"] = {"rho": float(stats.spearmanr(top.t_a, top.t_b).statistic), "n_genes": int(len(top))}

A = pd.DataFrame(rows)
A.to_csv(RES / "agreement.tsv", sep="\t", index=False)
out["agreement"] = {r.comparison: {k: (None if isinstance(v, float) and np.isnan(v) else v)
                                   for k, v in r._asdict().items() if k not in ("Index", "comparison")}
                    for r in A.itertuples()}
json.dump(out, open(RES / "stats.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
