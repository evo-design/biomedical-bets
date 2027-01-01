"""Age effects inside oligodendrocytes in mouse and human, the 46-gene shared set, and its held-out tests.

Steps
 1. Ximerakis mouse atlas: per cell type, log2(CPM+1) ~ old (8 old vs 8 young animals); BH FDR.
 2. Human discovery (four single-nucleus cohorts, donors aged 20 or more): pooled model per cell class,
    log2(CPM+1) ~ age + sex + cohort; and each cohort alone, ~ age + sex.
 3. Mouse-human: one-to-one orthologs; genes with mouse FDR < 0.1 and human pooled FDR < 0.05 and the same sign,
    kept if at least two of the four human cohorts give p < 0.05 in that direction -> the shared set; which cohorts
    pass for each gene, and a refit of SEA-AD on its donors aged 65 or more.
 4. Held-out human: six further CELLxGENE datasets, per dataset ~ age (+ sex), Stouffer z weighted by sqrt(donors).
 5. Held-out mouse: Tabula Muris Senis brain Smart-seq2 (3 vs 18-20 months, ~ old + sex) and the Allen mouse aging
    atlas (mature oligodendrocytes, ~2 vs ~18 months, ~ aged + sex).
 6. Base rates: how often any human-replicated gene keeps its sign in held-out human data, and how often any
    Ximerakis oligodendrocyte gene (FDR < 0.1) keeps its sign in each mouse atlas; matched null for the human test.
Outputs: results/*.tsv(.gz) and results/stats.json"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import (D, DISC, HELDOUT, RES, TMS, binom_greater, bh, load_pb, logcpm, ols_t, orthologs)

RES.mkdir(exist_ok=True)
out = {}

# 1. Ximerakis
pb = pd.read_parquet(D / "xim/pb_counts.parquet")
xmeta = pd.read_csv(D / "xim/pb_meta.tsv", sep="\t")


def xim_stats(ct):
    d = xmeta[xmeta.ct == ct]
    d = d[d.n_cells.values >= 20]
    C = pb[d.key.values].values.T
    gk, Y = logcpm(C)
    X = np.column_stack([np.ones(len(d)), (d.age.values == "old").astype(float)])
    b, se, t, p, df = ols_t(Y, X, 1)
    return pd.DataFrame({"gene": pb.index.values[gk], "beta": b, "t": t, "p": p, "fdr": bh(p),
                         "mean_log2cpm": Y.mean(0), "n": len(d)})


xo = xim_stats("OLG")
dx = xmeta[(xmeta.ct == "OLG") & (xmeta.n_cells >= 20)]
Cx = pb[dx.key.values]
Lx = np.log2(Cx / Cx.sum(0) * 1e6 + 1)
pd.DataFrame({"animal": dx.animal.values, "age": dx.age.values, "Gamt": Lx.loc["Gamt"].values,
              "Spock1": Lx.loc["Spock1"].values}).to_csv(RES / "examples_mouse.tsv", sep="\t", index=False)
xo.to_csv(RES / "ximerakis_olg_age.tsv.gz", sep="\t", index=False)
out["xim_n_young"] = int(((xmeta.ct == "OLG") & (xmeta.age == "young") & (xmeta.n_cells >= 20)).sum())
out["xim_n_old"] = int(((xmeta.ct == "OLG") & (xmeta.age == "old") & (xmeta.n_cells >= 20)).sum())
out["xim_olg_fdr10"] = int((xo.fdr < 0.1).sum())
c4b = xo.set_index("gene").loc["C4b"]
out["xim_c4b_t"] = float(c4b.t)
out["xim_c4b_fdr"] = float(c4b.fdr)

# 2. human discovery
mats, metas, gl = [], [], None
for ds in DISC:
    g, C, m = load_pb(D / "pb_disc", ds)
    m["dataset_id"] = ds
    mats.append((g, C))
    metas.append(m)
    gl = set(g) if gl is None else gl & set(g)
genes = np.array(sorted(gl))
C = np.vstack([M[:, pd.Index(g).get_indexer(genes)] for g, M in mats])
meta = pd.concat(metas).reset_index(drop=True)
ct = "OLG"
d0 = meta[(meta.ct == ct) & (meta.n_cells >= 20)]
cov = d0[["age", "sex", "dataset_id"]].reset_index(drop=True)
X = pd.get_dummies(cov, drop_first=True, dtype=float)
X.insert(0, "icpt", 1.0)
X = X.loc[:, X.std(axis=0).gt(0) | (X.columns == "icpt")]
gk, Y = logcpm(C[d0.index.values])
b, se, t, p, df = ols_t(Y, X.values, list(X.columns).index("age"))
hs = pd.DataFrame({"ensg": genes[gk], "beta": b, "t": t, "p": p, "fdr": bh(p), "mean_log2cpm": Y.mean(0)})
hs.to_csv(RES / "human_pooled_olg_age.tsv.gz", sep="\t", index=False)
EX = {"GAMT": "ENSG00000130005", "SPOCK1": "ENSG00000152377"}
dd0 = d0.reset_index(drop=True)
ex = pd.DataFrame({"age": dd0.age.values, "cohort": dd0.dataset_id.map(DISC).values})
for sym_, e in EX.items():
    v = Y[:, list(genes[gk]).index(e)]
    ex[sym_] = v - ex.assign(v=v).groupby("cohort").v.transform("mean")
ex.to_csv(RES / "examples_human.tsv", sep="\t", index=False)
out["human_donors"] = int(len(d0))
out["human_donors_by_cohort"] = {DISC[k]: int(v) for k, v in d0.dataset_id.value_counts().items()}
out["human_age_min"] = float(d0.age.min())
out["human_age_max"] = float(d0.age.max())
coh = {}
for ds, dd in d0.groupby("dataset_id"):
    if len(dd) < 12:
        continue
    Xc = pd.get_dummies(dd[["age", "sex"]].reset_index(drop=True), drop_first=True, dtype=float)
    Xc.insert(0, "icpt", 1.0)
    Xc = Xc.loc[:, Xc.std(axis=0).gt(0) | (Xc.columns == "icpt")]
    gkc, Yc = logcpm(C[dd.index.values])
    _, _, tc, pc, _ = ols_t(Yc, Xc.values, 1)
    coh[DISC[ds]] = pd.DataFrame({"ensg": genes[gkc], "t": tc, "p": pc}).set_index("ensg")
pd.concat({k: v for k, v in coh.items()}, names=["cohort"]).reset_index().to_csv(
    RES / "human_cohort_olg_age.tsv.gz", sep="\t", index=False)


def n_rep(ensg, sign):
    n = 0
    for c in coh.values():
        if ensg in c.index and c.p[ensg] < 0.05 and np.sign(c.t[ensg]) == sign:
            n += 1
    return n


# 3. mouse-human
T = orthologs()
mm = T.dropna(subset=["mmsym"])[["ensg", "hgnc_symbol", "mmsym"]].drop_duplicates("mmsym")
J = xo.merge(mm, left_on="gene", right_on="mmsym").merge(hs, on="ensg", suffixes=("_mm", "_hs"))
J.to_csv(RES / "mouse_human_olg.tsv.gz", sep="\t", index=False)
out["mh_genes"] = int(len(J))
out["mh_rho"] = float(stats.spearmanr(J.t_mm, J.t_hs).statistic)
both = J[(J.fdr_mm < 0.1) & (J.fdr_hs < 0.05)]
same = both[np.sign(both.t_mm) == np.sign(both.t_hs)].copy()
out["mh_both_sig"] = int(len(both))
out["mh_both_same"] = int(len(same))
out["mh_both_p"] = float(stats.binomtest(len(same), len(both), 0.5).pvalue)
same["n_rep"] = [n_rep(e, np.sign(t)) for e, t in zip(same.ensg, same.t_hs)]
S = same[same.n_rep >= 2].copy().sort_values("t_hs").reset_index(drop=True)
S["sign"] = np.sign(S.t_hs)
for c, v in coh.items():
    S[f"t_{c}"] = S.ensg.map(v.t)
out["set_n"] = int(len(S))
out["set_down"] = int((S.sign < 0).sum())
out["set_up"] = int((S.sign > 0).sum())

# which cohorts carry each shared-set gene, and how far the filter leans on SEA-AD, whose donors are mostly 72 or
# older: refit SEA-AD on its donors aged 65 or more and count the genes that still pass in two cohorts
out["human_age_by_cohort"] = {}
for ds, dd in d0.groupby("dataset_id"):
    young = dd.age[dd.age < 65]
    out["human_age_by_cohort"][DISC[ds]] = {"min": float(dd.age.min()), "max": float(dd.age.max()),
                                            "n_under_65": int(len(young)), "n_65_plus": int(len(dd) - len(young))}
    if len(young):
        out["human_age_by_cohort"][DISC[ds]]["max_under_65"] = float(young.max())


def passing(ensg, sign, cohorts):
    return tuple(c for c, v in cohorts.items() if ensg in v.index and v.p[ensg] < 0.05 and np.sign(v.t[ensg]) == sign)


ps = [passing(e, sg, coh) for e, sg in zip(S.ensg, S.sign)]
out["set_n_two"] = int(sum(len(x) == 2 for x in ps))
out["set_n_two_with_seaad"] = int(sum(len(x) == 2 and "SEA-AD" in x for x in ps))
out["set_n_with_seaad"] = int(sum("SEA-AD" in x for x in ps))
out["set_n_without_seaad"] = int(sum(len([c for c in x if c != "SEA-AD"]) >= 2 for x in ps))
sea = [k for k, v in DISC.items() if v == "SEA-AD"][0]
dd = d0[(d0.dataset_id == sea) & (d0.age >= 65)]
Xc = pd.get_dummies(dd[["age", "sex"]].reset_index(drop=True), drop_first=True, dtype=float)
Xc.insert(0, "icpt", 1.0)
Xc = Xc.loc[:, Xc.std(axis=0).gt(0) | (Xc.columns == "icpt")]
gkc, Yc = logcpm(C[dd.index.values])
_, _, tc, pc, _ = ols_t(Yc, Xc.values, 1)
coh_old = dict(coh)
coh_old["SEA-AD"] = pd.DataFrame({"ensg": genes[gkc], "t": tc, "p": pc}).set_index("ensg")
ps_old = [passing(e, sg, coh_old) for e, sg in zip(S.ensg, S.sign)]
out["seaad_old_donors"] = int(len(dd))
out["set_n_seaad_old_still_two"] = int(sum(len(x) >= 2 for x in ps_old))
out["set_n_seaad_old_pass_seaad"] = int(sum("SEA-AD" in x for x in ps_old))
out["set_n_seaad_old_same_sign"] = int(sum(np.sign(coh_old["SEA-AD"].t.get(e, 0.0)) == sg
                                           for e, sg in zip(S.ensg, S.sign)))
S["cohorts_passing"] = [",".join(x) for x in ps]

# 4. held-out human
per = []
for ds, name in HELDOUT.items():
    g, Cc, m = load_pb(D / "pb_heldout", ds)
    ii = np.where((m.ct == "OLG") & (m.n_cells >= 20))[0]
    if len(ii) < 4:
        print("WARNING: dataset dropped (<4 donors):", name)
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
    per.append(pd.DataFrame({"ds": name, "ensg": g[gkh], "t": th, "p": ph, "n": len(ii),
                             "age_min": mm_.age.min(), "age_max": mm_.age.max()}))
P = pd.concat(per)
P["z"] = np.sign(P.t) * stats.norm.isf(np.clip(P.p, 1e-300, 1) / 2)
P["w"] = np.sqrt(P.n)
P["wz"] = P.w * P.z
P["w2"] = P.w ** 2
g_ = P.groupby("ensg")
H = pd.DataFrame({"metaz": g_.wz.sum() / np.sqrt(g_.w2.sum()), "k": g_.size()})
H.to_csv(RES / "heldout_human_olg_meta.tsv.gz", sep="\t")
P[["ds", "ensg", "t", "p", "n"]].to_csv(RES / "heldout_human_olg_per_dataset.tsv.gz", sep="\t", index=False)
dons = P.groupby("ds").agg(n=("n", "first"), age_min=("age_min", "first"), age_max=("age_max", "first"))
out["heldout_datasets"] = int(len(dons))
out["heldout_donors"] = int(dons.n.sum())
out["heldout_age_min"] = float(dons.age_min.min())
out["heldout_age_max"] = float(dons.age_max.max())
out["heldout_age_ranges"] = {k: [float(a), float(b), int(c)] for k, a, b, c in zip(dons.index, dons.age_min, dons.age_max, dons.n)}
S["heldout_z"] = S.ensg.map(H.metaz)
ok = S.heldout_z.notna()
k = int((np.sign(S.heldout_z[ok]) == S.sign[ok]).sum())
out["ho_same"], out["ho_n"] = k, int(ok.sum())
out["ho_frac"] = k / int(ok.sum())
out["ho_p"] = binom_greater(k, ok.sum())
out["ho_nominal"] = int((S.heldout_z.abs() > 1.96).sum())
perds = {}
for name, d in P.groupby("ds"):
    tt = S.ensg.map(d.set_index("ensg").t)
    okd = tt.notna()
    perds[name] = [int((np.sign(tt[okd]) == S.sign[okd]).sum()), int(okd.sum())]
out["ho_per_dataset"] = perds

# 5. held-out mouse
mv = pd.read_csv(D / "ref/mouse_var.tsv", sep="\t")
mid2sym = dict(zip(mv.feature_id, mv.feature_name))
g, Cc, m = load_pb(D / "pb_heldout", TMS)
sym = np.array([mid2sym.get(x, x) for x in g])
ii = np.where((m.ct == "OLG") & (m.n_cells >= 20) & m.age.isin([3.0, 18.0, 20.0]))[0]
mt = m.iloc[ii].reset_index(drop=True)
gkt, Yt = logcpm(Cc[ii])
Xt = [np.ones(len(ii)), (mt.age >= 18).astype(float)]
sx = mt.sex.value_counts()
if set(sx.index) >= {"male", "female"} and sx.min() >= 2:
    Xt.append((mt.sex == "male").astype(float))
Xt = np.column_stack(Xt)
_, _, tt, pt, _ = ols_t(Yt, Xt, 1)
TM = pd.DataFrame({"gene": sym[gkt], "t": tt, "p": pt}).groupby("gene").first()
TM.to_csv(RES / "tms_olg_age.tsv.gz", sep="\t")
out["tms_mice"] = int(len(mt))
out["tms_young"] = int((mt.age < 18).sum())
out["tms_old"] = int((mt.age >= 18).sum())
out["tms_age_young"] = float(mt.age[mt.age < 18].max())
out["tms_age_old_min"] = float(mt.age[mt.age >= 18].min())

Ca, ma = np.load(D / "allen/pb/donor_MOL_counts.npy"), pd.read_csv(D / "allen/pb/donor_MOL_meta.tsv", sep="\t")
asym = pd.read_csv(D / "allen/pb/genes.tsv", sep="\t").symbol.astype(str).values
ka = ma.n_cells.values >= 20
Ca, ma = Ca[ka], ma[ka].reset_index(drop=True)
gka, Ya = logcpm(Ca.astype(float))
Xa = np.column_stack([np.ones(len(ma)), (ma.age == "aged").astype(float), (ma.sex == "M").astype(float)])
_, _, ta, pa, _ = ols_t(Ya, Xa, 1)
AL = pd.DataFrame({"gene": asym[gka], "t": ta, "p": pa}).groupby("gene").first()
AL.to_csv(RES / "allen_mol_age.tsv.gz", sep="\t")
out["allen_donors"] = int(len(ma))
out["allen_aged"] = int((ma.age == "aged").sum())
out["allen_adult"] = int((ma.age == "adult").sum())
out["allen_c4b_t"] = float(AL.t["C4b"])

for name, R in [("tms", TM), ("allen", AL)]:
    tv = S.mmsym.map(R.t)
    okm = tv.notna()
    k = int((np.sign(tv[okm]) == S.sign[okm]).sum())
    S[f"{name}_t"] = tv
    out[f"{name}_same"], out[f"{name}_n"] = k, int(okm.sum())
    out[f"{name}_frac"] = k / int(okm.sum())
    out[f"{name}_p"] = binom_greater(k, okm.sum())
    out[f"{name}_p2"] = float(stats.binomtest(k, int(okm.sum()), 0.5).pvalue)
    # base rate: Ximerakis OLG genes at FDR < 0.1 that keep their sign in this atlas
    xs = xo[xo.fdr < 0.1].groupby("gene").t.first()
    j = xs.index.intersection(R.index)
    kb = int((np.sign(xs[j]) == np.sign(R.t[j])).sum())
    out[f"{name}_base_same"], out[f"{name}_base_n"] = kb, int(len(j))
    out[f"{name}_base_frac"] = kb / len(j)
    out[f"{name}_vs_base_p"] = float(stats.binomtest(k, int(okm.sum()), kb / len(j), alternative="greater").pvalue)
    # genome-wide agreement with Ximerakis
    jj = xo.groupby("gene").t.first()
    jj = jj[jj.index.isin(R.index)]
    out[f"{name}_xim_rho"] = float(stats.spearmanr(jj.values, R.t[jj.index].values).statistic)
    out[f"{name}_xim_rho_n"] = int(len(jj))

# 6. human base rate and matched null
pool = hs.set_index("ensg")
g5 = pool.index[pool.fdr < 0.05]
nrep = pd.Series([n_rep(e, np.sign(pool.t[e])) for e in g5], index=g5)
hrep = pool.loc[g5[nrep.values >= 2]].copy()
hrep["metaz"] = hrep.index.map(H.metaz)
h = hrep[hrep.metaz.notna()].copy()
h["same"] = np.sign(h.metaz) == np.sign(h.t)
out["hrep_n"] = int(len(hrep))
out["hrep_tested"] = int(len(h))
out["hrep_same"] = int(h.same.sum())
out["hrep_frac"] = float(h.same.mean())
e2m = dict(zip(mm.ensg, mm.mmsym))
xp = xo.groupby("gene").p.first()
h["p_mm"] = [xp.get(e2m.get(e), np.nan) for e in h.index]
nm = h[h.p_mm > 0.5]
out["hrep_nomouse_same"], out["hrep_nomouse_n"] = int(nm.same.sum()), int(len(nm))
out["hrep_nomouse_frac"] = float(nm.same.mean())
setz = set(S.ensg)
h["absq"] = pd.qcut(h.t.abs(), 10, labels=False, duplicates="drop")
ins, outs = h[h.index.isin(setz)], h[~h.index.isin(setz)]
need = ins.absq.value_counts().sort_index()
rng = np.random.default_rng(1)
draws = np.zeros(10000, int)
pools = {q: outs[outs.absq == q].same.values for q in need.index}
for i in range(10000):
    tot = 0
    for q, kq in need.items():
        tot += rng.choice(pools[q], size=kq, replace=len(pools[q]) < kq).sum()
    draws[i] = tot
obs = int(ins.same.sum())
out["null_mean"] = float(draws.mean())
out["null_lo"] = float(np.percentile(draws, 2.5))
out["null_hi"] = float(np.percentile(draws, 97.5))
out["null_p"] = float(np.mean(draws >= obs))
out["ho_vs_base_p"] = float(stats.binomtest(out["ho_same"], out["ho_n"], out["hrep_frac"], alternative="greater").pvalue)

S.to_csv(RES / "shared_set.tsv", sep="\t", index=False)
json.dump(out, open(RES / "stats.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
