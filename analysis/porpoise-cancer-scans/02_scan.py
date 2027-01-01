#!/usr/bin/env python3
"""Step 02: the Compton gene-loss scan with and without the harbor porpoise, and its checks.

Outcome: empirical logit of neoplasia prevalence (neoplasms + 0.5) / (records - neoplasms + 0.5), weighted by
sqrt(records). Covariates: log10 adult mass, log10 maximum longevity, log10 contig N50 of the TOGA assembly.
Pagel's lambda is fitted once per species set on the covariate-only model (it is 0 here) and held for every gene.
Gene features: loss (TOGA L = 1; I or PI = 0; other classes missing) and copy number (number of query orthologs,
capped at 4; missing for M or PM). A gene is tested when at least 10 species have a value, the minor class has at
least 4 species, and those come from at least 2 orders. P values are two-sided t tests; q values are
Benjamini-Hochberg within each feature.

Parts: (a) full scan, without the porpoise, and without the naked mole-rat; copy number also with genes lacking any
ortholog counted as 0 copies; (b) studentized residuals of the covariate-only model; (c) leave each of the 65 species
out; (d) weighting; (e) the two other porpoise assemblies; (f) whether the genes behind the signal are lost in other
cetaceans; (g) 1,000 Brownian-motion null traits; (h) a quasi-binomial count model without phylogeny, with leave-one-
out; (i) exploratory: single-source species and prevalence across all Compton mammals and birds, in the
empirical-logit PGLS and in the quasi-binomial count model.
"""
import json
import os
import warnings

import numpy as np
import pandas as pd
from statsmodels.genmod import families
from statsmodels.genmod.generalized_linear_model import GLM
from joblib import Parallel, delayed
from scipy import stats

from common import (DOMESTIC, HGNC, NMR, PORP, RES, WORK, TreeCov, bh, compton, elogit, fit_lambda, loglik,
                    overview, pgls_term, read_tree, vmat)

NSIM = 1000
QUICK = os.environ.get("BB_QUICK") == "1"  # smoke test: few null traits and leave-one-out drops
if QUICK:
    NSIM = 20
rng = np.random.default_rng(211)
OUT = {}

# ---------------------------------------------------------------- data
c = compton()
mam = c[c.Class == "Mammalia"].copy().replace(-1, np.nan)
mp = pd.read_csv(RES / "species_map.tsv", sep="\t").dropna(subset=["asm"])
n50 = dict(zip(overview().asm, overview().cN50))
S = pd.read_csv(WORK / "status.tsv.gz", sep="\t", index_col=0)
NQ = pd.read_csv(WORK / "nq.tsv.gz", sep="\t", index_col=0).reindex(S.index)
tree = read_tree()
cov = TreeCov(tree)

d = mam.merge(mp[["sp", "asm"]], on="sp")
d["lmass"] = np.log10(d["adult_weight(g)"])
d["llong"] = np.log10(d["max_longevity(months)"])
d["lN50"] = np.log10(d.asm.map(n50))
d["n"] = d.RecordsWithDenominators.astype(float)
d["k"] = d.NeoplasiaWithDenominators.astype(float)
d["Y"] = elogit(d.k, d.n)
d["w"] = np.sqrt(d.n)
# The Compton table leaves the order blank for the pronghorn; fill it so that the two-order rule counts it correctly.
ORDER_FILL = {"Antilocapra_americana": "Artiodactyla"}
d["Orders"] = d.Orders.fillna(d.sp.map(ORDER_FILL))
d["order"] = d.Orders.astype(str)
d = d[d.sp.isin(cov.tips)].dropna(subset=["Y", "lmass", "llong", "lN50"]).sort_values("sp").reset_index(drop=True)
if d.Orders.isna().any():
    raise RuntimeError(f"species without an order: {list(d.sp[d.Orders.isna()])}")
print("analysis set n =", len(d), flush=True)
OUT["n_species"] = len(d)
OUT["n_mapped_mammals"] = int(len(mp))
p = d[d.sp == PORP].iloc[0]
OUT["porpoise_records"], OUT["porpoise_neoplasms"], OUT["porpoise_sources"] = int(p.n), int(p.k), int(p["#Sources"])
d[["sp", "Orders", "asm", "n", "k", "#Sources", "lmass", "llong", "lN50", "Y"]].to_csv(
    RES / "species_table.tsv", sep="\t", index=False, float_format="%.6g")


# ---------------------------------------------------------------- features
def feats(asms, cn0=False):
    st = S[asms]
    loss = pd.DataFrame(np.nan, index=st.index, columns=asms)
    loss[st.isin(["I", "PI"])] = 0.0
    loss[st == "L"] = 1.0
    nq = NQ[asms].copy()
    if cn0:  # a gene with a TOGA status but no ortholog in the classification table counts as 0 copies
        nq = nq.where(nq.notna() | st.isna(), 0)
    cn = nq.clip(upper=4).astype(float)
    cn[st.isin(["M", "PM"]) | st.isna()] = np.nan
    return {"loss": loss.values, "cn": cn.values}


GENES = S.index.values


def scan(dd, F, feats_use=("loss", "cn"), Ysim=None, lam=None):
    """GLS scan with lambda fixed from the covariate-only model. Returns the per-gene table, lambda, and the
    p values of simulated traits (genes x sims) when Ysim is given."""
    sps = list(dd.sp)
    C = cov(sps)
    X0 = np.column_stack([np.ones(len(dd)), dd.lmass, dd.llong, dd.lN50])
    y = dd.Y.values
    w = dd.w.values
    if lam is None:
        lam = fit_lambda(y, X0, C, w)
    V = vmat(C, lam, w)
    Yall = y[:, None] if Ysim is None else np.column_stack([y, Ysim])
    orders = dd.order.values
    spa = np.array(sps)
    out, simp = [], []
    for fn in feats_use:
        M = F[fn]
        mask = ~np.isnan(M)
        groups = {}
        for gi in range(M.shape[0]):
            mk = mask[gi]
            if mk.sum() < 10:
                continue
            x = M[gi, mk]
            if fn == "loss":
                ones = x == 1
                minor = ones if ones.sum() <= (~ones).sum() else ~ones
            else:
                vals, cnts = np.unique(x, return_counts=True)
                minor = x != vals[np.argmax(cnts)]
            if minor.sum() >= 4 and len(set(orders[mk][minor])) >= 2:
                pm = PORP in set(spa[mk][minor])
                groups.setdefault(mk.tobytes(), []).append((gi, pm, int(minor.sum())))
        for lst in groups.values():
            idx = np.where(mask[lst[0][0]])[0]
            L = np.linalg.cholesky(V[np.ix_(idx, idx)])
            Xs = np.linalg.solve(L, X0[idx])
            Ys = np.linalg.solve(L, Yall[idx])
            G = np.linalg.solve(L, M[[g for g, _, _ in lst]][:, idx].T)
            Q, _ = np.linalg.qr(Xs)
            Gr = G - Q @ (Q.T @ G)
            Yr = Ys - Q @ (Q.T @ Ys)
            df = len(idx) - X0.shape[1] - 1
            gg = (Gr * Gr).sum(0)
            gy = Gr.T @ Yr
            yy = (Yr * Yr).sum(0)
            b = gy / gg[:, None]
            se = np.sqrt((yy[None, :] - b ** 2 * gg[:, None]) / df / gg[:, None])
            pv = 2 * stats.t.sf(np.abs(b / se), df)
            for j, (gi, pm, nmin) in enumerate(lst):
                out.append((fn, GENES[gi], len(idx), nmin, pm, b[j, 0], pv[j, 0]))
                if Ysim is not None:
                    simp.append(pv[j, 1:])
    res = pd.DataFrame(out, columns=["feature", "ensg", "n", "n_minor", "porp_minor", "beta", "p"])
    res = res.sort_values(["feature", "ensg"]).reset_index(drop=True)
    return res, lam, (np.array(simp) if Ysim is not None else None)


def summarize(res, tag):
    rows = []
    for fn, g in res.groupby("feature"):
        q = bh(g.p.values)
        sig = g.p < 0.05
        rows.append(dict(analysis=tag, feature=fn, ntest=len(g), frac_p05=sig.mean(), n_p001=int((g.p < 0.001).sum()),
                         n_q10=int((q < 0.1).sum()), frac_neg_p05=(g.beta[sig] < 0).mean(),
                         porp_minor_all=g.porp_minor.mean(),
                         porp_minor_p001=g.porp_minor[g.p < 0.001].mean() if (g.p < 0.001).any() else np.nan,
                         n_porp_minor_p001=int(g.porp_minor[g.p < 0.001].sum()),
                         q10_genes=";".join(sorted(g.ensg[q < 0.1]))))
    return rows


def subset(drop):
    keep = ~d.sp.isin(drop).values
    return d[keep].reset_index(drop=True), keep


F = feats(list(d.asm))
F0 = feats(list(d.asm), cn0=True)

# ---------------------------------------------------------------- (a) main scans
rows, scans = [], {}
for tag, drop in [("full", []), ("no_porpoise", [PORP]), ("no_NMR", [NMR])]:
    dd, keep = subset(drop)
    res, lam, _ = scan(dd, {k: v[:, keep] for k, v in F.items()})
    scans[tag] = res
    rows += summarize(res, tag)
    OUT[f"lambda_{tag}"] = lam
    res0, _, _ = scan(dd, {k: v[:, keep] for k, v in F0.items()}, feats_use=("cn",))
    for r in summarize(res0, tag):
        r["feature"] = "cn_zero_copies"
        rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(RES / "main_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(R.drop(columns=["q10_genes"]).to_string(), flush=True)
for tag in ("full", "no_porpoise"):
    scans[tag].to_csv(WORK / f"scan_{tag}.tsv.gz", sep="\t", index=False)
# per-gene p values of the loss feature, for the figure
lf, ln = scans["full"].query("feature == 'loss'"), scans["no_porpoise"].query("feature == 'loss'")
both = lf.merge(ln[["ensg", "p", "beta"]], on="ensg", how="outer", suffixes=("_full", "_noporp"))
both.to_csv(RES / "loss_tests_full_vs_noporpoise.tsv", sep="\t", index=False, float_format="%.6g")
tb = both.dropna(subset=["p_full", "p_noporp"])
for lab, sel in [("porp_minor", tb.porp_minor == True), ("porp_major", tb.porp_minor == False)]:  # noqa: E712
    OUT[f"decomp_{lab}_n"] = int(sel.sum())
    OUT[f"decomp_{lab}_frac_p05_full"] = float((tb.p_full[sel] < 0.05).mean())
    OUT[f"decomp_{lab}_frac_p05_noporp"] = float((tb.p_noporp[sel] < 0.05).mean())
OUT["decomp_n_both"] = int(len(tb))
OUT["n_loss_tests_untestable_without_porpoise"] = int(both.p_noporp.isna().sum())

# q < 0.1 hits of the full scan, with HGNC symbols
hg = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
sym = dict(zip(hg.ensembl_gene_id, hg.symbol))
hits = []
for fn, g in scans["full"].groupby("feature"):
    q = bh(g.p.values)
    h = g[q < 0.1].copy()
    h["q"] = q[q < 0.1]
    hits.append(h)
hits = pd.concat(hits)
nop = scans["no_porpoise"].set_index(["feature", "ensg"])
hits["p_noporp"] = [nop.p.get((f, e), np.nan) for f, e in zip(hits.feature, hits.ensg)]
hits.insert(2, "symbol", hits.ensg.map(sym))
hits.to_csv(RES / "q10_hits_full.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- (b) studentized residuals (covariate-only model)
sps = list(d.sp)
C = cov(sps)
X0 = np.column_stack([np.ones(len(d)), d.lmass, d.llong, d.lN50])
lam0 = fit_lambda(d.Y.values, X0, C, d.w.values)
L0 = np.linalg.cholesky(vmat(C, lam0, d.w.values))
ys = np.linalg.solve(L0, d.Y.values)
Xs = np.linalg.solve(L0, X0)
H = Xs @ np.linalg.pinv(Xs)
r = ys - H @ ys
h = np.diag(H)
nn, kk = Xs.shape
s2i = np.array([((r @ r) - r[i] ** 2 / (1 - h[i])) / (nn - kk - 1) for i in range(nn)])
stud = r / np.sqrt(s2i * (1 - h))
sr = pd.DataFrame(dict(sp=d.sp, order=d.order, n=d.n, k=d.k, sources=d["#Sources"], prev=d.k / d.n, Y=d.Y,
                       stud_resid=stud, leverage=h, n_L_calls=[int((S[a] == "L").sum()) for a in d.asm]))
sr = sr.sort_values("stud_resid").reset_index(drop=True)
sr.to_csv(RES / "species_residuals.tsv", sep="\t", index=False, float_format="%.6g")
print(sr.head(6).to_string(), flush=True)

# ---------------------------------------------------------------- (c) leave each species out (PGLS)
def loso_one(sp):
    dd, keep = subset([sp])
    res, lam, _ = scan(dd, {k: v[:, keep] for k, v in F.items()})
    gl, gc = res[res.feature == "loss"], res[res.feature == "cn"]
    return dict(dropped=sp, lam=lam, loss_ntest=len(gl), loss_frac_p05=(gl.p < 0.05).mean(),
                loss_nq10=int((bh(gl.p) < 0.1).sum()), cn_nq10=int((bh(gc.p) < 0.1).sum()),
                loss_frac_neg=(gl.beta[gl.p < 0.05] < 0).mean())


lr = Parallel(n_jobs=4)(delayed(loso_one)(sp) for sp in (list(d.sp)[:3] + [PORP] if QUICK else d.sp))
LR = pd.DataFrame(lr).sort_values(["loss_frac_p05", "dropped"]).reset_index(drop=True)
LR.to_csv(RES / "loso_pgls.tsv", sep="\t", index=False, float_format="%.6g")
print(LR.head(5).to_string(), flush=True)

# ---------------------------------------------------------------- (d) weighting
wr = []
for wname in ("sqrt_n", "n", "none"):
    for tag, drop in [("full", []), ("no_porpoise", [PORP])]:
        dd, keep = subset(drop)
        dd = dd.copy()
        dd["w"] = {"sqrt_n": np.sqrt(dd.n), "n": dd.n, "none": np.ones(len(dd))}[wname]
        res, lam, _ = scan(dd, {k: v[:, keep] for k, v in F.items()}, feats_use=("loss",))
        wr.append(dict(weights=wname, analysis=tag, ntest=len(res), frac_p05=(res.p < 0.05).mean(),
                       n_q10=int((bh(res.p) < 0.1).sum())))
pd.DataFrame(wr).to_csv(RES / "weights.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- (e) other porpoise assemblies
ar = []
for alt in ("HLphoPho3", "HLphoPho1", "HLphoPho2"):
    dd = d.copy()
    dd.loc[dd.sp == PORP, "asm"] = alt
    dd.loc[dd.sp == PORP, "lN50"] = np.log10(n50[alt])
    res, lam, _ = scan(dd, feats(list(dd.asm)))
    for fn, g in res.groupby("feature"):
        ar.append(dict(porpoise_assembly=alt, contig_n50=n50[alt], feature=fn, ntest=len(g),
                       frac_p05=(g.p < 0.05).mean(), n_q10=int((bh(g.p) < 0.1).sum()),
                       porp_L_calls=int((S[alt] == "L").sum())))
pd.DataFrame(ar).to_csv(RES / "porpoise_assemblies.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- (f) lineage of the genes behind the signal
whip = [x.strip() for x in open(WORK / "whippomorpha_assemblies.txt")]
ovi = overview().drop_duplicates("asm").set_index("asm")
ceta = sorted(a for a in whip if "Cetacea" in str(ovi.loc[a, "Taxonomic Lineage"]) and not a.startswith("HLphoPho"))
OUT["n_other_cetacean_assemblies"] = len(ceta)
r1 = scans["full"]
lin = []
for lab, sel in [("drivers_p01", (r1.feature == "loss") & r1.porp_minor & (r1.p < 0.01)),
                 ("all_porp_minor", (r1.feature == "loss") & r1.porp_minor)]:
    gs = r1.ensg[sel].values
    st = S.loc[gs]
    det = st[ceta].isin(["I", "PI", "L"]).sum(axis=1)
    fracL = (st[ceta] == "L").sum(axis=1) / det.replace(0, np.nan)
    p1, p2 = st["HLphoPho1"], st["HLphoPho2"]
    lin.append(dict(set=lab, n_genes=len(gs), median_fracL_other_cetaceans=fracL.median(),
                    share_fracL_ge_half=(fracL >= 0.5).mean(), share_L_both_other_porpoise=((p1 == "L") & (p2 == "L")).mean()))
    if lab == "drivers_p01":
        pd.DataFrame(dict(ensg=gs, fracL_other_cetaceans=fracL.values, n_detected=det.values,
                          L_HLphoPho1=(p1 == "L").values, L_HLphoPho2=(p2 == "L").values)).to_csv(
            RES / "driver_genes_lineage.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(lin).to_csv(RES / "lineage.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(lin).to_string(), flush=True)

# ---------------------------------------------------------------- (g) Brownian-motion null traits
nr = []
for tag, drop in [("full", []), ("no_porpoise", [PORP])]:
    dd, keep = subset(drop)
    C = cov(list(dd.sp))
    X0 = np.column_stack([np.ones(len(dd)), dd.lmass, dd.llong, dd.lN50])
    lam = fit_lambda(dd.Y.values, X0, C, dd.w.values)
    V = vmat(C, lam, dd.w.values)
    _, b, rr = loglik(dd.Y.values, X0, V)
    s2 = (rr @ rr) / len(dd)
    Ysim = (np.linalg.cholesky(V) @ rng.standard_normal((len(dd), NSIM))) * np.sqrt(s2) + (X0 @ b)[:, None]
    res, _, P = scan(dd, {"loss": F["loss"][:, keep]}, feats_use=("loss",), Ysim=Ysim, lam=lam)
    fr = (P < 0.05).mean(0)
    obs = (res.p < 0.05).mean()
    np.savetxt(RES / f"null_frac_p05_{tag}.txt", np.sort(fr), fmt="%.6f")
    nr.append(dict(analysis=tag, nsim=NSIM, obs=obs, null_mean=fr.mean(), null_p95=np.quantile(fr, 0.95),
                   null_p99=np.quantile(fr, 0.99), null_max=fr.max(), n_ge_obs=int((fr >= obs).sum()),
                   emp_p=((fr >= obs).sum() + 1) / (NSIM + 1)))
pd.DataFrame(nr).to_csv(RES / "bm_null.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(nr).to_string(), flush=True)

# ---------------------------------------------------------------- (h) quasi-binomial count model, no phylogeny
lgenes = scans["full"].query("feature == 'loss'").ensg.values
gidx = {g: i for i, g in enumerate(GENES)}
LM = F["loss"][[gidx[g] for g in lgenes]]
K, N = d.k.values, d.n.values
Xc = np.column_stack([d.lmass.values, d.llong.values, d.lN50.values])
pm_full = scans["full"].query("feature == 'loss'").porp_minor.values.astype(bool)


ORD = d.order.values


def glm_scan(keep):
    """Quasi-binomial test of each full-scan loss gene in the species kept. A gene is tested only if it still meets
    the scan's rules in those species (at least 10 with a value; minor class of at least 4 species from at least 2
    orders); untested genes get NaN. Fits that raise a warning are counted."""
    ps, bs = np.full(len(LM), np.nan), np.full(len(LM), np.nan)
    tested, warned = np.zeros(len(LM), bool), 0
    for gi in range(len(LM)):
        x = LM[gi]
        mk = ~np.isnan(x) & keep
        ones = x[mk] == 1
        minor = ones if ones.sum() <= (~ones).sum() else ~ones
        if mk.sum() < 10 or minor.sum() < 4 or len(set(ORD[mk][minor])) < 2:
            continue
        tested[gi] = True
        X = np.column_stack([np.ones(mk.sum()), x[mk], Xc[mk]])
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            f = GLM(np.column_stack([K[mk], N[mk] - K[mk]]), X, family=families.Binomial()).fit()
        warned += len(wl) > 0
        phi = max(1.0, f.pearson_chi2 / f.df_resid)
        t = f.params[1] / (f.bse[1] * np.sqrt(phi))
        ps[gi], bs[gi] = 2 * stats.t.sf(abs(t), f.df_resid), f.params[1]
    if np.isnan(ps[tested]).any():
        raise RuntimeError("GLM produced NaN p values")
    return ps, bs, tested, warned


def glm_one(label, keep):
    ps, bs, tested, warned = glm_scan(keep)
    pt, bt = ps[tested], bs[tested]
    return dict(dropped=label, n_species=int(keep.sum()), n_tests=int(tested.sum()), n_fits_warned=int(warned),
                glm_frac_p05=(pt < 0.05).mean(), frac_pos_p05=(bt[pt < 0.05] > 0).mean(), n_p001=int((pt < 0.001).sum()),
                porp_minor_p001=pm_full[tested][pt < 0.001].mean() if label == "none" else np.nan)


jobs = [("none", np.ones(len(d), bool))] + [(sp, (d.sp != sp).values) for sp in (list(d.sp)[:2] if QUICK else d.sp)]
dom_keep = ~d.sp.isin(DOMESTIC).values
jobs += [("domestic_forms", dom_keep), ("domestic_forms_and_porpoise", dom_keep & (d.sp != PORP).values)]
G = pd.DataFrame(Parallel(n_jobs=4)(delayed(glm_one)(lab, k) for lab, k in jobs))
G = G.sort_values(["glm_frac_p05", "dropped"]).reset_index(drop=True)
G.to_csv(RES / "glm_loso.tsv", sep="\t", index=False, float_format="%.6g")
print(G.head(6).to_string(), flush=True)

# ---------------------------------------------------------------- (i) exploratory: single-source species
c2 = compton().replace(-1, np.nan)
c2 = c2[c2.sp.isin(cov.tips)].copy()
c2["lmass"] = np.log10(c2["adult_weight(g)"].where(c2["adult_weight(g)"] > 0))
c2["llong"] = np.log10(c2["max_longevity(months)"].where(c2["max_longevity(months)"] > 0))
c2["n"] = c2.RecordsWithDenominators.astype(float)
c2["k"] = c2.NeoplasiaWithDenominators.astype(float)
c2["Y"] = elogit(c2.k, c2.n)
c2["w"] = np.sqrt(c2.n)
c2["src1"] = (c2["#Sources"] == 1).astype(float)
c2 = c2.dropna(subset=["lmass", "llong", "Y"]).sort_values("sp").reset_index(drop=True)
sr_rows = []


def src_fit(dd, label):
    X = np.column_stack([np.ones(len(dd)), dd.lmass, dd.llong, dd.src1])
    b, pv, lam, n = pgls_term(dd.Y.values, X, cov(list(dd.sp)), dd.w.values, 3)
    # The same comparison in the quasi-binomial count model of (h) (no phylogeny, dispersion floored at 1), which does
    # not turn zero counts into extreme values the way the empirical logit does.
    f = GLM(np.column_stack([dd.k, dd.n - dd.k]), X, family=families.Binomial()).fit()
    phi = max(1.0, f.pearson_chi2 / f.df_resid)
    tq = f.params[3] / (f.bse[3] * np.sqrt(phi))
    sr_rows.append(dict(analysis=label, n=n, n_single_source=int(dd.src1.sum()), beta=b, p=pv, lam=lam,
                        qb_beta=float(f.params[3]), qb_p=float(2 * stats.t.sf(abs(tq), f.df_resid)), qb_phi=phi))


M = c2[c2.Class == "Mammalia"].reset_index(drop=True)
src_fit(M, "mammals")
src_fit(M[M.sp != PORP].reset_index(drop=True), "mammals_without_porpoise")
src_fit(M[~M.sp.isin([PORP, "Delphinus_delphis"])].reset_index(drop=True), "mammals_without_both_cetaceans")
B = c2[c2.Class == "Aves"].reset_index(drop=True)
src_fit(B, "birds")
SR = pd.DataFrame(sr_rows)
SR.to_csv(RES / "single_source.tsv", sep="\t", index=False, float_format="%.6g")
M[["sp", "n", "k", "#Sources", "src1"]].to_csv(RES / "single_source_mammals.tsv", sep="\t", index=False)
B[["sp", "n", "k", "#Sources", "src1"]].to_csv(RES / "single_source_birds.tsv", sep="\t", index=False)
print(SR.to_string(), flush=True)

(RES / "numbers_02.json").write_text(json.dumps(OUT, indent=1, sort_keys=True) + "\n")
print("done")
