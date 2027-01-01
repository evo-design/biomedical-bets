"""What the four copied late-fetal columns change downstream. Three versions of the v10 gene matrix:
KEPT (as released), REMOVED (the four columns dropped) and REPLACED (each column replaced by the v3c column with the
same donor and region, quantile-mapped onto the distribution of genuine period-7 v10 columns; genes absent from v3c
take the mean of genuine period-7 columns of the same region).
  A. FUMA GENE2FUNC-style BrainSpan analysis: age labels with at least 3 samples and the 11 developmental stages,
     genes with mean RPKM > 1 in at least one label, one-vs-rest two-sided pooled-variance t-tests on log2(RPKM + 1) with Bonferroni
     correction and |log2 fold change| >= 0.58 (DEG sets), hypergeometric enrichment of gene sets among DEG sets
     (Bonferroni within up, down and two-sided), and heat-map values (RPKM winsorized at 50, log2, label mean).
  B. Peak developmental period (Kang et al. 2011 periods) of each gene in the gene sets.
  C. ABAData 1.24.0 (the BrainSpan values bundled with ABAEnrichment): whether its prenatal per-region means equal
     the KEPT or REMOVED means, and how much they change in the four affected regions.
Gene sets: ASC autism genes (q <= 0.1), SCHEMA schizophrenia genes (meta Q < 0.05), SFARI Gene score 1, and 20
myelin genes as a calibration set. Random base rate: 200 random sets of 100 background genes (seed 2026).
Outputs: results/impact_deg_sizes.tsv, impact_deg_jaccard.tsv, impact_enrichment.tsv, impact_random.tsv,
impact_heat.tsv, impact_heat_genes.tsv, impact_heat_markers.tsv, impact_peak.tsv, impact_abadata_provenance.tsv, impact_abadata_changes.tsv, impact_replaced.tsv,
impact_replaced_deg_check.tsv (26 pcw DEG sets by gene provenance and with Welch's t test)."""
import numpy as np
import pandas as pd
import pyreadr
from scipy import stats

from common import D, LATE, RES, STAGES, age_days, fuma_stage, kang_period, load

rng = np.random.default_rng(2026)
cm, rm, X = load("v10_genes")
cm3, rm3, X3 = load("v3c_genes")
ens = rm.ensembl_gene_id.values
sym = rm.gene_symbol.astype(str).values
key, key3 = cm.key.tolist(), cm3.key.tolist()
late = cm.donor_name.isin(LATE).values
per = np.array([kang_period(a) for a in cm.age])

# ---------- versions ----------
V = {"KEPT": (X, cm.copy()), "REMOVED": (X[:, ~late], cm[~late].reset_index(drop=True))}
Xr = X.copy()
gen7 = (per == 7) & ~late
e3 = pd.Series(range(len(rm3)), index=rm3.ensembl_gene_id).groupby(level=0).first()
shared = np.array([g in e3.index for g in ens])
idx3 = e3.reindex(ens[shared]).values.astype(int)
ref_sorted = np.sort(X[shared][:, gen7], axis=0).mean(1)
repl = []
for i in np.where(late)[0]:
    j = key3.index(key[i])
    rk = stats.rankdata(X3[idx3, j], method="average") - 1
    col = np.empty(len(ens))
    col[shared] = np.interp(rk, np.arange(len(ref_sorted)), ref_sorted)
    same = gen7 & (cm.structure_acronym.values == cm.structure_acronym[i])
    fill = X[:, same].mean(1) if same.sum() > 0 else X[:, gen7].mean(1)
    col[~shared] = fill[~shared]
    Xr[:, i] = col
    repl.append(dict(column=key[i], v3c_column=key3[j], n_shared=int(shared.sum()), n_filled=int((~shared).sum()),
                     MBP_kept=float(X[sym == "MBP", i][0]), MBP_replaced=float(col[sym == "MBP"][0]),
                     DCX_kept=float(X[sym == "DCX", i][0]), DCX_replaced=float(col[sym == "DCX"][0])))
V["REPLACED"] = (Xr, cm.copy())
pd.DataFrame(repl).to_csv(RES / "impact_replaced.tsv", sep="\t", index=False, float_format="%.6f")

# ---------- gene sets ----------
G = D / "genesets"
asc = pd.read_csv(G / "ASC_gene_results.tsv.bgz", sep="\t", compression="gzip")
sch = pd.read_csv(G / "SCHEMA_gene_results.tsv.bgz", sep="\t", compression="gzip")
sf = pd.read_csv(G / "sfari_genes.csv")
hg = pd.read_csv(G / "hgnc_complete_set.txt", sep="\t", low_memory=False)
pc = set(hg.loc[hg.locus_group == "protein-coding gene", "ensembl_gene_id"].dropna())
MY = ["MBP", "PLP1", "MOBP", "MAG", "MOG", "CNP", "CLDN11", "OPALIN", "ERMN", "TF", "ASPA", "ENPP6", "UGT8", "FA2H",
      "GJB1", "MAL", "PLLP", "KLK6", "CNTN2", "SOX10"]
s2e = dict(zip(sym, ens))
SETS = {"ASD102": set(asc.loc[(asc.group == "All") & (asc.qval <= 0.1), "gene_id"]),
        "SCZ32": set(sch.loc[(sch.group == "meta") & (sch["Q meta"] < 0.05), "gene_id"]),
        "SFARI1": set(sf.loc[sf["gene-score"] == 1, "ensembl-id"].dropna()),
        "MYELIN20": set(s2e[g] for g in MY if g in s2e)}
print({k: len(v) for k, v in SETS.items()}, flush=True)


# ---------- A. FUMA-style analysis ----------
def fuma_deg(Xv, cmv, labelset):
    lab = cmv.age.values if labelset == "age" else np.array([fuma_stage(a) for a in cmv.age])
    if labelset == "age":
        vc = pd.Series(lab).value_counts()
        ok = np.isin(lab, vc[vc >= 3].index)
    else:
        ok = np.ones(len(lab), bool)
    Xs, lab = Xv[:, ok], lab[ok]
    labels = sorted(set(lab), key=(age_days if labelset == "age" else STAGES.index))
    M = np.stack([Xs[:, lab == l].mean(1) for l in labels], 1)
    keep = (M > 1).any(1)
    L = np.log2(Xs[keep] + 1)
    g = ens[keep]
    deg = {}
    for l in labels:
        a, b = L[:, lab == l], L[:, lab != l]
        t, p = stats.ttest_ind(a, b, axis=1)
        p = np.nan_to_num(p, nan=1.0)
        padj = np.minimum(1, p * L.shape[0])
        fc = a.mean(1) - b.mean(1)
        sig = (padj <= 0.05) & (np.abs(fc) >= 0.58)
        deg[(l, "up")] = set(g[sig & (t > 0)])
        deg[(l, "down")] = set(g[sig & (t < 0)])
        deg[(l, "twoside")] = set(g[sig])
    W = np.log2(np.minimum(Xs[keep], 50) + 1)
    H = pd.DataFrame(np.stack([W[:, lab == l].mean(1) for l in labels], 1), index=g, columns=labels)
    return labels, set(g), deg, H, {l: int((lab == l).sum()) for l in labels}


def fuma_enrich(genes, allg, labels, deg):
    bg = allg & pc
    N = len(bg)
    gi = genes & bg
    m = len(gi)
    out = []
    for cat in ["up", "down", "twoside"]:
        ps = []
        for l in labels:
            Dg = deg[(l, cat)] & bg
            x = len(gi & Dg)
            ps.append(1.0 if x == 0 else stats.hypergeom.sf(x - 1, N, len(Dg), m))
        adj = np.minimum(1, np.array(ps) * len(labels))
        out += [(l, cat, ps[i], adj[i]) for i, l in enumerate(labels)]
    return out


A, H, sizes = {}, {}, []
for vn, (Xv, cmv) in V.items():
    for ls in ["age", "stage"]:
        labels, allg, deg, Hm, nl = fuma_deg(Xv, cmv, ls)
        A[(vn, ls)] = (labels, allg, deg)
        H[(vn, ls)] = Hm
        sizes += [dict(version=vn, labelset=ls, label=l, n_samples=nl[l], n_genes=len(allg),
                       n_late_fetal_copies=int(np.sum(((cmv.age.values == l) if ls == "age" else
                                                       (np.array([fuma_stage(a) for a in cmv.age]) == l))
                                                      & cmv.donor_name.isin(LATE).values)) if vn != "REPLACED" else 0,
                       up=len(deg[(l, "up")]), down=len(deg[(l, "down")])) for l in labels]
pd.DataFrame(sizes).to_csv(RES / "impact_deg_sizes.tsv", sep="\t", index=False)
bgall = sorted(A[("KEPT", "age")][1] & pc)

jac = []
for ls in ["age", "stage"]:
    lk, _, dk = A[("KEPT", ls)]
    _, _, dr = A[("REPLACED", ls)]
    _, _, dm = A[("REMOVED", ls)]
    for l in lk:
        for cat in ["up", "down"]:
            a, b, c = dk[(l, cat)], dr.get((l, cat), set()), dm.get((l, cat))
            jac.append(dict(labelset=ls, label=l, cat=cat, n_kept=len(a), n_replaced=len(b),
                            n_removed=len(c) if c is not None else np.nan,
                            jaccard_kept_replaced=len(a & b) / max(1, len(a | b)),
                            jaccard_kept_removed=(len(a & c) / max(1, len(a | c))) if c is not None else np.nan))
pd.DataFrame(jac).to_csv(RES / "impact_deg_jaccard.tsv", sep="\t", index=False, float_format="%.6f")


# 26 pcw DEG sets split by gene provenance (genes with v3c values against genes filled with 24-37 pcw means), restricted
# to genes with v3c values, and with Welch's unequal-variance t test in place of the pooled-variance test above
def deg26(Xv, cmv, equal_var, only_v3c):
    lab = cmv.age.values
    vc = pd.Series(lab).value_counts()
    ok = np.isin(lab, vc[vc >= 3].index)
    Xs, lab = Xv[:, ok], lab[ok]
    M = np.stack([Xs[:, lab == l].mean(1) for l in sorted(set(lab))], 1)
    keep = (M > 1).any(1) & (shared if only_v3c else True)
    L = np.log2(Xs[keep] + 1)
    g, sh = ens[keep], shared[keep]
    a, b = L[:, lab == "26 pcw"], L[:, lab != "26 pcw"]
    t, p = stats.ttest_ind(a, b, axis=1, equal_var=equal_var)
    p = np.nan_to_num(p, nan=1.0)
    sig = (np.minimum(1, p * L.shape[0]) <= 0.05) & (np.abs(a.mean(1) - b.mean(1)) >= 0.58)
    return dict(n_genes=len(set(g)), n_genes_with_v3c=len(set(g[sh])),
                up=len(set(g[sig & (t > 0)])), up_with_v3c=len(set(g[sig & (t > 0) & sh])),
                down=len(set(g[sig & (t < 0)])), down_with_v3c=len(set(g[sig & (t < 0) & sh])))


chk = [dict(version=vn, test="welch" if not ev else "pooled", genes="with_v3c" if ov else "all", **deg26(*V[vn], ev, ov))
       for vn in ["KEPT", "REPLACED"] for ev in [True, False] for ov in [False, True]]
pd.DataFrame(chk).to_csv(RES / "impact_replaced_deg_check.tsv", sep="\t", index=False)
print(pd.DataFrame(chk).to_string(), flush=True)


def conclusions(genes):
    S = {}
    for vn in V:
        s = set()
        for ls in ["age", "stage"]:
            labels, allg, deg = A[(vn, ls)]
            s |= {(ls, l, cat) for (l, cat, p, adj) in fuma_enrich(genes, allg, labels, deg) if adj <= 0.05}
        S[vn] = s
    return S


en = []
for sn, gs in SETS.items():
    S = conclusions(gs)
    en.append(dict(set=sn, n_genes=len(gs), n_sig_kept=len(S["KEPT"]), n_sig_replaced=len(S["REPLACED"]),
                   n_sig_removed=len(S["REMOVED"]), n_changed_vs_replaced=len(S["KEPT"] ^ S["REPLACED"]),
                   n_changed_vs_removed=len(S["KEPT"] ^ S["REMOVED"]),
                   changed_vs_replaced=";".join("|".join(x) for x in sorted(S["KEPT"] ^ S["REPLACED"])),
                   changed_vs_removed=";".join("|".join(x) for x in sorted(S["KEPT"] ^ S["REMOVED"]))))
pd.DataFrame(en).to_csv(RES / "impact_enrichment.tsv", sep="\t", index=False)
print(pd.DataFrame(en).to_string(), flush=True)

rnd = []
for r in range(200):
    gs = set(rng.choice(bgall, 100, replace=False))
    S = conclusions(gs)
    rnd.append(dict(draw=r, n_changed_vs_replaced=len(S["KEPT"] ^ S["REPLACED"]),
                    n_changed_vs_removed=len(S["KEPT"] ^ S["REMOVED"])))
pd.DataFrame(rnd).to_csv(RES / "impact_random.tsv", sep="\t", index=False)

hm = []
Hk, Hr = H[("KEPT", "age")], H[("REPLACED", "age")]
for sn, gs in SETS.items():
    g = [x for x in sorted(gs) if x in Hk.index and x in Hr.index]
    d26 = Hk.loc[g, "26 pcw"] - Hr.loc[g, "26 pcw"]
    hm.append(dict(set=sn, n=len(g), n_26pcw_change_gt1=int((d26.abs() > 1).sum()),
                   median_abs_change=float(d26.abs().median())))
pd.DataFrame(hm).to_csv(RES / "impact_heat.tsv", sep="\t", index=False, float_format="%.6f")
hg_ = []
for sn, gs in SETS.items():
    for x in sorted(gs):
        if x in Hk.index and x in Hr.index:
            hg_.append(dict(set=sn, ensembl_gene_id=x, heat_26pcw_kept=float(Hk.loc[x, "26 pcw"]),
                            heat_26pcw_replaced=float(Hr.loc[x, "26 pcw"])))
pd.DataFrame(hg_).to_csv(RES / "impact_heat_genes.tsv", sep="\t", index=False, float_format="%.6f")
# heat-map values at the late-fetal labels for the myelin and marker genes (figure)
rows = []
for s in ["MBP", "PLP1", "MOBP", "DCX", "SOX11", "APOC1"]:
    e = s2e[s]
    for vn in ["KEPT", "REPLACED"]:
        for l in H[(vn, "age")].columns:
            rows.append(dict(gene=s, version=vn, label=l, days=age_days(l), heat=float(H[(vn, "age")].loc[e, l])))
pd.DataFrame(rows).to_csv(RES / "impact_heat_markers.tsv", sep="\t", index=False, float_format="%.6f")


# ---------- B. peak periods ----------
def period_means(Xv, cmv):
    p = np.array([kang_period(a) for a in cmv.age])
    L = np.log2(Xv + 1)
    ps = sorted(set(p))
    return pd.DataFrame(np.stack([L[:, p == q].mean(1) for q in ps], 1), index=ens, columns=ps)


PM = {vn: period_means(*V[vn]) for vn in V}
pk = []
expressed = pd.Series(X.mean(1) >= 1, index=ens).groupby(level=0).first()
for sn, gs in list(SETS.items()) + [("ALL", None)]:
    g = sorted(set(expressed.index[expressed]) if gs is None else (gs & set(expressed.index[expressed])))
    for cmp in ["REPLACED", "REMOVED"]:
        a = PM["KEPT"].loc[g].groupby(level=0).first().idxmax(1)
        b = PM[cmp].loc[g].groupby(level=0).first().idxmax(1)
        pk.append(dict(set=sn, compare=cmp, n_genes=len(a), n_peak_change=int((a != b).sum())))
pd.DataFrame(pk).to_csv(RES / "impact_peak.tsv", sep="\t", index=False)
print(pd.DataFrame(pk).to_string(), flush=True)

# ---------- C. ABAData ----------
aba = pyreadr.read_r(str(D / "abadata" / "ABAData" / "data" / "dataset_5_stages.rda"))["dataset_5_stages"]
aba1 = aba[aba.age_category == 1]
sid = dict(zip(cm.structure_acronym, cm.structure_id))
AFF = ["A1C", "V1C", "DFC", "STC"]
CAL = ["ITC", "M1C"]
e2i = pd.Series(range(len(ens)), index=ens).groupby(level=0).first()


def prenatal_means(Xv, cmv):
    pre = np.array([age_days(a) < 266 for a in cmv.age])
    return {s: Xv[:, pre & (cmv.structure_id.values == s)].mean(1) for s in sorted(set(cmv.structure_id))
            if (pre & (cmv.structure_id.values == s)).any()}


PRE = {vn: prenatal_means(*V[vn]) for vn in V}
prov = []
for vn in ["KEPT", "REMOVED"]:
    for s in AFF + CAL:
        b = aba1[(aba1.structure == sid[s]) & aba1.ensembl_gene_id.isin(e2i.index)]
        mine = PRE[vn][sid[s]][e2i[b.ensembl_gene_id].values]
        sel = b.signal.values >= 1
        rel = np.abs(mine[sel] - b.signal.values[sel]) / b.signal.values[sel]
        prov.append(dict(version=vn, region=s, affected=s in AFF, n_genes=int(sel.sum()),
                         median_rel_diff=float(np.median(rel)), frac_within_1pct=float((rel < 0.01).mean()),
                         max_rel_diff=float(rel.max())))
pd.DataFrame(prov).to_csv(RES / "impact_abadata_provenance.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(prov).to_string(), flush=True)
chg = []
for s in AFF:
    k = PRE["KEPT"][sid[s]]
    expr = k >= 1
    for cmp in ["REMOVED", "REPLACED"]:
        o = PRE[cmp][sid[s]]
        lfc = np.log2((k + 1e-9) / (o + 1e-9))
        chg.append(dict(region=s, compare=cmp, n_expressed=int(expr.sum()),
                        n_gt_1p5fold=int((np.abs(lfc[expr]) > np.log2(1.5)).sum()),
                        MBP_kept=float(k[e2i["ENSG00000197971"]]), MBP_other=float(o[e2i["ENSG00000197971"]])))
pd.DataFrame(chg).to_csv(RES / "impact_abadata_changes.tsv", sep="\t", index=False, float_format="%.6f")
print(pd.DataFrame(chg).to_string(), flush=True)
