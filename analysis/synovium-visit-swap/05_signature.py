"""Which visit labels are right? An external treatment signature, learned without GSE198520.

1. From five serial synovial-biopsy microarray cohorts (rituximab GSE24742, tocilizumab and methotrexate GSE45867,
   abatacept GSE172188, infliximab GSE57376), per-gene paired t statistics of second-minus-first biopsy, converted
   to z and combined by Stouffer's method (weights sqrt(pairs)). The signature is the 100 most increased and 100 most
   decreased genes whose sign agrees in at least 4 of 5 cohorts. Score of a pair = mean change of up genes minus mean
   change of down genes; a positive score orients the pair correctly.
2. Positive control A: leave one cohort out (signature from the other four, agreement in at least 3 of 4) and
   score the held-out pairs.
3. Positive control B: R4RA week-0 and week-16 RNA-seq pairs (45 patients; salmon on the first 3 million reads).
4. GSE198520: score every donor's post-minus-pre change as labeled in each table (deposited and NCBI).
Writes results/signature_*.tsv and results/signature.json.
"""
import csv
import gzip
import io
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import DATA, RES, deposited, ncbi, salmon_genes, series_meta, tx2sym

D = DATA / "ext"


def read_series(gse):
    meta, rows, header, intable = {}, [], None, False
    with gzip.open(D / f"{gse}_series_matrix.txt.gz", "rt", errors="replace") as f:
        for line in f:
            a = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
            if not a:
                continue
            if a[0] == "!series_matrix_table_begin":
                intable = True
                continue
            if a[0] == "!series_matrix_table_end":
                break
            if intable:
                if header is None:
                    header = a
                else:
                    rows.append(a)
            elif a[0].startswith("!Sample_"):
                k = a[0]
                if k == "!Sample_characteristics_ch1":
                    k = k + ":" + a[1].split(": ")[0]
                    a = [a[0]] + [v.partition(": ")[2] for v in a[1:]]
                meta.setdefault(k, a[1:])
    m = pd.DataFrame(meta)
    m.index = m["!Sample_geo_accession"]
    x = pd.DataFrame([r[1:] for r in rows], index=[r[0] for r in rows], columns=header[1:])
    return m, x.replace({"": np.nan, "null": np.nan}).astype(float)


def annot(gpl):
    with gzip.open(D / f"{gpl}.annot.gz", "rt", errors="replace") as f:
        lines = f.readlines()
    i = next(k for k, s in enumerate(lines) if s.startswith("ID\t"))
    j = next((k for k, s in enumerate(lines) if s.startswith("!platform_table_end")), len(lines))
    s = pd.read_csv(io.StringIO("".join(lines[i:j])), sep="\t", dtype=str).set_index("ID")["Gene symbol"].dropna()
    return s[~s.str.contains("///")]


def to_gene(x, sym):
    """Probe values to genes: log2 if the values look unlogged (99th percentile > 50), then the probe with the
    highest mean per symbol."""
    if np.nanpercentile(x.values, 99) > 50:
        x = np.log2(x.clip(lower=1))
    x = x.loc[x.index.intersection(sym.index)]
    x = x.assign(_sym=sym.loc[x.index].values, _mean=x.mean(axis=1))
    x = x.sort_values("_mean", ascending=False, kind="mergesort").drop_duplicates("_sym")
    return x.drop(columns="_mean").set_index("_sym")


cohorts, info = {}, {}
m, x = read_series("GSE24742")
g = to_gene(x, annot("GPL570"))
t = m["!Sample_title"].str.extract(r"(RTX\d+) (T0|T12)")
pre = {p: s for s, (p, v) in t.iterrows() if v == "T0"}
post = {p: s for s, (p, v) in t.iterrows() if v == "T12"}
P = sorted(set(pre) & set(post))
cohorts["Rituximab"] = pd.DataFrame({p: g[post[p]] - g[pre[p]] for p in P})
info["Rituximab"] = dict(gse="GSE24742", weeks="0 and 12")

m, x = read_series("GSE45867")
g = to_gene(x, annot("GPL570"))
t = m["!Sample_title"].str.extract(r"(prior|after) to (Tocilizumab|Methotrexate) therapy, repl (\d+)")
for drug in ["Tocilizumab", "Methotrexate"]:
    sub = t[t[1] == drug]
    pre = {r[2]: s for s, r in sub.iterrows() if r[0] == "prior"}
    post = {r[2]: s for s, r in sub.iterrows() if r[0] == "after"}
    P = sorted(set(pre) & set(post), key=int)
    for p in P:
        for k in ["!Sample_characteristics_ch1:gender", "!Sample_characteristics_ch1:age"]:
            assert m.loc[pre[p], k] == m.loc[post[p], k], (drug, p, k)
    cohorts[drug] = pd.DataFrame({p: g[post[p]] - g[pre[p]] for p in P})
    info[drug] = dict(gse="GSE45867", weeks="0 and 12")

m, x = read_series("GSE172188")
g = to_gene(x, annot("GPL570"))
t = m["!Sample_title"].str.extract(r"W(0|16) patient (\d+)")
pre = {r[1]: s for s, r in t.iterrows() if r[0] == "0"}
post = {r[1]: s for s, r in t.iterrows() if r[0] == "16"}
P = sorted(set(pre) & set(post), key=int)
cohorts["Abatacept"] = pd.DataFrame({p: g[post[p]] - g[pre[p]] for p in P})
info["Abatacept"] = dict(gse="GSE172188", weeks="0 and 16")

m, x = read_series("GSE57376")
g = to_gene(x, annot("GPL13158"))
t = m["!Sample_title"].str.extract(r"^B\d+_(RA|PsA|Ps)_(\d+)_([A-Za-z]+)_wk(\d+)$")
t.columns = ["dis", "pid", "site", "wk"]
t = t[(t.site == "knee") & t.dis.isin(["RA", "PsA"])]
pairs = {}
for pid, sub in t.groupby("pid"):
    a, b = list(sub.index[sub.wk == "0"]), list(sub.index[sub.wk == "10"])
    if a and b:
        pairs[pid] = g[b].mean(axis=1) - g[a].mean(axis=1)
cohorts["Infliximab"] = pd.DataFrame(pairs)
info["Infliximab"] = dict(gse="GSE57376", weeks="0 and 10",
                          diseases=t[t.pid.isin(pairs)].groupby("pid").dis.first().value_counts().to_dict())
names = ["Rituximab", "Tocilizumab", "Methotrexate", "Abatacept", "Infliximab"]
for c in names:
    info[c]["pairs"] = int(cohorts[c].shape[1])
universe = sorted(set.intersection(*[set(cohorts[c].dropna().index) for c in names]))


def zstat(c):
    d = cohorts[c].loc[universe]
    n = d.shape[1]
    tt = d.mean(axis=1) / (d.std(axis=1, ddof=1) / np.sqrt(n))
    return pd.Series(stats.norm.ppf(np.clip(stats.t.cdf(tt, n - 1), 1e-15, 1 - 1e-15)), index=universe), n


Z, N = {}, {}
for c in names:
    Z[c], N[c] = zstat(c)
Zdf = pd.DataFrame(Z)


def derive(use, min_agree, k=100):
    w = np.sqrt(np.array([N[c] for c in use], float))
    comb = (Zdf[use] * w).sum(axis=1) / np.sqrt((w ** 2).sum())
    up = comb[(comb > 0) & ((Zdf[use] > 0).sum(axis=1) >= min_agree)].sort_values(ascending=False, kind="mergesort").index[:k]
    dn = comb[(comb < 0) & ((Zdf[use] < 0).sum(axis=1) >= min_agree)].sort_values(kind="mergesort").index[:k]
    return list(up), list(dn), comb


def score(diffs, up, dn):
    up = [u for u in up if u in diffs.index]
    dn = [u for u in dn if u in diffs.index]
    return diffs.loc[up].mean() - diffs.loc[dn].mean()


up, dn, comb = derive(names, 4)
sig = pd.DataFrame({"gene": up + dn, "direction": ["up"] * len(up) + ["down"] * len(dn)})
sig["stouffer_z"] = comb.loc[sig.gene].values
for c in names:
    sig[f"z_{c}"] = Zdf.loc[sig.gene, c].values
sig.to_csv(RES / "signature_genes.tsv", sep="\t", index=False, float_format="%.6g")
out = {"cohorts": info, "universe_genes": len(universe), "n_up": len(up), "n_down": len(dn),
       "top_down": dn[:10], "top_up": up[:10]}

# positive control A: leave one cohort out
rows = []
for c in names:
    u, d, _ = derive([x for x in names if x != c], 3)
    for p, v in score(cohorts[c], u, d).items():
        rows.append(dict(cohort=c, pair=str(p), score=v))
loco = pd.DataFrame(rows)
loco.to_csv(RES / "signature_loco.tsv", sep="\t", index=False, float_format="%.6g")
k, n = int((loco.score > 0).sum()), len(loco)
out["loco_correct"], out["loco_pairs"] = k, n
out["loco_binomP"] = float(stats.binomtest(k, n, 0.5).pvalue)
out["loco_by_cohort"] = {c: f"{int((s.score > 0).sum())}/{len(s)}" for c, s in loco.groupby("cohort", sort=False)}
# Tocilizumab and methotrexate are two arms of one series (GSE45867): hold out both together, learning the signature
# from the other three cohorts with agreement in at least 2 of 3 (all but one, as above)
u, d, _ = derive(["Rituximab", "Abatacept", "Infliximab"], 2)
ls = pd.concat([score(cohorts[c], u, d) for c in ["Tocilizumab", "Methotrexate"]])
lsso = loco[~loco.cohort.isin(["Tocilizumab", "Methotrexate"])].score.tolist() + ls.tolist()
k2 = int((np.array(lsso) > 0).sum())
out["loso_gse45867_correct"], out["loso_gse45867_pairs"] = int((ls > 0).sum()), int(len(ls))
out["loso_correct"], out["loso_pairs"] = k2, len(lsso)
out["loso_binomP"] = float(stats.binomtest(k2, len(lsso), 0.5).pvalue)

# positive control B: R4RA RNA-seq pairs
rr = pd.read_table(RES / "runs_r4ra.tsv")
att = pd.read_table(DATA / "r4ra" / "r4ra_sample_attrs.tsv").set_index("run_accession")
t2s = tx2sym()
X, mp = salmon_genes(list(rr.run_accession), t2s)
cpm = X / X.sum(axis=0) * 1e6
lg = np.log2(1 + cpm)
keep = cpm.mean(axis=1) >= 1
u = [x for x in up if x in keep.index and keep[x]]
d = [x for x in dn if x in keep.index and keep[x]]
rows = []
for p, sub in rr.groupby("patient"):
    w0 = sub.run_accession[sub.week == "week0"].iloc[0]
    w16 = sub.run_accession[sub.week == "week16"].iloc[0]
    if not (str(att.loc[w0, "visit"]) == "0" and str(att.loc[w16, "visit"]) == "16"):
        raise RuntimeError(f"{p}: sample attribute visit disagrees with the file name")
    diff = lg[w16] - lg[w0]
    rows.append(dict(patient=p, response=att.loc[w0, "response"], score=diff.loc[u].mean() - diff.loc[d].mean()))
r4 = pd.DataFrame(rows)
r4.to_csv(RES / "signature_r4ra.tsv", sep="\t", index=False, float_format="%.6g")
k, n = int((r4.score > 0).sum()), len(r4)
out["r4ra_correct"], out["r4ra_pairs"] = k, n
out["r4ra_binomP"] = float(stats.binomtest(k, n, 0.5).pvalue)
out["r4ra_by_response"] = {r: [int((s.score > 0).sum()), int(len(s))] for r, s in r4.groupby("response")}
out["r4ra_genes_up_down"] = [len(u), len(d)]
out["r4ra_mapping_pct_median"] = float(np.median([v[1] for v in mp.values()]))

# GSE198520, as labeled in each table
meta = series_meta()
rows = []
for tname, tab in [("deposited", deposited(meta)), ("ncbi", ncbi())]:
    cpm = tab / tab.sum(axis=0) * 1e6
    lg = np.log2(1 + cpm)
    keep = cpm.mean(axis=1) >= 1
    u = [x for x in up if x in tab.index and keep.get(x, False)]
    d = [x for x in dn if x in tab.index and keep.get(x, False)]
    out[f"gse_{tname}_genes_up_down"] = [len(u), len(d)]
    m = meta.loc[tab.columns]
    for donor, sub in m.groupby("donor"):
        if set(sub.visit) != {"pre", "post"}:
            continue
        diff = lg[sub.index[sub.visit == "post"][0]] - lg[sub.index[sub.visit == "pre"][0]]
        rows.append(dict(table=tname, donor=donor, status=sub.status.iloc[0],
                         score=diff.loc[u].mean() - diff.loc[d].mean()))
gs = pd.DataFrame(rows)
gs.to_csv(RES / "signature_gse198520.tsv", sep="\t", index=False, float_format="%.6g")
# a positive score as labeled in the deposited table, or a negative one as labeled in the NCBI table, means the
# signature agrees with the deposited labels
for tname, s in gs.groupby("table"):
    for grp, ss in list(s.groupby("status")) + [("all", s)]:
        pos = int((ss.score > 0).sum())
        agree_dep = pos if tname == "deposited" else len(ss) - pos
        out[f"gse_{tname}_{grp}"] = {"n": int(len(ss)), "agree_deposited": agree_dep, "agree_ncbi": int(len(ss) - agree_dep),
                                     "signP": float(stats.binomtest(pos, len(ss), 0.5).pvalue)}
json.dump(out, open(RES / "signature.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
