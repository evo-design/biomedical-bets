"""Gene-level changes after maturation phase transient reprogramming (GSE165177), compared with in vitro senescence
(GSE130727) and with a fibroblast age signature (GSE113957).

Inputs (fetch_data.sh): DATA/reprogramming-p53-state/dl/{geo,msigdb}/...
Outputs: results/summary.tsv, results/markers.tsv, results/pairs.tsv, results/intermediate_pairs.tsv,
         results/gene_deltas.tsv, results/senescence_markers.tsv, results/rho_by_day.tsv
Light work (about a minute, one core, under 2 GB).
"""
import gzip
import io
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
DL = DATA / "reprogramming-p53-state" / "dl"
G = DL / "geo"
SUMMARY = []


def rec(key, value):
    SUMMARY.append((key, value))
    print(f"{key}\t{value}", flush=True)


# ------------------------------------------------------------------ MPTR log2 RPM, merged on Ensembl gene ID
ANN = ["Probe", "Chromosome", "Start", "End", "Probe Strand", "Feature", "ID", "Description", "Feature Strand", "Type",
       "Feature Orientation", "Distance"]
parts = []
for f in ["GSE165177_Log2_RPM_Transient_reprogramming.txt.gz", "GSE165177_Log2_RPM_Transient_reprogramming_part2_170621.txt.gz"]:
    t = pd.read_csv(G / f, sep="\t", low_memory=False)
    assert list(t.columns[:12]) == ANN, f
    t = t[t["ID"].astype(str).str.startswith("ENSG") & ~t["ID"].duplicated(keep=False)].set_index("ID")
    parts.append(t)
annot = [c for c in ANN if c != "ID"]
sym = parts[0]["Feature"].astype(str)
X = parts[0].drop(columns=annot).join(parts[1].drop(columns=annot), how="inner")
sym = sym.reindex(X.index)
rec("mptr_samples", X.shape[1])
rec("mptr_genes", X.shape[0])

PAT = re.compile(r"^(O[123])_(transiently_reprogrammed|negative_control|failed_to_transiently_reprogram|"
                 r"transient_reprogramming_intermediate|negative_control_intermediate|"
                 r"failing_to_transiently_reprogram_intermediate)_(\d+)days_(exp[12])$")
key = {}
for c in X.columns:
    m = PAT.match(c)
    if m:
        key[m.groups()] = c
pairs = []
for (d, kind, day, e), c in sorted(key.items()):
    if kind == "transiently_reprogrammed":
        pairs.append(dict(donor=d, day=int(day), exp=e, tr=c, neg=key[(d, "negative_control", day, e)],
                          fail=key[(d, "failed_to_transiently_reprogram", day, e)]))
P = pd.DataFrame(pairs).sort_values(["donor", "exp", "day"]).reset_index(drop=True)
inter = []
for (d, kind, day, e), c in sorted(key.items()):
    if kind == "transient_reprogramming_intermediate":
        inter.append(dict(donor=d, day=int(day), exp=e, tr=c, neg=key[(d, "negative_control_intermediate", day, e)],
                          fail=key.get((d, "failing_to_transiently_reprogram_intermediate", day, e))))
I = pd.DataFrame(inter).sort_values(["donor", "exp", "day"]).reset_index(drop=True)
rec("n_pairs", len(P))
rec("n_donors", P.donor.nunique())
rec("n_pairs_with_failed", int(P.fail.notna().sum()))
rec("n_intermediate_pairs", len(I))
rec("days_min", int(P.day.min()))
rec("days_max", int(P.day.max()))

pid = [f"{r.donor}_{r.exp}_d{r.day}" for r in P.itertuples()]
D_t = pd.DataFrame({k: X[r.tr] - X[r.neg] for k, r in zip(pid, P.itertuples())})      # transient minus control
D_f = pd.DataFrame({k: X[r.fail] - X[r.neg] for k, r in zip(pid, P.itertuples())})    # failed minus control
D_tf = pd.DataFrame({k: X[r.tr] - X[r.fail] for k, r in zip(pid, P.itertuples())})    # transient minus failed
iid = [f"{r.donor}_{r.exp}_d{r.day}" for r in I.itertuples()]
D_i = pd.DataFrame({k: X[r.tr] - X[r.neg] for k, r in zip(iid, I.itertuples())})      # end of OSKM phase

# ------------------------------------------------------------------ eight senescence models (GSE130727 gene counts)
g2t = {}
for p in ["GPL16791", "GPL20301"]:
    gs = ti = None
    with gzip.open(G / f"GSE130727-{p}_series_matrix.txt.gz", "rt") as fh:
        for line in fh:
            q = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if q[0] == "!Sample_geo_accession":
                gs = q[1:]
            if q[0] == "!Sample_title":
                ti = q[1:]
    g2t.update(dict(zip(gs, ti)))
cnt = {}
with tarfile.open(G / "GSE130727_RAW.tar") as t:
    for m in sorted(t.getmembers(), key=lambda z: z.name):
        d = pd.read_csv(io.BytesIO(gzip.decompress(t.extractfile(m).read())), sep="\t", index_col=0).iloc[:, 0]
        cnt[g2t[m.name.split("_")[0]]] = d
C = pd.DataFrame(cnt).fillna(0)
C = C[C.index.astype(str).str.startswith("ENSG")]
C.index = C.index.str.replace(r"\.\d+$", "", regex=True)
C = C.groupby(level=0).sum()
cpm = C / C.sum(axis=0) * 1e6
lc = np.log2(cpm + 1)
MODELS = {  # senescent samples, control samples
    "WI-38 replicative": (["WI-38 Replicative Exhaustion 1", "WI-38 Replicative Exhaustion 2"],
                          ["WI-38 Proliferating Control 1", "WI-38 Proliferating Control 2"]),
    "WI-38 irradiation": (["WI-38 IR+ 1", "WI-38 IR+ 2"], ["WI-38 IR- 1", "WI-38 IR- 2"]),
    "WI-38 doxorubicin": (["WI-38 Dox+ 1", "WI-38 Dox+ 2", "WI-38 Dox+ 1 Repeat", "WI-38 Dox+ 2 Repeat"],
                          ["WI-38 Dox- 1", "WI-38 Dox- 2", "WI-38 Dox- 1 Repeat", "WI-38 Dox- 2 Repeat"]),
    "WI-38 RAS": (["WI-38 HRAS(G12v) 1", "WI-38 HRAS(G12v) 2"], ["WI-38 EV 1", "WI-38 EV 2"]),
    "IMR-90 replicative": (["IMR-90 PDL52 1", "IMR-90 PDL52 2"], ["IMR-90 PDL15 1", "IMR-90 PDL15 2"]),
    "IMR-90 irradiation": (["IMR-90 IR+ 1", "IMR-90 IR+ 2"], ["IMR-90 PDL15 1", "IMR-90 PDL15 2"]),
    "HUVEC irradiation": (["HUVEC IR+ 1", "HUVEC IR+ 2", "HUVEC IR+ 3"], ["HUVEC IR- 1", "HUVEC IR- 2", "HUVEC IR- 3"]),
    "HAEC irradiation": (["HAEC IR+ 1", "HAEC IR+ 2", "HAEC IR+ 3"], ["HAEC IR- 1", "HAEC IR- 2"]),
}
for k, (s, c) in MODELS.items():
    missing = [x for x in s + c if x not in lc.columns]
    assert not missing, (k, missing)
LFC = pd.DataFrame({k: lc[s].mean(axis=1) - lc[c].mean(axis=1) for k, (s, c) in MODELS.items()})
rec("sen_models", LFC.shape[1])
sen_expressed = (cpm > 1).sum(axis=1) >= 4
sen = LFC.mean(axis=1)                                   # consensus: mean log2 fold change over the eight models

# ------------------------------------------------------------------ gene-wise comparison with the consensus
neg_expr = X[list(P.neg)].mean(axis=1) > 0                # expressed in the negative controls (log2 RPM > 0)
common = X.index[neg_expr.values].intersection(sen.index[sen_expressed.reindex(sen.index).values])
rec("rho_genes", len(common))
s_c = sen[common]


def rho(v):
    return float(spearmanr(v[common], s_c).correlation)


rec("rho_transient", round(rho(D_t.mean(axis=1)), 4))
rec("rho_failed", round(rho(D_f.mean(axis=1)), 4))
rec("rho_transient_vs_failed", round(rho(D_tf.mean(axis=1)), 4))
rec("rho_intermediate", round(rho(D_i.mean(axis=1)), 4))
pp = [rho(D_t[c]) for c in D_t.columns]
pf = [rho(D_f[c]) for c in D_f.columns]
ptf = [rho(D_tf[c]) for c in D_tf.columns]
rec("rho_pairs_positive", int(sum(x > 0 for x in pp)))
rec("rho_pairs_median", round(float(np.median(pp)), 4))
rec("rho_pairs_failed_positive", int(sum(x > 0 for x in pf)))
rec("rho_pairs_tf_positive", int(sum(x > 0 for x in ptf)))
pint = [rho(D_i[c]) for c in D_i.columns]
rec("rho_pairs_intermediate_positive", int(sum(x > 0 for x in pint)))
rp = [dict(comparison=k, pair=c, rho=round(v, 4)) for k, cs, vs in
      [("transient", pid, pp), ("failed", pid, pf), ("transient_vs_failed", pid, ptf), ("intermediate", iid, pint)]
      for c, v in zip(cs, vs)]
pd.DataFrame(rp).to_csv(R / "rho_pairs.tsv", sep="\t", index=False)
days = []
for day in sorted(P.day.unique()):
    cs = [k for k, r in zip(pid, P.itertuples()) if r.day == day]
    days.append(dict(day=int(day), n_pairs=len(cs), rho=round(rho(D_t[cs].mean(axis=1)), 4)))
pd.DataFrame(days).to_csv(R / "rho_by_day.tsv", sep="\t", index=False)
gd = pd.DataFrame({"gene": sym[common].values, "transient_minus_control": D_t.mean(axis=1)[common].values,
                   "failed_minus_control": D_f.mean(axis=1)[common].values, "senescence_consensus": s_c.values},
                  index=common).round(4).sort_index()
gd.index.name = "ensembl"
gd.to_csv(R / "gene_deltas.tsv", sep="\t")

# ------------------------------------------------------------------ named genes, pair by pair
GENES = {
    "p53": ["CDKN1A", "GDF15", "MDM2", "RRM2B", "ZMAT3", "BTG2", "SESN2", "FAS", "TP53INP1", "TP53I3", "SESN1"],
    "proliferation": ["MKI67", "CCNB1", "TOP2A", "LMNB1"],
    "senescence": ["CDKN2A"],
    "sasp": ["IL6", "CXCL8", "IL1A", "MMP3"],
    "identity": ["ANPEP", "PRRX1", "THY1", "COL1A1"],
    "transgene": ["POU5F1", "SOX2", "NANOG", "LIN28A"],
}
s2e = {}
for e, s in sym.items():
    s2e.setdefault(s, []).append(e)
rows, prow, irow = [], [], []
for grp, gl in GENES.items():
    for g in gl:
        ids = s2e.get(g, [])
        assert len(ids) == 1, (g, ids)
        e = ids[0]
        t, f, tf, it = D_t.loc[e], D_f.loc[e], D_tf.loc[e], D_i.loc[e]
        rows.append(dict(group=grp, gene=g, ctrl_log2rpm=round(float(X.loc[e, list(P.neg)].mean()), 4),
                         tr_up=int((t > 0).sum()), tr_mean=round(float(t.mean()), 4),
                         fail_up=int((f > 0).sum()), fail_mean=round(float(f.mean()), 4),
                         tf_up=int((tf > 0).sum()), tf_mean=round(float(tf.mean()), 4),
                         tf_wilcoxon_p=float(wilcoxon(tf.values).pvalue),
                         inter_up=int((it > 0).sum()), inter_mean=round(float(it.mean()), 4),
                         sen_models_up=int((LFC.loc[e] > 0).sum()) if e in LFC.index else -1,
                         sen_mean=round(float(sen[e]), 4) if e in sen.index else float("nan")))
        for k in pid:
            prow.append(dict(gene=g, pair=k, transient=round(float(D_t.loc[e, k]), 4), failed=round(float(D_f.loc[e, k]), 4)))
        for k in iid:
            irow.append(dict(gene=g, pair=k, intermediate=round(float(D_i.loc[e, k]), 4)))
M = pd.DataFrame(rows)
M.to_csv(R / "markers.tsv", sep="\t", index=False)
pd.DataFrame(prow).to_csv(R / "pairs.tsv", sep="\t", index=False)
pd.DataFrame(irow).to_csv(R / "intermediate_pairs.tsv", sep="\t", index=False)
P.assign(pair=pid)[["pair", "donor", "exp", "day", "tr", "neg", "fail"]].to_csv(R / "pair_samples.tsv", sep="\t", index=False)
sm = []
for g in ["CDKN1A", "GDF15", "LMNB1", "CDKN2A", "MKI67", "IL6"]:
    e = s2e[g][0]
    for k in LFC.columns:
        sm.append(dict(gene=g, model=k, log2fc=round(float(LFC.loc[e, k]), 4)))
pd.DataFrame(sm).to_csv(R / "senescence_markers.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ age signature from 133 normal donors (GSE113957)
F = pd.read_csv(G / "GSE113957_fpkm.txt.gz", sep="\t").copy()
F["sym"] = F["Annotation/Divergence"].astype(str).str.split("|").str[0]
samp = list(F.columns[8:-1])
nonnormal = set()
for p in ["GPL16791", "GPL18573"]:
    tt = dd = None
    with gzip.open(G / f"GSE113957-{p}_series_matrix.txt.gz", "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                tt = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!Sample_characteristics_ch1") and "disease" in line:
                dd = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
    nonnormal |= {a for a, b in zip(tt, dd) if "Normal" not in b}
age = {}
for c in samp:
    if c in nonnormal or re.search(r"HGPS", c):
        continue
    m = re.match(r"^\d+_(\d+)(?:yr|YR|Yr|_|y)", c)
    if m:
        age[c] = int(m.group(1))
rec("age_donors", len(age))
rec("age_min", min(age.values()))
rec("age_max", max(age.values()))
Gf = F.groupby("sym")[list(age)].sum()
Gf = Gf[Gf.median(axis=1) >= 1]
L = np.log2(Gf + 1)
ages = np.array([age[c] for c in L.columns])
arho = L.apply(lambda r: spearmanr(r.values, ages).correlation, axis=1).sort_index(kind="stable")
up = arho.sort_values(ascending=False, kind="stable").index[:500]
dn = arho.sort_values(kind="stable").index[:500]


def by_symbol(v):
    s = pd.Series(v.values, index=sym.reindex(v.index).values)
    return s[~s.index.duplicated(keep=False)]


mptr_mean = X[list(P.tr) + list(P.neg)].mean(axis=1) >= 0
dts, dfs = by_symbol(D_t.mean(axis=1)[mptr_mean]), by_symbol(D_f.mean(axis=1)[mptr_mean])


def rejuv(d, gu, gd):
    u = [g for g in gu if g in d.index]
    v = [g for g in gd if g in d.index]
    return float(np.concatenate([-d[u].values, d[v].values]).mean()), len(u) + len(v)


rj_t, n_age = rejuv(dts, up, dn)
rj_f, _ = rejuv(dfs, up, dn)
rec("age_genes_used", n_age)
rec("rejuv_transient", round(rj_t, 4))
rec("rejuv_failed", round(rj_f, 4))
hall = {}
for line in open(DL / "msigdb" / "h.all.v2024.1.Hs.symbols.gmt"):
    p = line.rstrip("\n").split("\t")
    hall[p[0]] = set(p[2:])
prolif = hall["HALLMARK_E2F_TARGETS"] | hall["HALLMARK_G2M_CHECKPOINT"]
e2s = sym[~sym.index.duplicated()]
for lab, thr, k in [("strict", 1.0, 6), ("loose", 0.5, 4)]:
    su = set(e2s.reindex(LFC.index[(LFC > thr).sum(axis=1) >= k]).dropna())
    sd = set(e2s.reindex(LFC.index[(LFC < -thr).sum(axis=1) >= k]).dropna())
    rem = su | sd | prolif
    r2, n2 = rejuv(dts, [g for g in up if g not in rem], [g for g in dn if g not in rem])
    rec(f"rejuv_retained_{lab}", round(r2 / rj_t, 4))
    rec(f"rejuv_removed_{lab}", n_age - n2)
    rec(f"sen_set_{lab}", len(su | sd))
rec("prolif_genes", len(prolif))

pd.DataFrame(SUMMARY, columns=["key", "value"]).to_csv(R / "summary.tsv", sep="\t", index=False)
print("done")
