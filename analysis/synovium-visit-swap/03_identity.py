"""Compare the deposited GSE198520 count matrix with NCBI's recount of the same reads.

1. Nearest profile: for each NCBI-counted GSM, the Pearson correlation of gene-centered log2(1 + CPM) with every
   deposited column, on genes with more than 1,000 counts in both tables. Is the best match the same GSM (nominal)
   or the same donor's other visit (opposite)? Robustness, with the same best-of-92 test: Spearman, all genes counted
   in both, no centering.
2. Change vectors: per donor with both visits in both tables, correlation of post-minus-pre log2(1 + CPM) between
   the two tables.
3. Library sizes: deposited column totals against ENA read counts of the run with the same or the opposite title.
4. Consequence: a five-gene lymphoid chemokine score (CXCL13, CCL19, CCL21, CCR7, CXCR5; mean within-gene
   percentile rank of log2 CPM) before and after treatment in good responders, as each table labels the visits.
Writes results/identity_*.tsv and results/identity.json.
"""
import hashlib
import json
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from scipy import stats

from common import DATA, RES, deposited, logcpm, ncbi, series_meta

# input digests
rows = []
for p in sorted(DATA.rglob("*")):
    if p.is_file() and not any(x.startswith("salmon") for x in p.parts) and ".part" not in p.name and p.suffix != ".log":
        rows.append((str(p.relative_to(DATA)), hashlib.sha256(p.read_bytes()).hexdigest()))
pd.DataFrame(rows, columns=["file", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)

meta = series_meta()
dep = deposited(meta)
nc = ncbi()
S = list(nc.columns)                       # 91 GSMs with NCBI counts
missing = sorted(set(meta.index) - set(S))
shared = dep.index.intersection(nc.index)
A = dep.loc[shared].T                      # 92 x genes
N = nc.loc[shared, S].T                    # 91 x genes
out = {"n_samples_deposited": int(dep.shape[1]), "n_samples_ncbi": len(S), "n_donors": int(meta.donor.nunique()),
       "ncbi_missing_title": list(meta.loc[missing, "title"]), "n_shared_symbols": int(len(shared))}


def opposite(g):
    o = meta.index[(meta.donor == meta.loc[g, "donor"]) & (meta.index != g)]
    return o[0] if len(o) else None


def corr_block(a, b):
    """Pearson correlation between rows of a (n x g) and rows of b (m x g)."""
    a = (a - a.mean(axis=1).values[:, None]) / a.std(axis=1, ddof=1).values[:, None]
    b = (b - b.mean(axis=1).values[:, None]) / b.std(axis=1, ddof=1).values[:, None]
    return pd.DataFrame(a.values @ b.values.T / (a.shape[1] - 1), index=a.index, columns=b.index)


def nearest(R):
    rows = []
    for g in R.index:
        r = R.loc[g].sort_values(ascending=False)
        opp = opposite(g)
        rows.append(dict(gsm=g, title=meta.loc[g, "title"], status=meta.loc[g, "status"], nearest=r.index[0],
                         nearest_title=meta.loc[r.index[0], "title"], r_nominal=R.loc[g, g],
                         r_opposite=R.loc[g, opp] if opp else np.nan, r_second=r.iloc[1],
                         nearest_is_opposite=bool(r.index[0] == opp), nearest_is_nominal=bool(r.index[0] == g)))
    df = pd.DataFrame(rows)
    df["margin"] = df.r_opposite - df.r_second
    return df


# 1. nearest profile (main: centered Pearson on genes > 1,000 counts in both tables)
sel = shared[(A.loc[S].sum() > 1000).values & (N.sum() > 1000).values]
la, ln = logcpm(A, 0)[sel], logcpm(N, 0)[sel]
ca, cn = la - la.mean(), ln - ln.mean()
best = nearest(corr_block(cn, ca))
best.to_csv(RES / "identity_nearest.tsv", sep="\t", index=False, float_format="%.6g")
out["genes_main"] = int(len(sel))
out["nearest_opposite"] = int(best.nearest_is_opposite.sum())
out["nearest_nominal"] = int(best.nearest_is_nominal.sum())
out["median_r_opposite"] = float(best.r_opposite.median())
out["median_r_nominal"] = float(best.r_nominal.median())
out["min_margin"] = float(best.loc[best.nearest_is_opposite, "margin"].min())
# robustness variants
rs = corr_block(cn.rank(axis=1), ca.rank(axis=1))
out["spearman_nearest_opposite"] = int(nearest(rs).nearest_is_opposite.sum())
keep = (A.loc[S].sum() > 0).values & (N.sum() > 0).values
la2, ln2 = logcpm(A, 0).loc[:, keep], logcpm(N, 0).loc[:, keep]
out["genes_allcounted"] = int(keep.sum())
out["allgenes_nearest_opposite"] = int(nearest(corr_block(ln2 - ln2.mean(), la2 - la2.mean())).nearest_is_opposite.sum())
R3 = corr_block(ln, la)
out["uncentred_nearest_opposite"] = int(nearest(R3).nearest_is_opposite.sum())   # best of all 92 columns
out["uncentred_opposite_beats_nominal"] = int(sum(R3.loc[g, opposite(g)] > R3.loc[g, g] for g in R3.index if opposite(g)))
# within each table, how often is a sample's nearest other sample the same donor? (context for r ~ 0.9)
for name, c in [("deposited", ca), ("ncbi", cn)]:
    w = corr_block(c, c).values.copy()
    np.fill_diagonal(w, -np.inf)
    W = pd.DataFrame(w, index=c.index, columns=c.index)
    out[f"within_{name}_nearest_same_donor"] = int(sum(meta.loc[W.loc[g].idxmax(), "donor"] == meta.loc[g, "donor"] for g in W.index))
    out[f"within_{name}_n"] = int(len(W))

# 2. change vectors
z = meta.loc[S]
dd = z.groupby("donor").visit.nunique()
ids = sorted(dd[dd == 2].index)
pre = pd.Series({d: z.index[(z.donor == d) & (z.visit == "pre")][0] for d in ids})
post = pd.Series({d: z.index[(z.donor == d) & (z.visit == "post")][0] for d in ids})
dA = la.loc[post.values].values - la.loc[pre.values].values
dN = ln.loc[post.values].values - ln.loc[pre.values].values
cv = pd.DataFrame(dict(donor=ids, status=meta.loc[pre.values, "status"].values,
                       r=[np.corrcoef(dA[i], dN[i])[0, 1] for i in range(len(ids))]))
cv.to_csv(RES / "identity_change_vectors.tsv", sep="\t", index=False, float_format="%.6g")
out["cv_pairs"] = len(ids)
out["cv_negative"] = int((cv.r < 0).sum())
out["cv_median"] = float(cv.r.median())
out["cv_min"] = float(cv.r.min())
out["cv_max"] = float(cv.r.max())

# 3. library sizes against ENA read counts
ena = pd.read_table(DATA / "ena" / "PRJNA815686_runs.tsv").set_index("sample_title")
assert len(ena) == 92 and set(ena.index) == set(meta.title)
lib = pd.DataFrame(dict(title=meta.title, donor=meta.donor, visit=meta.visit, dep_total=dep.sum().values))
lib["ena_same"] = ena.read_count.reindex(lib.title).values
lib["ena_opposite"] = [ena.read_count[t.rsplit("_", 1)[0] + ("_post" if t.endswith("_pre") else "_pre")] for t in lib.title]
lib["ncbi_total"] = nc.sum().reindex(lib.index).values
lib.to_csv(RES / "identity_libsize.tsv", sep="\t", index_label="gsm")
out["lib_rho_same"] = float(stats.spearmanr(np.log(lib.dep_total), np.log(lib.ena_same)).statistic)
out["lib_rho_opposite"] = float(stats.spearmanr(np.log(lib.dep_total), np.log(lib.ena_opposite)).statistic)
ok = lib.ncbi_total.notna()
out["lib_rho_ncbi_same"] = float(stats.spearmanr(np.log(lib.ncbi_total[ok]), np.log(lib.ena_same[ok])).statistic)
w = lib.pivot(index="donor", columns="visit")
d_dep = np.log(w.dep_total["post"]) - np.log(w.dep_total["pre"])
d_ena = np.log(w.ena_same["post"]) - np.log(w.ena_same["pre"])
out["lib_change_rho_as_labelled"] = float(stats.spearmanr(d_dep, d_ena).statistic)
out["lib_change_rho_swapped"] = float(stats.spearmanr(d_dep, -d_ena).statistic)
out["lib_change_donors"] = int(len(d_dep))
pd.DataFrame(dict(d_log_dep=d_dep, d_log_ena=d_ena)).to_csv(RES / "identity_libsize_change.tsv", sep="\t", float_format="%.6g")

# 3b. names: SRA original file names and sample titles against GEO titles and deposited column names
recs = []
for fn in sorted((DATA / "ena").glob("sra_experiments_*.xml")):
    for pk in ET.parse(fn).getroot().findall("EXPERIMENT_PACKAGE"):
        for run in pk.find("RUN_SET").findall("RUN"):
            orig = [f for f in run.iter("SRAFile") if f.get("supertype") == "Original"]
            mem = run.find(".//Member")
            recs.append(dict(run=run.get("accession"), gsm=mem.get("sample_name"), sra_title=mem.get("sample_title"),
                             orig=orig[0].get("filename") if len(orig) == 1 else None))
sra = pd.DataFrame(recs)
sra["geo_title"] = sra.gsm.map(meta.title)
dep_cols = set(pd.read_table(DATA / "geo" / "GSE198520" / "GSE198520_Raw_gene_count_matrix.txt.gz", nrows=0).columns[1:])
out["sra_runs"] = int(len(sra))
out["sra_title_eq_geo_title"] = int((sra.sra_title == sra.geo_title).sum())
out["sra_file_eq_geo_title_bx"] = int((sra.orig == sra.geo_title + "_bx.fq.gz").sum())
out["sra_file_stem_is_deposited_column"] = int(sra.orig.str.replace(".fq.gz", "", regex=False).isin(dep_cols).sum())

# 4. lymphoid chemokine score in good responders, as labeled in each table
genes5 = ["CXCL13", "CCL19", "CCL21", "CCR7", "CXCR5"]
rows = []
for tab, X, samples in [("deposited", A, list(meta.index)), ("ncbi", N, S)]:
    sc = logcpm(X, 0).loc[samples, genes5].rank(pct=True).mean(axis=1)
    for d in ids:
        rows.append(dict(table=tab, donor=d, status=meta.loc[pre[d], "status"], pre=sc[pre[d]], post=sc[post[d]]))
ly = pd.DataFrame(rows)
ly["change"] = ly.post - ly.pre
ly.to_csv(RES / "identity_lymphoid.tsv", sep="\t", index=False, float_format="%.6g")
for tab in ["deposited", "ncbi"]:
    g = ly[(ly.table == tab) & (ly.status == "Responder")]
    fall, rise = int((g.change < 0).sum()), int((g.change > 0).sum())
    out[f"lymph_{tab}_good_n"] = int(len(g))
    out[f"lymph_{tab}_good_fall"] = fall
    out[f"lymph_{tab}_good_rise"] = rise
    out[f"lymph_{tab}_good_signP"] = float(stats.binomtest(max(fall, rise), fall + rise, 0.5).pvalue)
# 5. exploratory: change in cell-type gene scores against change in DAS28, under each table's labels
# (counts per million over each table's own full gene set, unlike the shared-symbol matching above; delta das28 is
# recorded on the baseline row as week-12 minus baseline DAS28)
sets = {"myeloid": "CD14 CSF1R FCGR3A FCER1G TYROBP C1QA CD163 LST1".split(),
        "T": "CD2 CD3D CD3E CD3G CD247 CD6".split(), "B": "CD19 CD79A MS4A1 BANK1 CD22".split()}
ddas = pd.to_numeric(meta.loc[pre.values, "delta das28"], errors="coerce").values
for tab, X in [("deposited", dep[S]), ("ncbi", nc.loc[:, S])]:
    L = np.log2(1 + X / X.sum() * 1e6)
    for nm, gs in sets.items():
        sc = L.loc[[g for g in gs if g in L.index]].T.rank(pct=True).mean(axis=1)
        ch = sc[post.values].values - sc[pre.values].values
        out[f"das_{nm}_{tab}_rho"] = float(stats.spearmanr(ch, ddas, nan_policy="omit").statistic)
out["das_n"] = int(np.isfinite(ddas).sum())
out["status_counts_donors"] = meta.drop_duplicates("donor").status.value_counts().to_dict()
json.dump(out, open(RES / "identity.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
