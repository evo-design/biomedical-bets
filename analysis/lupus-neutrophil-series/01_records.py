"""Record-level checks from the GEO files (no reads needed).

GSE293224: sample titles against the characteristics field, library names and batch; adult group sizes under each
labelling; an interferon score per sample (mean z of log2 CPM over ten interferon-stimulated genes) as an independent
check of which label is right; whole-transcriptome correlation of the three conflicting samples with each adult group.
GSE261866: element-wise comparison of every pair of deposited count vectors.
GSE261866 vs GSE326777: correlation of every cross-series pair of samples (log2 CPM).
Live records: last-update dates and titles of the affected records as downloaded (DL/live, DL/ACCESS_DATE).
Writes results/gse293224_samples.tsv, results/gse261866_vs_gse326777_counts.tsv, results/records.json.
"""
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DL, RES, live_record, series_matrix

out = {}
# ------------------------------------------------------------------ GSE293224 labels
m = series_matrix("GSE293224")
m["library"] = m.description1.str.replace("Library name: ", "", regex=False)
m["title_group"] = np.where(m.title.str.contains("SLE"), "SLE", "HC")
m["char_group"] = np.where(m.genotype.str.contains("SLE"), "SLE", "HC")
m["age"] = np.where(m.title.str.contains("adult"), "adult", "paediatric")
assert (m.age == np.where(m.genotype.str.contains("Adult"), "adult", "paediatric")).all()
conf = m[m.title_group != m.char_group]
out["gse293224_samples"] = len(m)
out["gse293224_conflicts"] = conf[["gsm", "title", "genotype", "batch", "library"]].values.tolist()
out["gse293224_n_conflicts"] = len(conf)
out["gse293224_n_conflicts_title_SLE_char_HC"] = int(((m.title_group == "SLE") & (m.char_group == "HC")).sum())
out["gse293224_n_conflicts_title_HC_char_SLE"] = int(((m.title_group == "HC") & (m.char_group == "SLE")).sum())
ad = m[m.age == "adult"]
out["adult_title_counts"] = ad.title_group.value_counts().to_dict()
out["adult_char_counts"] = ad.char_group.value_counts().to_dict()
out["adult_title_by_batch"] = {f"{a}|{b}": int(v) for (a, b), v in ad.groupby(["title_group", "batch"]).size().items()}
out["adult_char_by_batch"] = {f"{a}|{b}": int(v) for (a, b), v in ad.groupby(["char_group", "batch"]).size().items()}
out["paed_char_counts"] = m[m.age == "paediatric"].char_group.value_counts().to_dict()

# interferon score and correlations from the deposited raw counts
C = pd.read_csv(DL / "geo" / "GSE293224_Grace_counts_raw.csv.gz", index_col=0).groupby(level=0).sum()
assert set(C.columns) == set(m.library), "count columns do not match library names"
cpm = C / C.sum() * 1e6
L = np.log2(cpm + 1)
ISG = ["IFI27", "IFI44L", "IFI44", "ISG15", "RSAD2", "MX1", "OAS1", "IFIT1", "SIGLEC1", "IFI6"]
assert all(g in L.index for g in ISG)
Z = L.loc[ISG].sub(L.loc[ISG].mean(axis=1), axis=0).div(L.loc[ISG].std(axis=1), axis=0)
m["ifn_score"] = Z.mean().reindex(m.library).values
cs = m[(m.title_group == "SLE") & (m.char_group == "SLE")]
ch = m[(m.title_group == "HC") & (m.char_group == "HC")]
out["ifn_posctrl_n_sle"], out["ifn_posctrl_n_hc"] = len(cs), len(ch)
out["ifn_posctrl_median_sle"], out["ifn_posctrl_median_hc"] = float(cs.ifn_score.median()), float(ch.ifn_score.median())
out["ifn_posctrl_p_one_sided"] = float(stats.mannwhitneyu(cs.ifn_score, ch.ifn_score, alternative="greater").pvalue)
out["ifn_conflicts"] = dict(zip(conf.library, m.set_index("gsm").loc[conf.gsm, "ifn_score"].round(3)))
out["ifn_conflicts_all_below_sle_median"] = bool((m.set_index("gsm").loc[conf.gsm, "ifn_score"] < cs.ifn_score.median()).all())


def hedges_g(x, y):
    nx, ny = len(x), len(y)
    sp = np.sqrt(((nx - 1) * x.var(ddof=1) + (ny - 1) * y.var(ddof=1)) / (nx + ny - 2))
    return float((x.mean() - y.mean()) / sp * (1 - 3 / (4 * (nx + ny) - 9)))


ad = m[m.age == "adult"]
out["ifn_adult_g_title"] = hedges_g(ad[ad.title_group == "SLE"].ifn_score, ad[ad.title_group == "HC"].ifn_score)
out["ifn_adult_g_char"] = hedges_g(ad[ad.char_group == "SLE"].ifn_score, ad[ad.char_group == "HC"].ifn_score)

keep = cpm.mean(axis=1) >= 1
R = pd.DataFrame(np.corrcoef(L[keep].T.values), index=L.columns, columns=L.columns)
lib = m.set_index("library")
thai_hc = lib[(lib.age == "adult") & (lib.char_group == "HC") & (lib.batch == "Thailand")].index
uk_sle = lib[(lib.age == "adult") & (lib.char_group == "SLE")].index
out["corr_conflicts"] = {u: {"mean_r_thai_adult_hc": float(R.loc[u, thai_hc].mean()),
                             "mean_r_uk_adult_sle": float(R.loc[u, uk_sle].mean())} for u in conf.library}
iu = [(a, b, R.loc[a, b]) for a, b in itertools.combinations(R.index, 2)]
iu.sort(key=lambda x: -x[2])
out["gse293224_top_pair_r"] = [iu[0][0], iu[0][1], float(iu[0][2])]
m.drop(columns=[c for c in m.columns if c.startswith("description")]).to_csv(RES / "gse293224_samples.tsv", sep="\t",
                                                                               index=False)

# ------------------------------------------------------------------ GSE261866 duplicate count vectors
m2 = series_matrix("GSE261866")
a = pd.read_csv(DL / "geo" / "GSE261866_gene_counts.txt.gz", sep="\t", index_col=0)
a.columns = [str(x) for x in a.columns]
lib2title = dict(zip(m2.description1, m2.title))
assert set(a.columns) == set(lib2title)
ident = [(x, y) for x, y in itertools.combinations(a.columns, 2) if (a[x] == a[y]).all()]
out["gse261866_identical_pairs"] = [[lib2title[x], lib2title[y], x, y] for x, y in ident]
x, y = ident[0]
out["gse261866_dup_genes"] = int(len(a))
out["gse261866_dup_genes_differ"] = int((a[x] != a[y]).sum())
out["gse261866_dup_sum"] = [int(a[x].sum()), int(a[y].sum())]
ca = a / a.sum() * 1e6
la = np.log2(ca[ca.mean(axis=1) >= 1] + 1)
R2 = pd.DataFrame(np.corrcoef(la.T.values), index=la.columns, columns=la.columns)
pairs = sorted(((R2.loc[p, q], p, q) for p, q in itertools.combinations(la.columns, 2) if {p, q} != {x, y}),
               reverse=True)
out["gse261866_next_pair_r"] = [lib2title[pairs[0][1]], lib2title[pairs[0][2]], float(pairs[0][0])]

# ------------------------------------------------------------------ GSE261866 vs GSE326777 counts
b = pd.read_csv(DL / "geo" / "GSE326777_gene_counts_matrix.tsv.gz", sep="\t", index_col=0)
b = b.select_dtypes(include=[np.number])
a1 = a.copy()
a1.index = a1.index.str.replace(r"\.\d+$", "", regex=True)
b.index = b.index.astype(str).str.replace(r"\.\d+$", "", regex=True)
a1, b = a1.groupby(level=0).sum(), b.groupby(level=0).sum()
com = a1.index.intersection(b.index)
A1, B1 = a1.loc[com], b.loc[com]
cA, cB = A1 / A1.sum() * 1e6, B1 / B1.sum() * 1e6
k = (cA.mean(axis=1) >= 1) & (cB.mean(axis=1) >= 1)
lA, lB = np.log2(cA[k] + 1), np.log2(cB[k] + 1)
zA, zB = (lA - lA.mean()) / lA.std(), (lB - lB.mean()) / lB.std()
RX = pd.DataFrame((zA.T.values @ zB.values) / (len(zA) - 1), index=lA.columns, columns=lB.columns)
m3 = series_matrix("GSE326777")
m3["library"] = m3.description1.str.replace("Library name: ", "", regex=False)
m3["sample_id"] = m3.description2.str.extract(r"sample_id=(\d+)")[0]
lib3_by_sid = m3.groupby("sample_id").library.apply(list).to_dict()
rows = []
for c in RX.index:
    best = RX.loc[c].idxmax()
    rows.append(dict(gse261866_title=lib2title[c], library_id=c, best_gse326777=best, r_best=round(float(RX.loc[c, best]), 6),
                     r_second=round(float(RX.loc[c].drop(best).max()), 6),
                     gse326777_same_sample_id=";".join(lib3_by_sid.get(c, []))))
T = pd.DataFrame(rows).sort_values("library_id")
T.to_csv(RES / "gse261866_vs_gse326777_counts.tsv", sep="\t", index=False)
hi = T[T.r_best >= 0.995]
out["x_pairs_r_ge_0995"] = int((RX.values >= 0.995).sum())
out["x_columns_r_ge_0995"] = int(len(hi))
out["x_libraries_r_ge_0995"] = int(hi.library_id.nunique()) - int(any(set(p[2:]) <= set(hi.library_id) for p in out["gse261866_identical_pairs"]))
out["x_r_range"] = [float(hi.r_best.min()), float(hi.r_best.max())]
out["x_max_r_other_pairs"] = float(np.sort(RX.values, axis=None)[-(out["x_pairs_r_ge_0995"] + 1)])
out["x_columns_without_match"] = T[T.r_best < 0.995].gse261866_title.tolist()
out["x_sample_id_matches"] = int((T.gse326777_same_sample_id != "").sum())
out["x_best_equals_sample_id"] = int((T.best_gse326777 == T.gse326777_same_sample_id).sum())
out["gse326777_libraries"] = int(len(m3))
out["gse326777_groups"] = m3.description2.str.extract(r"group=([^;]+)")[0].value_counts().to_dict()

# ------------------------------------------------------------------ live records
lr = {}
for acc in ["GSE293224", "GSM8878896", "GSM8878897", "GSM8878898", "GSE261866", "GSM8153232", "GSM8153240",
            "GSE326777", "GSE327018"]:
    rec = live_record(acc)
    kind = "Series" if acc.startswith("GSE") else "Sample"
    lr[acc] = {"title": rec[f"!{kind}_title"][0], "last_update": rec[f"!{kind}_last_update_date"][0],
               "mentions_GSE261866": any("GSE261866" in v for vs in rec.values() for v in vs)}
out["live_records"] = lr
out["access_date_utc"] = open(DL / "ACCESS_DATE").read().strip()
json.dump(out, open(RES / "records.json", "w"), indent=1, sort_keys=True, default=str)
print(json.dumps(out, indent=1, sort_keys=True, default=str))
