"""Length-age correlation in the Tabula Muris Senis bulk RNA-seq of 17 organs (GSE132040; one study, ages 1-27 months).
Per organ: log2(CPM + 1) for protein-coding genes with mean > 1; per-gene t of an age-group indicator (pairwise
contrasts) or of age in months (linear trend over 3-27 months, with sex as a covariate when both sexes are present);
Spearman correlation of the t statistics with log10 gene span."""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import GEO, MIN_BULK_SAMPLES, MOUSE_SPANS, RES

sp_ = pd.read_csv(MOUSE_SPANS, sep="\t")
span = sp_[sp_.gene_type == "protein_coding"].sort_values("span", ascending=False, kind="mergesort") \
    .drop_duplicates("gene_name").set_index("gene_name").span
meta = pd.read_csv(GEO / "GSE132040_MACA_Bulk_metadata.csv.gz").set_index("Sample name")
cnt = pd.read_csv(GEO / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz", index_col=0)
cnt.columns = [c.split(".")[0] for c in cnt.columns]
cnt = cnt[~cnt.index.str.startswith(("__", "ERCC-"))]
cnt = cnt[~cnt.index.duplicated()]
cnt = cnt[[c for c in cnt.columns if c in meta.index]]
meta = meta.loc[cnt.columns]
meta["tissue"] = meta["source name"].str.replace(r"_\d+$", "", regex=True)
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
meta["sexf"] = (meta["characteristics: sex"] == "f").astype(float)
ntis = meta.tissue.value_counts()
meta = meta[meta.tissue.isin(ntis[ntis >= MIN_BULK_SAMPLES].index) & meta.age.notna()]   # drops unlabeled samples ("NA" groups)
cnt = cnt[meta.index]
gl = np.array([span.get(g, np.nan) for g in cnt.index], float)


def tstat(L, x, extra):
    Xd = np.column_stack([np.ones(len(x)), x] + extra)
    XtXi = np.linalg.pinv(Xd.T @ Xd)
    B = L @ Xd @ XtXi
    R = L - B @ Xd.T
    s2 = (R * R).sum(1) / (len(x) - Xd.shape[1])
    return B[:, 1] / np.sqrt(s2 * XtXi[1, 1])


rows = []
for t, g in meta.groupby("tissue"):
    C = cnt[g.index].values.astype(float)
    L = np.log2(C / C.sum(0, keepdims=True) * 1e6 + 1)
    k = (L.mean(1) > 1) & np.isfinite(gl)
    rec = {"tissue": t, "n": len(g), "genes": int(k.sum())}
    sx = [g.sexf.values] if g.sexf.nunique() > 1 else []
    s = (g.age >= 3).values
    rec["lin_3to27"] = stats.spearmanr(np.log10(gl[k]), tstat(L[k][:, s], g.age.values[s], [v[s] for v in sx])).statistic
    for hi, lo in [(24, 3), (18, 3), (24, 18), (27, 3)]:
        s = g.age.isin([hi, lo]).values
        if (g.age == hi).sum() >= 2 and (g.age == lo).sum() >= 2:
            x = (g.age.values[s] == hi).astype(float)
            rec[f"{hi}v{lo}"] = stats.spearmanr(np.log10(gl[k]), tstat(L[k][:, s], x, [])).statistic
            rec[f"n_{hi}v{lo}"] = f"{int((g.age == hi).sum())}/{int((g.age == lo).sum())}"
    rows.append(rec)
df = pd.DataFrame(rows).sort_values("tissue")
df.to_csv(RES / "bulk_organs.tsv", sep="\t", index=False, float_format="%.6g")
summ = {c: {"n": int(df[c].notna().sum()), "pos": int((df[c] > 0).sum()), "neg": int((df[c] < 0).sum()),
            "median": float(df[c].median())} for c in ["lin_3to27", "24v3", "18v3", "24v18", "27v3"]}
summ["samples"] = int(len(meta)); summ["organs"] = int(df.shape[0])
summ["ages"] = sorted(int(a) for a in meta.age.dropna().unique())
json.dump(summ, open(RES / "bulk_summary.json", "w"), indent=1)
print(df.round(3).to_string()); print(json.dumps(summ, indent=1))
