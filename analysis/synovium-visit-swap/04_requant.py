"""Match the 20 runs re-quantified from raw reads to the deposited and NCBI tables.

Each run's salmon gene counts (Ensembl 85, first 5 million reads) are compared with every column of each table:
gene-centered log2(1 + CPM) on genes with more than 1,000 counts in the table and more than 100 in the runs, Pearson
correlation. The best match is classed as the run's own GSM (nominal), the same donor's other visit (opposite),
or another sample. The NCBI table is the positive control: each run should match its own GSM there.
Writes results/requant_per_run.tsv and results/requant.json.
"""
import json

import numpy as np
import pandas as pd

from common import RES, deposited, ncbi, salmon_genes, series_meta, tx2sym

meta = series_meta()
sel = pd.read_table(RES / "runs_gse198520.tsv")
mine, mp = salmon_genes(list(sel.run_accession), tx2sym())
refs = {"deposited": deposited(meta), "ncbi": ncbi()}


def match(ref, method="pearson", centre=True):
    shared = ref.index.intersection(mine.index)
    genes = shared[(ref.loc[shared].sum(axis=1) > 1000).values & (mine.loc[shared].sum(axis=1) > 100).values]

    def prep(t):
        x = t.loc[shared]
        lg = np.log2(1 + (x / x.sum(axis=0) * 1e6).loc[genes])
        return lg.sub(lg.mean(axis=1), axis=0) if centre else lg
    a, b = prep(mine), prep(ref)
    if method == "spearman":
        a, b = a.rank(), b.rank()
    a = (a - a.mean()) / a.std()
    b = (b - b.mean()) / b.std()
    R = (a.T @ b) / (len(genes) - 1)
    rows = []
    for _, r in sel.iterrows():
        rr = R.loc[r.run_accession]
        best = rr.idxmax()
        sub = meta[meta.donor == r.donor]
        opp = sub.index[sub.visit != r.visit]
        opp = opp[0] if len(opp) and opp[0] in rr.index else None
        nom = r.sample_alias if r.sample_alias in rr.index else None
        cls = ("opposite" if best == opp else "nominal" if best == nom else
               "same_donor_other" if best in sub.index else "other_donor")
        rows.append(dict(run=r.run_accession, title=r.sample_title, status=meta.loc[r.sample_alias, "status"],
                         best_class=cls, r_best=rr[best], margin=rr[best] - rr.drop(best).max(),
                         r_opposite=rr[opp] if opp else np.nan, r_nominal=rr[nom] if nom else np.nan))
    return pd.DataFrame(rows), len(genes)


out = {"runs": int(len(sel)), "donors": int(sel.donor.nunique()),
       "donor_status": meta.loc[sel.sample_alias].drop_duplicates("donor").status.value_counts().to_dict(),
       "reads_per_run_min": int(min(v[0] for v in mp.values())),
       "mapping_pct_median": float(np.median([v[1] for v in mp.values()])),
       "mapping_pct_min": float(min(v[1] for v in mp.values())),
       "mapping_pct_max": float(max(v[1] for v in mp.values()))}
per = []
for name, ref in refs.items():
    for method, centre in [("pearson", True), ("spearman", True), ("pearson", False)]:
        df, ng = match(ref, method, centre)
        key = f"{name}_{method}_{'centred' if centre else 'uncentred'}"
        c = df.best_class.value_counts()
        out[key] = {"genes": ng, "opposite": int(c.get("opposite", 0)), "nominal": int(c.get("nominal", 0)),
                    "other": int(len(df) - c.get("opposite", 0) - c.get("nominal", 0)),
                    "with_own_gsm": int(df.r_nominal.notna().sum()),
                    "median_r_opposite": float(df.r_opposite.median()), "median_r_nominal": float(df.r_nominal.median()),
                    "min_margin": float(df.margin.min())}
        if method == "pearson" and centre:
            per.append(df.assign(table=name))
pd.concat(per).to_csv(RES / "requant_per_run.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(out, open(RES / "requant.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
