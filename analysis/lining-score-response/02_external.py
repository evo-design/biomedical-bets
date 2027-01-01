"""The lining score in two independent baseline synovial cohorts treated with TNF blockers.

GSE21537 (GPL7768 arrays): 62 biopsies before infliximab, EULAR response at week 16 (good 18, moderate, none 14).
GSE47726 (GPL8234 arrays): 11 biopsies before anti-TNF treatment, responders (8) and non-responders (3) at week 20;
HBEGF is not on the platform, so the score uses four genes. Probes are mapped by the platform gene symbol and the
median taken per gene; each gene is percentile-ranked across all biopsies of the series and the score is the mean
over the genes (at least 3 present). AUC: good responders against non-responders, two-sided Mann-Whitney P,
Hanley-McNeil 95% interval. Writes results/external_scores.tsv and results/external.json.
"""
import gzip
import json

import pandas as pd
from scipy import stats

from common import DATA, HOUSEKEEPING, LINING, RES, auc, hanley_mcneil, series_meta, series_values, series_weeks


def platform_map(gpl, symcol):
    mp, want = {}, set(LINING + HOUSEKEEPING)
    with gzip.open(DATA / "gpl" / f"{gpl}_family.soft.gz", "rt", errors="replace") as f:
        for s in f:
            if s.startswith("!platform_table_begin"):
                break
        header = next(f).rstrip("\n").split("\t")
        ci = header.index(symcol)
        for s in f:
            if s.startswith("!platform_table_end"):
                break
            q = s.rstrip("\n").split("\t")
            if len(q) > ci and q[ci] in want:
                mp[q[0]] = q[ci]
    assert mp, f"no probes mapped on {gpl}"
    return mp


def cohort(acc, gpl, symcol, labels):
    x = series_values(acc)
    mp = platform_map(gpl, symcol)
    xs = x.loc[[p for p in mp if p in x.index]]
    gm = xs.groupby(xs.index.map(mp)).median()
    res, tab = {}, pd.DataFrame({"label": labels})
    for name, genes in [("lining", LINING), ("housekeeping", HOUSEKEEPING)]:
        gg = [g for g in genes if g in gm.index]
        rk = gm.loc[gg].T.rank(pct=True)
        s = rk.mean(axis=1).where(rk.notna().sum(axis=1) >= 3).dropna()
        pos, neg = s[labels.reindex(s.index) == "good"], s[labels.reindex(s.index) == "non"]
        a = auc(pos, neg)
        res[name] = {"auc": a, "P": float(stats.mannwhitneyu(pos, neg, alternative="two-sided").pvalue),
                     "ci": hanley_mcneil(a, len(pos), len(neg)), "n_good": len(pos), "n_non": len(neg), "genes": gg}
        tab[name] = s
    res["biopsies"] = int(x.shape[1])
    return res, tab.assign(cohort=acc)


m1 = series_meta("GSE21537")
col = [c for c in m1.columns if c.startswith("eular response")][0]
lab1 = m1[col].astype(int).map({2: "good", 1: "moderate", 0: "non"})
r1, t1 = cohort("GSE21537", "GPL7768", "Gene Symbol", lab1)
r1["week"] = series_weeks("GSE21537", "!Sample_characteristics_ch1", r"assessed at week (\d+)")
m2 = series_meta("GSE47726")
# GSE47726 labels patients only as EULAR responders or non-responders (good and moderate response are not
# separated); its responders are coded "good" here so that one comparison function serves both cohorts.
lab2 = m2.title.map(lambda t: "non" if "NONResponder" in t else "good")
r2, t2 = cohort("GSE47726", "GPL8234", "SYMBOL", lab2)
r2["week"] = series_weeks("GSE47726", "!Sample_characteristics_ch1", r"anti-tnf response (\d+) weeks")
out = {"GSE21537": r1, "GSE47726": r2}
pd.concat([t1, t2]).to_csv(RES / "external_scores.tsv", sep="\t", index_label="gsm", float_format="%.6g")
json.dump(out, open(RES / "external.json", "w"), indent=1)
print(json.dumps(out, indent=1))
