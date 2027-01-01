"""X-Atlas/Orion HCT116 CRISPRi screen: interferon-stimulated gene (ISG) score of every knockdown.

Input: the PIE differential-expression table (one row per perturbed target and measured gene; log2 fold change and
adjusted p-value against non-targeting cells), read one row group at a time (3.4 GB; run in compute.sbatch).

Per target:
  isg    mean log2 fold change over the measured ISGs (each clipped to +/-5), the target's own gene excluded
  p53    the same over 15 p53 target genes
  n_de   number of genes with adjusted p < 0.05 and |log2 fold change| >= 0.25 (knockdown strength)
  isg_rz robust z-score of isg across all 8,987 targets; rank 1 = highest
  phenotypic  n_de >= 20
Specificity: each Mediator subunit's percentile of isg within its n_de decile (10 equal-count bins), and among the
targets with at least 400 DE genes; comparison with other general transcription machinery.

Outputs: results/hct116_scores.tsv.gz, results/hct116_isg_lfc.tsv.gz (per-ISG values for selected targets),
results/hct116_summary.json
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, ISG, MEDNAMED, MEDRE, P53, POS, R, TXN, hgnc_map, rz  # noqa: E402

mapsym = hgnc_map()
POSm = {mapsym(x) for x in POS} | set(POS)
KEEP = set(ISG) | set(P53)
SHOW = ["MED29", "MED9", "MED20", "MED24", "POLR2H", "INTS5"]

pf = pq.ParquetFile(DL / "orion" / "hct116.parquet")
keep, nde, ncel = [], [], []
for g in range(pf.metadata.num_row_groups):
    t = pf.read_row_group(g, columns=["target", "feature", "log2_fold_change", "p_adj", "target_ncells"]).to_pandas()
    sig = (t.p_adj < 0.05) & (t.log2_fold_change.abs() >= 0.25)
    nde.append(sig.groupby(t.target).sum())
    ncel.append(t.groupby("target").target_ncells.first())
    m = t.feature.isin(KEEP) | (t.feature == t.target)
    keep.append(t.loc[m, ["target", "feature", "log2_fold_change", "p_adj"]])
nde = pd.concat(nde).groupby(level=0).sum()
ncel = pd.concat(ncel).groupby(level=0).first()
k = pd.concat(keep, ignore_index=True)
print("rows read", pf.metadata.num_rows, "targets", len(nde), flush=True)

k["tm"] = k.target.map(mapsym)
k["fm"] = k.feature.map(mapsym)
own = k[(k.feature == k.target) | (k.fm == k.tm)].groupby("target").log2_fold_change.first()
k = k[(k.feature != k.target) & (k.fm != k.tm)].copy()
k["lfc"] = k.log2_fold_change.clip(-5, 5)
isg = k[k.feature.isin(ISG)].groupby("target").lfc.agg(["mean", "count"])
# Weakly expressed ISGs appear in the released table only for targets in which they pass its expression filter, so they
# enter the score only when they rise. The same score over the ISGs measured for every target (all but at most 0.1% of
# targets, which allows for the target's own gene) checks that this does not drive the ranking.
_pres = k[k.feature.isin(ISG)].groupby("feature").target.nunique()
FIXED = sorted(_pres[_pres >= 0.999 * len(nde)].index)
isg_fixed = k[k.feature.isin(FIXED)].groupby("target").lfc.mean()
p53 = k[k.feature.isin(P53)].groupby("target").lfc.mean()

d = pd.DataFrame(index=nde.index.rename("target"))
d["n_de"] = nde.astype(int)
d["ncells"] = ncel
d["isg"] = isg["mean"]
d["n_isg"] = isg["count"]
d["p53"] = p53
d["own_lfc"] = own
d = d[np.isfinite(d.isg)].copy()
d["isg_rz"] = rz(d.isg)
d["p53_rz"] = rz(d.p53)
d["isg_fixed"] = isg_fixed
d["isg_fixed_rz"] = rz(d.isg_fixed)
d["rank_fixed"] = d.isg_fixed_rz.rank(ascending=False, method="min").astype(int)
d["rank"] = d.isg_rz.rank(ascending=False, method="min").astype(int)
d["sym"] = [mapsym(t) for t in d.index]
d["is_med"] = [bool(MEDRE.match(s)) for s in d.sym]
d["is_pos"] = d.sym.isin(POSm) | d.index.isin(POS)
d["is_txn"] = [bool(TXN.match(s)) for s in d.sym]
d["phenotypic"] = d.n_de >= 20
d["dec"] = pd.qcut(d.n_de.rank(method="first"), 10, labels=False)
n_isg_measured = int(k[k.feature.isin(ISG)].feature.nunique())
print("targets", len(d), "phenotypic", int(d.phenotypic.sum()), "ISGs measured", n_isg_measured, flush=True)


def pct_in(group, t):
    return float((group.isg < d.loc[t, "isg"]).mean() * 100)


medn = d[d.index.str.match(MEDNAMED.pattern)].sort_values("isg_rz", ascending=False)
big = d[d.n_de >= 400]
txn = d[d.is_txn & d.phenotypic]
medp = d[d.is_med & d.phenotypic]
pos = d[d.is_pos].sort_values("isg_rz", ascending=False)
ta = {t: dict(decile=int(d.loc[t, "dec"]), pct=round(pct_in(d[d.dec == d.loc[t, "dec"]], t), 1)) for t in medn.index}
S = dict(
    n_targets=int(len(d)), n_phenotypic=int(d.phenotypic.sum()), n_isg_measured=n_isg_measured,
    n_rz_ge5=int((d.isg_rz >= 5).sum()), n_rz_le_minus5=int((d.isg_rz <= -5).sum()),
    mediator_named={t: dict(isg=float(r.isg), isg_rz=float(r.isg_rz), rank=int(r["rank"]), p53_rz=float(r.p53_rz),
                            n_de=int(r.n_de), ncells=int(r.ncells), own_lfc=float(r.own_lfc),
                            phenotypic=bool(r.phenotypic)) for t, r in medn.iterrows()},
    n_mediator_named=int(len(medn)), n_mediator_named_gt_3_3=int((medn.isg_rz > 3.3).sum()),
    mediator_phenotypic=dict(n=int(len(medp)), median_rz=float(medp.isg_rz.median()), targets=medp.index.tolist()),
    txn_phenotypic=dict(n=int(len(txn)), median_rz=float(txn.isg_rz.median()),
                        top={t: float(v) for t, v in txn.isg_rz.sort_values(ascending=False).head(5).items()}),
    positive_controls={t: dict(isg_rz=float(r.isg_rz), rank=int(r["rank"])) for t, r in pos.iterrows()},
    n_positive_controls=int(len(pos)), n_positive_controls_ge3=int((pos.isg_rz >= 3).sum()),
    within_decile=ta, within_decile_median_pct=float(np.median([v["pct"] for v in ta.values()])),
    top_decile_n=int((d.dec == 9).sum()), top_decile_min_nde=int(d[d.dec == 9].n_de.min()),
    nde_ge400_n=int(len(big)),
    nde_ge400_mediator_pct={t: round(pct_in(big, t), 1) for t in big.index if big.loc[t, "is_med"]},
    nde_ge400_mediator_n=int(big.is_med.sum()),
    nde_ge400_top={t: dict(isg_rz=float(r.isg_rz), n_de=int(r.n_de), is_med=bool(r.is_med), is_txn=bool(r.is_txn))
                   for t, r in big.sort_values("isg_rz", ascending=False).head(25).iterrows()},
    n_de_range_top4=[int(d.loc[["MED29", "MED9", "MED20", "MED24"], "n_de"].min()),
                     int(d.loc[["MED29", "MED9", "MED20", "MED24"], "n_de"].max())],
)
# breadth: how many measured ISGs rise under each of the strongest Mediator knockdowns (and two comparators)
sh = k[k.feature.isin(ISG) & k.target.isin(SHOW)].copy()
B = {}
for g in SHOW:
    x = sh[sh.target == g]
    if len(x) == 0:
        raise SystemExit(f"no ISG rows for {g}")
    B[g] = dict(n=int(len(x)), n_pos=int((x.lfc > 0).sum()), n_sig_up=int(((x.p_adj < 0.05) & (x.lfc > 0)).sum()),
                median=float(x.lfc.median()))
S["breadth"] = B
# the same with the ISGs measured for every target only
big_f = d[d.n_de >= 400]
S["fixed_set"] = dict(
    n_isg=len(FIXED), isg=FIXED,
    subunits={t: dict(isg_rz=float(d.loc[t, "isg_fixed_rz"]), rank=int(d.loc[t, "rank_fixed"]),
                      n=int((sh.target.eq(t) & sh.feature.isin(FIXED)).sum()),
                      n_pos=int((sh.target.eq(t) & sh.feature.isin(FIXED) & (sh.lfc > 0)).sum()),
                      pct_nde_ge400=round(float((big_f.isg_fixed < d.loc[t, "isg_fixed"]).mean() * 100), 1))
              for t in ["MED29", "MED9", "MED20", "MED24"]},
    n_low_isg_rows=int((k.feature.isin(ISG) & ~k.feature.isin(FIXED)).sum()),
    n_low_isg_rows_up=int((k.feature.isin(ISG) & ~k.feature.isin(FIXED) & (k.lfc > 0)).sum()))
for g in ["MED29", "MED9", "MED20", "MED24"]:
    print(g, S["mediator_named"][g], B[g], flush=True)
print("Mediator-named > 3.3:", S["n_mediator_named_gt_3_3"], "of", S["n_mediator_named"], flush=True)
print("controls", S["positive_controls"], flush=True)
print("within-decile median pct", S["within_decile_median_pct"], "n_de>=400", S["nde_ge400_n"],
      S["nde_ge400_mediator_pct"], flush=True)
print("Mediator phenotypic", S["mediator_phenotypic"], "txn", S["txn_phenotypic"], flush=True)

out = d.drop(columns=["dec"]).reset_index()
with gzip.GzipFile(R / "hct116_scores.tsv.gz", "wb", mtime=0) as fh:
    fh.write(out.to_csv(sep="\t", index=False, float_format="%.6g").encode())
with gzip.GzipFile(R / "hct116_isg_lfc.tsv.gz", "wb", mtime=0) as fh:
    fh.write(sh[["target", "feature", "log2_fold_change", "lfc", "p_adj"]].sort_values(["target", "feature"])
             .to_csv(sep="\t", index=False, float_format="%.6g").encode())
# the ISG list itself: symbols as listed and distinct current HGNC genes (RIGI is also listed as DDX58), written here so
# that the figures stage needs no input outside results/
S["n_isg_symbols"] = len(ISG)
S["n_isg_listed"] = len({mapsym(x) for x in ISG})
(R / "hct116_summary.json").write_text(json.dumps(S, indent=1))
print("done", flush=True)
