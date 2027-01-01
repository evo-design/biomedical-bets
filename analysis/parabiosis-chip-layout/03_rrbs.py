"""Age measures for the same-mouse liver RRBS (GSE224442): the four clocks compiled by Meer et al. 2018 and a cross-fitted ridge signature.

Published clocks (whole-lifespan WL, young-age YA, blood BL, liver LV): methylated and unmethylated counts pooled over
positions -1, 0, and +1 of each clock CpG (both strands), coverage >= 5, missing values set to the CpG mean over
samples, and the weighted sum of methylation fractions. Own signature (R3): CpGs with coverage >= 10 in >= 90% of
samples; ridge regression on the 3,000 CpGs most correlated with age in isochronic mice, cross-fitted (five folds
stratified by isochronic group, three seeds); isochronic mice get out-of-fold predictions and heterochronic mice the
mean over all fold models. Positive control: isochronic old vs young AUC (>= 0.9 to pass)."""
import gzip
import json

import numpy as np
import pandas as pd
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score

from common import ISO, MEER, R_SM, RES, RRBS, chars, read_sm

sm, _ = read_sm(R_SM)
ch = chars(sm)
meta = pd.DataFrame({"gsm": sm["!Sample_geo_accession"], "tissue": ch["tissue"], "mouse": ch["mouseid"],
                     "chron_years": ch["age (years)"].astype(float), "file": sm["!Sample_supplementary_file_1"]})
meta = meta[meta.tissue == "liver"].copy().reset_index(drop=True)
meta["group"] = meta.mouse.str.replace(r"\d+$", "", regex=True)
meta["lane"] = meta.file.str.extract(r"_(H\w{8}_L\d)_")[0]
if meta.lane.isna().any():
    raise RuntimeError("sequencing lane not found in some RRBS file names")
lanes = sorted(meta.lane.unique())
meta["lane_label"] = meta.lane.map({l: f"L{i + 1}" for i, l in enumerate(lanes)})
print("liver RRBS samples", len(meta), meta.group.value_counts().to_dict(), "lanes", len(lanes), flush=True)

CHR = {f"chr{c}": i for i, c in enumerate([str(x) for x in range(1, 20)] + ["X", "Y"], 1)}


def kpos(chrom, pos):
    return chrom.map(CHR).astype(np.int64) * 1_000_000_000 + pos.astype(np.int64)


xl = pd.read_excel(MEER, sheet_name=None, header=0)
clocks = {}
for sheet, nm, wcol, pcol in [("Whole lifespan multi-tissue", "WL", "Weight", "Position"),
                              ("Young age multi-tissue", "YA", "Weight", "Position"),
                              ("Blood", "BL", "Weight", "Position"), ("Liver", "LV", "Weights", "Start")]:
    d = xl[sheet]
    d = d[d["Chromosome"].astype(str).isin(CHR)].copy()
    d["k"] = kpos(d["Chromosome"].astype(str), pd.to_numeric(d[pcol]))
    d["w"] = pd.to_numeric(d[wcol])
    clocks[nm] = d[["k", "w"]].dropna().reset_index(drop=True)
need = np.unique(np.concatenate([c.k.values + o for c in clocks.values() for o in (-1, 0, 1)]))

per, clk = {}, {}
for g, f in zip(meta.gsm, meta.file):
    path = RRBS / f.rsplit("/", 1)[1]
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 4, 5], names=["chr", "pos", "m", "u"],
                    dtype={"chr": str, "pos": np.int64, "m": np.int32, "u": np.int32})
    d["chr"] = np.where(d.chr.str.startswith("chr"), d.chr, "chr" + d.chr)
    d = d[d.chr.isin(CHR)]
    k = kpos(d.chr, d.pos).values
    m, u = d.m.values, d.u.values
    sel = np.isin(k, need)
    clk[g] = pd.DataFrame({"m": m[sel], "u": u[sel]}, index=k[sel])
    cov = m + u
    ok = cov >= 10
    per[g] = pd.Series((m[ok] / cov[ok]).astype(np.float32), index=k[ok])
print("read coverage files", flush=True)

scores = pd.DataFrame(index=meta.gsm)
clock_info = {}
for nm, c in clocks.items():
    B = pd.DataFrame(index=c.k, columns=meta.gsm, dtype=float)
    for g in meta.gsm:
        cc = clk[g]
        mm = sum(cc.m.reindex(c.k.values + o).fillna(0).values for o in (-1, 0, 1))
        uu = sum(cc.u.reindex(c.k.values + o).fillna(0).values for o in (-1, 0, 1))
        cov = mm + uu
        B[g] = np.where(cov >= 5, mm / np.maximum(cov, 1), np.nan)
    clock_info[nm] = {"cpgs": int(len(c)), "matched_any": float((B.notna().mean(1) > 0).mean()),
                      "median_sample_coverage": float(B.notna().mean(0).median())}
    Bi = B.apply(lambda r: r.fillna(r.mean()), axis=1).fillna(0.5)
    scores[nm] = (Bi.values * c.w.values[:, None]).sum(0)

allk = np.concatenate([s.index.values for s in per.values()])
uk, cnt = np.unique(allk, return_counts=True)
keep = uk[cnt >= 0.9 * len(per)]
X = np.vstack([per[g].reindex(keep).values for g in meta.gsm]).astype(np.float32)
del per
mu = np.nanmean(X, 0)
ii = np.where(np.isnan(X))
X[ii] = mu[ii[1]]
print("R3 matrix", X.shape, flush=True)
iso = meta.group.isin(ISO).values
y = meta.chron_years.values
iso_idx, het_idx = np.where(iso)[0], np.where(~iso)[0]
iso_pred = np.full((3, len(meta)), np.nan)
het_pred = []
for si, seed in enumerate([1, 2, 3]):
    rng = np.random.default_rng(seed)
    fold = np.full(len(meta), -1)
    for gname in ISO:
        idx = np.where(meta.group.values == gname)[0]
        rng.shuffle(idx)
        for j, s in enumerate(idx):
            fold[s] = j % 5
    for k in range(5):
        tr = np.where(iso & (fold != k))[0]
        te = np.where(iso & (fold == k))[0]
        Xt, yt = X[tr], y[tr]
        xc, yc = Xt - Xt.mean(0), yt - yt.mean()
        r = (xc * yc[:, None]).sum(0) / (np.sqrt((xc ** 2).sum(0) * (yc ** 2).sum()) + 1e-9)
        top = np.argsort(-np.abs(r), kind="mergesort")[:3000]
        m0, s0 = Xt[:, top].mean(0), Xt[:, top].std(0) + 1e-3
        rg = RidgeCV(alphas=np.logspace(-1, 4, 30)).fit((Xt[:, top] - m0) / s0, yt)
        iso_pred[si, te] = rg.predict((X[te][:, top] - m0) / s0)
        het_pred.append(rg.predict((X[het_idx][:, top] - m0) / s0))
r3 = np.full(len(meta), np.nan)
r3[iso_idx] = np.nanmean(iso_pred[:, iso_idx], 0)
r3[het_idx] = np.mean(het_pred, 0)
scores["R3"] = r3

meta = meta.set_index("gsm").join(scores).reset_index()
sub = meta[meta.group.isin(ISO)]
auc = {nm: float(roc_auc_score(sub.group.str.startswith("Old").astype(int), sub[nm])) for nm in ["WL", "YA", "BL", "LV", "R3"]}
lane_tab = pd.crosstab(meta.group, meta.lane_label)
out = {"samples": int(len(meta)), "lanes": len(lanes), "groups": meta.group.value_counts().to_dict(),
       "lane_crosstab": {g: {k: int(v) for k, v in r.items()} for g, r in lane_tab.iterrows()},
       "every_group_on_every_lane": bool((lane_tab > 0).all().all()),
       "r3_cpgs": int(X.shape[1]), "clocks": clock_info, "auc_iso_old_vs_young": auc,
       "passing": [k for k, v in auc.items() if v >= 0.9]}
meta[["gsm", "mouse", "group", "chron_years", "lane_label", "WL", "YA", "BL", "LV", "R3"]].to_csv(
    RES / "rrbs_scores.tsv", sep="\t", index=False, float_format="%.8g")
json.dump(out, open(RES / "rrbs.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1))
print(meta.groupby("group")[["WL", "YA", "BL", "LV", "R3"]].mean().round(4).to_string())
