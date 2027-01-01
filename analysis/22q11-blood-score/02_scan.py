"""Step 2: the 22q11.21 score in every sample of the 47 scanned matrices, with and without quantile normalisation.

Only aggregate counts leave this script: no sample identifier and no per-sample score is written.
Normalisation settings: "qnorm" (quantile normalisation, ties broken in NumPy's default sort order), "qnorm_stable" (ties
broken in row order; a sensitivity check) and "none".
Rules: a matrix is scored if it has at least 10 labelled controls (5 for the GSE59216 calibration matrices) and at
least 8 expressed 22q11.21 genes. A call is an exploratory re-standardised score below -3 with a global median z above
-0.5 ("call_qc"); "call_raw" omits the global check; "call_primary" is the primary rule (mean z below -3).
Exploratory: a band-adjusted score (region mean z minus the median of other bands' mean z, re-standardised), the
per-band call rate of other cytobands among controls (negative control), and the Spearman correlation of the region
score with a lymphocyte-minus-neutrophil gene proxy within each series and diagnosis (n >= 10).

Writes results/scan_by_series.tsv, scan_null_bands.tsv, composition_corr.tsv, scan_hc_hist.tsv.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import WORK, RES, SCAN, CALIB, NEUT, LYMPH, THRESH, GLOBAL_QC, MIN_GENES, MIN_HC, hgnc_bands, qnorm, \
    region_scores, restd, auc_lower, tissue

bands = hgnc_bands()
BINS = np.arange(-8.0, 6.01, 0.5)
rows, nulls, comp, hist, used = [], [], [], [], []
for stem in SCAN:
    X0 = pd.read_parquet(WORK / "expr" / f"{stem}.parquet")
    lab = pd.read_csv(WORK / "labels" / f"{stem}.tsv", sep="\t", dtype=str).dropna(subset=["label"])
    lab = lab[lab.gsm.isin(X0.columns)].set_index("gsm").label
    hc = list(lab.index[lab == "HC"])
    if len(hc) < 5 or (len(hc) < MIN_HC and stem not in CALIB):
        print(f"{stem}: {len(hc)} controls; not scored", flush=True)
        continue
    for norm in ("qnorm", "qnorm_stable", "none"):
        X = qnorm(X0) if norm == "qnorm" else (qnorm(X0, ties="stable") if norm == "qnorm_stable" else X0)
        X = X[lab.index]
        R = region_scores(X, hc, bands, other_bands=(norm == "qnorm"))
        if len(R["genes"]) < MIN_GENES:
            print(f"{stem} {norm}: only {len(R['genes'])} expressed 22q11.21 genes; not scored", flush=True)
            continue
        reg, rs, gm = R["reg"], R["rs"], R["gm"]
        d = pd.DataFrame(dict(label=lab, reg=reg, rs=rs, gm=gm))
        d["call_qc"] = (d.rs < THRESH) & (d.gm > GLOBAL_QC)
        d["call_raw"] = d.rs < THRESH
        d["call_primary"] = d.reg < THRESH
        d["call_primary_qc"] = (d.reg < THRESH) & (d.gm > GLOBAL_QC)
        if norm == "qnorm":
            NB = R["NB"]
            d["adj"] = restd(reg - NB.median(axis=1), hc)
            d["call_adj_qc"] = (d.adj < THRESH) & (d.gm > GLOBAL_QC)
            Z = R["Z"]
            neut = Z.reindex([g for g in NEUT if g in Z.index]).mean(axis=0)
            lym = Z.reindex([g for g in LYMPH if g in Z.index]).mean(axis=0)
            d["ly_minus_ne"] = lym - neut
            used.append(stem)
            # negative control: other cytobands' call rate among controls (global check applied)
            ok = gm > GLOBAL_QC
            hc_ok = [h for h in hc if ok[h]]
            for band in NB.columns:
                r = restd(NB[band], hc)
                nulls.append(dict(stem=stem, tissue=tissue(stem), band=band,
                                  frac_calls_hc=float((r[hc_ok] < THRESH).mean()),
                                  frac_calls_all=float((r[ok] < THRESH).mean())))
            for label, g in d.groupby("label"):
                if len(g) < 10:
                    continue
                if g.ly_minus_ne.isna().any():
                    print(f"WARNING {stem} {label} (n = {len(g)}): no lymphocyte or no neutrophil signature gene passed "
                          f"the expressed-gene filter; no composition correlation", flush=True)
                    continue
                rho, p = spearmanr(g.reg, g.ly_minus_ne)
                comp.append(dict(stem=stem, tissue=tissue(stem), label=label, n=len(g), rho=rho, p=p,
                                 median_ly_minus_ne=float(g.ly_minus_ne.median())))
            # binned distribution of control scores (aggregate counts only)
            h, _ = np.histogram(np.clip(d.loc[hc, "rs"], BINS[0], BINS[-1] - 1e-9), bins=BINS)
            hist.append(pd.Series(h, index=BINS[:-1], name=stem))
        for label, g in d.groupby("label"):
            row = dict(stem=stem, tissue=tissue(stem), norm=norm, label=label, n=len(g), n_genes=len(R["genes"]),
                       call_qc=int(g.call_qc.sum()), call_raw=int(g.call_raw.sum()),
                       call_primary=int(g.call_primary.sum()), call_primary_qc=int(g.call_primary_qc.sum()),
                       median_reg=float(g.reg.median()), median_rs=float(g.rs.median()))
            if norm == "qnorm":
                row["call_adj_qc"] = int(g.call_adj_qc.sum())
            rows.append(row)
        if stem in CALIB:
            pos, neg = d.index[d.label == "DEL22Q11"], d.index[d.label == "HC"]
            print(f"  {stem} {norm}: AUC {auc_lower(reg[pos], reg[neg]):.5f}", flush=True)
        print(f"{stem} {norm}: {len(R['genes'])} genes, {len(d)} samples, {int(d.call_qc.sum())} calls", flush=True)

S = pd.DataFrame(rows).sort_values(["norm", "stem", "label"], kind="stable")
S.to_csv(RES / "scan_by_series.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(nulls).sort_values(["stem", "band"]).to_csv(RES / "scan_null_bands.tsv", sep="\t", index=False,
                                                         float_format="%.6g")
pd.DataFrame(comp).sort_values(["stem", "label"]).to_csv(RES / "composition_corr.tsv", sep="\t", index=False,
                                                         float_format="%.6g")
H = pd.concat(hist, axis=1).T
H.index.name = "stem"
H.columns = [f"{b:g}" for b in H.columns]
H.to_csv(RES / "scan_hc_hist.tsv", sep="\t")
q = S[S.norm == "qnorm"]
print(f"scored matrices: {q.stem.nunique()}; samples: {int(q.n.sum())}")
print(q.groupby("label")[["n", "call_qc"]].sum().to_string())
