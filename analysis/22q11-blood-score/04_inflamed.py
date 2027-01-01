"""Step 4: false calls in two Kawasaki disease and two SLE series under six processing variants.

Each series is rebuilt from its GEO series matrix. Transforms: where the deposited values are not on a log scale
(95th percentile above 100; both Kawasaki series), log2(x - min + 1) (the scan's rule) and log2(max(x, 1)); the SLE
series are used as deposited (already log2). Normalisations: none, quantile normalisation, and median-centring of
each sample, each applied to the whole matrix. Scoring as in the scan (controls of the same series, exploratory re-standardised call
with the global median check). Only aggregate counts are written.

Writes results/inflamed_variants.tsv.
"""
import numpy as np
import pandas as pd

from common import GEO, RES, INFLAMED_SERIES, THRESH, GLOBAL_QC, hgnc_bands, read_matrix, collapse_maxmean, \
    load_gpl, load_groups, qnorm, region_scores

bands = hgnc_bands()
rows = []
for stem in INFLAMED_SERIES:
    gpl, meta, raw = read_matrix(GEO / stem / f"{stem}_series_matrix.txt.gz")
    g = load_groups(stem, meta)
    lab = g[g.label.notna() & g.gsm.isin(raw.columns)].set_index("gsm").label
    hc = list(lab.index[lab == "HC"])
    p95 = np.nanpercentile(raw.values, 95)
    mn = np.nanmin(raw.values)
    if p95 > 100:
        variants = {"log2(x - min + 1)": np.log2(raw - mn + 1), "log2(max(x, 1))": np.log2(raw.clip(lower=1))}
    else:
        variants = {"as deposited": raw}
    p2s = load_gpl(gpl)
    for tname, V in variants.items():
        G = collapse_maxmean(V, p2s).dropna(axis=1, how="all")
        G = G[~G.isna().any(axis=1)]
        lab_v = lab[lab.index.isin(G.columns)]
        hc_v = [h for h in hc if h in G.columns]
        for norm in ("none", "qnorm", "median_centre"):
            X = qnorm(G) if norm == "qnorm" else (G - G.median(axis=0) if norm == "median_centre" else G)
            R = region_scores(X[lab_v.index], hc_v, bands, other_bands=False)
            d = pd.DataFrame(dict(label=lab_v, reg=R["reg"], rs=R["rs"], gm=R["gm"]))
            d["call"] = (d.rs < THRESH) & (d.gm > GLOBAL_QC)
            for label, s in d.groupby("label"):
                rows.append(dict(stem=stem, transform=tname, norm=norm, label=label, n=len(s), n_genes=len(R["genes"]),
                                 call_qc=int(s.call.sum()), median_reg=float(s.reg.median()),
                                 median_rs=float(s.rs.median()), median_gm=float(s.gm.median())))
            print(stem, tname, norm, d[d.label != "HC"].groupby("label").call.sum().to_dict(), flush=True)

pd.DataFrame(rows).to_csv(RES / "inflamed_variants.tsv", sep="\t", index=False, float_format="%.6g")
