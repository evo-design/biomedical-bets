#!/usr/bin/env python3
"""Summarize the genome-wide scan into small tables.

Reads $BB_DATA/slc7a11-astrocyte-element/scan_stats.npz (03_scan.py), the atlas window table and GENCODE v44, and
keeps ENCODE candidate elements only (the atlas's TCGA-derived windows are dropped). Writes
  results/scan_grid.tsv        number of elements meeting combinations of astrocyte and peripheral thresholds
  results/scan_candidates.tsv  elements open in healthy astrocytes of both study groups (median >= 2 CPM) and below
                               2 CPM in every deep peripheral population, with the nearest protein-coding gene
  results/scan_hist.tsv        2-D histogram of astrocyte median (lower of the two groups) against the percentage of
                               deep peripheral populations open, for every element with a lower astrocyte median of
                               at least 0.5 CPM
"""
import gzip
import re
import sys

import numpy as np
import pandas as pd

import groups as G


def gene_tss():
    rows = []
    with gzip.open(G.PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if f[2] != "gene" or 'gene_type "protein_coding"' not in f[8]:
                continue
            g = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
            rows.append((f[0], int(f[3]) if f[6] == "+" else int(f[4]), g))
    return pd.DataFrame(rows, columns=["chrom", "tss", "gene"]).sort_values(["chrom", "tss"]).reset_index(drop=True)


def nearest(df, tss):
    out_g, out_d = [], []
    for c, sub in df.groupby("chrom", sort=False):
        t = tss[tss["chrom"] == c]
        centre = ((sub["start"] + sub["end"]) // 2).to_numpy()
        pos = t["tss"].to_numpy()
        j = np.clip(np.searchsorted(pos, centre), 1, len(pos) - 1)
        left = np.abs(centre - pos[j - 1]) <= np.abs(pos[j] - centre)
        k = np.where(left, j - 1, j)
        out_g.append(pd.Series(t["gene"].to_numpy()[k], index=sub.index))
        out_d.append(pd.Series(np.abs(centre - pos[k]), index=sub.index))
    return pd.concat(out_g).reindex(df.index), pd.concat(out_d).reindex(df.index)


def main():
    z = np.load(sys.argv[1] if len(sys.argv) > 1 else G.WORK / "scan_stats.npz")  # argument: a test slice
    names = [str(x) for x in z["names"]]
    st = pd.DataFrame(z["stats"].astype(np.float64), columns=names)
    reg = pd.read_csv(G.ATLAS_V2 / "regions.tsv.gz", sep="\t",
                      usecols=["region_id", "chrom", "start", "end", "source_id", "region_class", "origin"])
    reg = reg.iloc[z["rows"]].reset_index(drop=True)
    df = pd.concat([reg, st], axis=1)
    df = df[df["origin"] == "encode_ccre"].copy()
    df["astro_min"] = df[["med_big", "med_other"]].min(axis=1)
    n_all = len(df)

    grid = []
    for a in (2.0, 5.0):
        open_ = df["astro_min"] >= a
        for p in (2.0, 1.0):
            for b in (None, 2.0):
                sel = open_ & (df["periph_max"] < p)
                if b is not None:
                    sel &= df["brain_p95"] < b
                grid.append({"astro_min_at_least": a, "periph_deep_max_below": p,
                             "brain_other_p95_below": "none" if b is None else b,
                             "n_astro_open": int(open_.sum()), "n_selected": int(sel.sum()), "n_elements": n_all})
    pd.DataFrame(grid).to_csv(G.RESULTS / "scan_grid.tsv", sep="\t", index=False)

    cand = df[(df["astro_min"] >= G.ON) & (df["periph_max"] < G.ON)].copy()
    cand["nearest_gene"], cand["nearest_tss_distance"] = nearest(cand, gene_tss())
    cand = cand.sort_values(["astro_min", "region_id"], ascending=[False, True])
    cand["rank_by_astro_min"] = np.arange(1, len(cand) + 1)
    cols = ["rank_by_astro_min", "region_id", "source_id", "region_class", "nearest_gene", "nearest_tss_distance",
            "med_big", "med_other", "astro_min", "periph_max", "periph_p995", "periph_n_on", "liver_max", "brain_p95"]
    cand[cols].to_csv(G.RESULTS / "scan_candidates.tsv", sep="\t", index=False, float_format="%.6g")

    # 2-D histogram: lower astrocyte median against the percentage of deep peripheral populations open (>= 2 CPM);
    # y bins follow the number of open populations: 0 | 1 | 2 | 3-4 | 5-8 | ... | all
    n_periph = int(z["n_cols"][2])
    h = df[df["astro_min"] >= 0.5]
    xb = np.geomspace(0.5, 64, 22)
    yb = 100 * np.r_[0.0, 0.5, 1.5, 2.5, 4.5, 8.5, 16.5, 32.5, 64.5, 128.5, 256.5, 512.5, 1024.5, n_periph + 0.5] / n_periph
    x = np.clip(h["astro_min"].to_numpy(), xb[0], xb[-1] * 0.999)
    y = 100 * h["periph_n_on"].to_numpy() / n_periph
    H, _, _ = np.histogram2d(x, y, bins=[xb, yb])
    rows = [{"x_lo": xb[i], "x_hi": xb[i + 1], "y_lo": yb[j], "y_hi": yb[j + 1], "n": int(H[i, j])}
            for i in range(len(xb) - 1) for j in range(len(yb) - 1)]
    pd.DataFrame(rows).to_csv(G.RESULTS / "scan_hist.tsv", sep="\t", index=False, float_format="%.6g")
    print(pd.DataFrame(grid).to_string())
    print(cand[cols].head(15).to_string())
    print("histogram elements:", int(H.sum()), "of", len(h))


if __name__ == "__main__":
    main()
