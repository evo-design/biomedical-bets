"""Rank cell-surface genes by brain-endothelial expression in each data set, under several definitions of the surface
set, the normalization and the score, and calibrate each ranking on the known shuttle receptors.

Data sets (adult human):
  hpa            HPA v26 single-cell clusters (nCPM); brain = mean of the 3 brain endothelial clusters
  census_nuc     CELLxGENE Census adult endothelial nuclei; brain = median over donor-level pseudo-bulks (CP10K)
  census_cell    CELLxGENE Census adult endothelial cells (whole-cell suspensions)
  yang           Yang 2022 vascular nuclei (hippocampus and cortex; control and Alzheimer's); median over samples
  garcia_c1      Garcia 2022 cohort 1 (cortex)
  garcia_c2_control  Garcia 2022 cohort 2, control striatum
  gse310554      GSE310554 prefrontal cortex nuclei (vascular and parenchymal preparations; control and Alzheimer's)
Sensitivity subsets (ranked and calibrated, but not used for the "every data set" summaries): Yang 2022 controls and
Alzheimer's samples, Garcia 2022 Huntington's striatum, GSE310554 vascular preparations of controls and of cases, and
parenchymal preparations of controls.
Scores:
  abundance      brain-endothelial expression (primary normalization)
  abundance_alt  alternative normalization (HPA: highest of the 3 clusters; Census: mean over pseudo-bulks;
                 Yang and Garcia: all endothelial nuclei pooled)
  composite_max  mean of the percentile of abundance and the percentile of selectivity, where selectivity is
                 log2((brain + c) / (highest peripheral endothelial value + c)); c = 10 nCPM (HPA) or 0.1 CP10K
  composite_p90  the same against the 90th percentile of peripheral endothelial values
Surface sets: union, surfy, uniprot, hpa, and all protein-coding genes (01_surface_universe.py).
The 12 genes used to call endothelial nuclei (common.RANK_EXCLUDE) are left out of every ranking.
Rank 1 = highest. AUROC = how well the score separates the 8 shuttle receptors from the other genes in the set.
"""
import numpy as np
import pandas as pd

from common import RES, SHUTTLES, ZIP10, RANK_EXCLUDE, SURFACE_SETS, load_universe, surface_genes, rank_desc, auroc, perm_p, \
    write_tsv, write_json

DATASETS = {
    "hpa": ("hpa_genes.tsv", "brain_ec_mean", "brain_ec_max", "peri_ec_max", "peri_ec_p90", 10.0),
    "census_nuc": ("census_adult_nucleus_genes.tsv", "brain_median", "brain_mean", "peri_max", "peri_p90", 0.1),
    "census_cell": ("census_adult_cell_genes.tsv", "brain_median", "brain_mean", "peri_max", "peri_p90", 0.1),
    "yang": ("yang_genes.tsv", "brain_median", "brain_pooled", None, None, 0.1),
    "garcia_c1": ("garcia_c1_genes.tsv", "brain_median", "brain_pooled", None, None, 0.1),
    "garcia_c2_control": ("garcia_c2_control_genes.tsv", "brain_median", "brain_pooled", None, None, 0.1),
    "gse310554": ("gse310554_genes.tsv", "brain_median", "brain_pooled", None, None, 0.1),
}
SENSITIVITY = {d: (f"{d}_genes.tsv", "brain_median", "brain_pooled", None, None, 0.1)
               for d in ("yang_control", "yang_ad", "garcia_c2_hd", "gse310554_v_control", "gse310554_v_case",
                         "gse310554_p_control")}
ALL = {**DATASETS, **SENSITIVITY}
LABEL = {"hpa": "HPA clusters", "census_nuc": "Census nuclei", "census_cell": "Census cells", "yang": "Yang 2022",
         "garcia_c1": "Garcia 2022 cortex", "garcia_c2_control": "Garcia 2022 striatum",
         "gse310554": "GSE310554 cortex"}


def pct(s):
    return s.rank(pct=True, method="average")


def scores_for(df, a, a2, cmax, cp90, c):
    out = {"abundance": df[a], "abundance_alt": df[a2]}
    if cmax is not None:
        for nm, col in (("composite_max", cmax), ("composite_p90", cp90)):
            sel = np.log2((df[a] + c) / (df[col] + c))
            out[nm] = (pct(df[a]) + pct(sel)) / 2
            out[nm.replace("composite", "selectivity")] = sel
    return out


def main():
    u = load_universe()
    rows, tops, primary = [], {}, {}
    for d, (f, a, a2, cmax, cp90, c) in ALL.items():
        df = pd.read_csv(RES / f, sep="\t").dropna(subset=[a]).set_index("symbol")
        for sset in SURFACE_SETS:
            genes = sorted((surface_genes(u, sset) & set(df.index)) - RANK_EXCLUDE)
            sub = df.loc[genes]
            sc = scores_for(sub, a, a2, cmax, cp90, c)
            for nm, s in sc.items():
                if nm.startswith("selectivity"):
                    continue
                s = s.dropna()
                r = rank_desc(s)
                pos = [g for g in SHUTTLES if g in s.index]
                rows.append({"dataset": d, "surface_set": sset, "score": nm, "n_genes": len(s),
                             "zip10_rank": int(r.get(ZIP10, -1)), "zip10_top_pct": 100 * r.get(ZIP10, np.nan) / len(s),
                             "tfrc_rank": int(r.get("TFRC", -1)) if "TFRC" in r else -1,
                             "n_pos": len(pos), "auroc": auroc(s, pos),
                             "median_pos_rank": float(np.median([r[g] for g in pos])) if pos else np.nan,
                             "top_gene": r.idxmin()})
                if sset == "union" and nm in ("abundance", "composite_max") and d in DATASETS:
                    t = pd.DataFrame({"symbol": s.index, "score": s.to_numpy(), "rank": r.to_numpy()})
                    t["shuttle"] = t["symbol"].isin(SHUTTLES)
                    tops[(d, nm)] = t.sort_values(["rank", "symbol"]).reset_index(drop=True)
                    if nm == "abundance":
                        primary[d] = t.set_index("symbol")["rank"]
    rob = pd.DataFrame(rows)
    write_tsv(rob, RES / "rank_robustness.tsv", sort=["dataset", "surface_set", "score"])

    # Full ranked tables for the primary surface set (top 200 rows each, plus the controls).
    for (d, nm), t in tops.items():
        keep = t[(t["rank"] <= 200) | t["shuttle"] | (t["symbol"] == ZIP10)]
        write_tsv(keep, RES / f"rank_{d}_{nm}.tsv", sort=["rank", "symbol"])

    # Permutation p-values for the primary calibrations (abundance and composite, union set).
    cal = []
    for d, (f, a, a2, cmax, cp90, c) in DATASETS.items():
        for nm in ("abundance", "composite_max"):
            if (d, nm) not in tops:
                continue
            t = tops[(d, nm)].set_index("symbol")["score"]
            pos = [g for g in SHUTTLES if g in t.index]
            cal.append({"dataset": d, "score": nm, "n_genes": len(t), "n_pos": len(pos), "auroc": auroc(t, pos),
                        "perm_p": perm_p(t, pos, n=10000, seed=0)})
    write_tsv(pd.DataFrame(cal), RES / "calibration.tsv", sort=["dataset", "score"])

    # Genes in the top 1% by abundance in every adult data set (union surface set).
    P = pd.DataFrame(primary)
    n_ds = P.shape[1]
    top1 = P.apply(lambda col: col <= np.ceil(0.01 * col.notna().sum()))
    allsets = sorted(P.index[top1.sum(axis=1) == n_ds])
    top10 = P.apply(lambda col: col <= 10)
    write_tsv(P.reset_index().rename(columns={"index": "symbol"}).loc[lambda x: x["symbol"].isin(
        set(allsets) | {ZIP10} | set(SHUTTLES))], RES / "primary_ranks_selected.tsv", sort="symbol")

    # Brain selectivity of the genes that are in the top 1% by abundance in every data set, in the two data sets with
    # peripheral endothelium (fold = (brain + c) / (highest peripheral + c)).
    srows = []
    for g in allsets:
        row = {"symbol": g}
        for d in ("hpa", "census_nuc"):
            f, a, a2, cmax, cp90, c = DATASETS[d]
            df = pd.read_csv(RES / f, sep="\t").set_index("symbol")
            row[f"{d}_brain"] = df.loc[g, a]
            row[f"{d}_peri_max"] = df.loc[g, cmax]
            row[f"{d}_fold"] = (df.loc[g, a] + c) / (df.loc[g, cmax] + c)
            row[f"{d}_composite_rank"] = int(tops[(d, "composite_max")].set_index("symbol").loc[g, "rank"])
        srows.append(row)
    st = pd.DataFrame(srows)
    write_tsv(st, RES / "top1pct_all_selectivity.tsv", sort="symbol")
    zsel = {d: int(st[f"{d}_fold"].rank(ascending=False, method="min")[st.symbol == ZIP10].iloc[0])
            for d in ("hpa", "census_nuc")}
    second = {d: st.sort_values(f"{d}_fold", ascending=False).iloc[1][["symbol", f"{d}_fold"]].tolist()
              for d in ("hpa", "census_nuc")}

    prim = rob[(rob["surface_set"] == "union")]
    sens = {d: {"zip10_rank_abundance": int(prim[(prim.dataset == d) & (prim.score == "abundance")].zip10_rank.iloc[0]),
                "n_genes": int(prim[(prim.dataset == d) & (prim.score == "abundance")].n_genes.iloc[0]),
                "auroc_abundance": float(prim[(prim.dataset == d) & (prim.score == "abundance")].auroc.iloc[0])}
            for d in SENSITIVITY}
    rob_p = rob[rob["dataset"].isin(list(DATASETS))]
    n = {"datasets": list(DATASETS), "labels": LABEL,
         "zip10_rank_abundance": {d: int(prim[(prim.dataset == d) & (prim.score == "abundance")].zip10_rank.iloc[0])
                                  for d in DATASETS},
         "tfrc_rank_abundance": {d: int(prim[(prim.dataset == d) & (prim.score == "abundance")].tfrc_rank.iloc[0])
                                 for d in DATASETS},
         "n_genes_abundance": {d: int(prim[(prim.dataset == d) & (prim.score == "abundance")].n_genes.iloc[0])
                               for d in DATASETS},
         "zip10_rank_composite": {d: int(prim[(prim.dataset == d) & (prim.score == "composite_max")].zip10_rank.iloc[0])
                                  for d in DATASETS if cmax_ok(d)},
         "zip10_rank_range_all_variants": [int(rob_p.zip10_rank.min()), int(rob_p.zip10_rank.max())],
         "zip10_worst_variant": rob_p.loc[rob_p.zip10_rank.idxmax(), ["dataset", "surface_set", "score"]].tolist(),
         "n_variants": len(rob_p), "n_variants_zip10_top10": int((rob_p.zip10_rank <= 10).sum()),
         "n_variants_zip10_top1pct": int((rob_p.zip10_top_pct <= 1).sum()),
         "n_variants_zip10_first": int((rob_p.zip10_rank == 1).sum()),
         "sensitivity": sens,
         "n_genes_composite": {d: int(prim[(prim.dataset == d) & (prim.score == "composite_max")].n_genes.iloc[0])
                               for d in DATASETS if cmax_ok(d)},
         "auroc_composite_union": {d: float(prim[(prim.dataset == d) & (prim.score == "composite_max")].auroc.iloc[0])
                                   for d in DATASETS if cmax_ok(d)},
         "perm_p_max": float(pd.DataFrame(cal)["perm_p"].max()),
         "zip10_selectivity_rank_among_top1pct_all": zsel, "second_selectivity_among_top1pct_all": second,
         "zip10_fold_over_peri_max": {d: float(st.loc[st.symbol == ZIP10, f"{d}_fold"].iloc[0])
                                      for d in ("hpa", "census_nuc")},
         "auroc_abundance_union": {d: float(prim[(prim.dataset == d) & (prim.score == "abundance")].auroc.iloc[0])
                                   for d in DATASETS},
         "auroc_range_all_variants": [float(rob_p.auroc.min()), float(rob_p.auroc.max())],
         "top1pct_all_datasets": allsets, "n_top1pct_all_datasets": len(allsets),
         "n_top10_all_datasets": int((top10.sum(axis=1) == n_ds).sum()),
         "zip10_n_datasets_top10": int(top10.loc[ZIP10].sum())}
    write_json(n, RES / "n07_rank.json")
    print(rob[(rob.surface_set == "union")].to_string())
    print(n)


def cmax_ok(d):
    return DATASETS[d][3] is not None


if __name__ == "__main__":
    main()
