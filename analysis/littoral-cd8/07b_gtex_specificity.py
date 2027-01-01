"""Step 7b. Is the splenic CD8A that T-cell and NK-cell markers leave unexplained
specific to endothelial (littoral) genes?

GTEx v10 spleen, all genes, all 277 samples.
(i) Matched-gene null for the step-7 share model. For every gene G whose mean TPM lies within 1.5-fold of STAB2's,
    fit CD8A = i + a*CD8B + b*KLRF1 + c*G on linear TPM (ordinary least squares) and compute the share
    c * sum(G) / sum(CD8A). If STAB2's share (13.8%) is typical of expression-matched genes, it is not evidence for
    littoral cells. All matched genes are used, so there is no sampling.
(ii) Partial correlation. For every gene with mean TPM > 0.5, the Pearson correlation of log2(TPM + 0.1) with log2
    CD8A after regressing both on log2 CD8B and log2 KLRF1 (with intercept). Each named gene gets a percentile among
    genes within 1.5-fold of its own mean TPM. Littoral and endothelial genes (STAB2, FHOD1, LYVE1, VWF, CD36) against
    controls (SPIC and CD5L, red-pulp macrophages; MS4A1, B cells).
(iii) Independent annotation from HPA v26: for each gene, the spleen single-cell cluster with the highest nCPM and its
    cell type. Fisher's exact test (one-sided) of whether the 50 genes with the highest partial correlation are
    enriched for genes whose highest spleen cluster is endothelial, and for the littoral cluster itself (the spleen
    endothelial cluster with the most STAB2).

Outputs (results/): gtex_partial_all.tsv, gtex_partial_top.tsv, gtex_partial_named.tsv, gtex_share_null.tsv,
gtex_specificity_numbers.json
"""
import gzip
import io
import zipfile

import numpy as np
import pandas as pd
from scipy import stats

from common import DL, PUBLIC, RES, write_json, write_tsv

MATCH = 1.5        # expression window (fold) for matched genes
MIN_TPM = 0.5      # mean TPM filter for the partial-correlation ranking
TOP = 50           # top genes tested for cell-type enrichment
MODEL = ["CD8B", "KLRF1"]
NAMED = {"STAB2": "littoral", "FHOD1": "littoral", "LYVE1": "littoral", "VWF": "endothelial", "CD36": "littoral",
         "SPIC": "control", "CD5L": "control", "MS4A1": "control"}


def lg(x):
    return np.log2(x + 0.1)


def read_gct_all(path):
    """All genes of a GTEx GCT file: returns (TPM array samples x genes, gene table with ENSG id and symbol)."""
    with gzip.open(path, "rt") as fh:
        fh.readline(); fh.readline()
        df = pd.read_csv(fh, sep="\t")
    df = df[~df["Name"].str.contains("_PAR_Y")].copy()
    df["ensg"] = df["Name"].str.split(".").str[0]
    if df["ensg"].duplicated().any():
        raise RuntimeError("duplicated Ensembl ids after removing PAR_Y rows")
    genes = df[["ensg", "Description"]].rename(columns={"Description": "gene"}).reset_index(drop=True)
    tpm = df.drop(columns=["Name", "Description", "ensg"]).to_numpy(dtype=float).T
    return tpm, genes


def residualize(X, Y):
    coef, *_ = np.linalg.lstsq(X, Y, rcond=None)
    return Y - X @ coef


def matched(means, i, pool):
    """Indices in pool (excluding i) whose mean TPM is within MATCH-fold of gene i's."""
    m = means[i]
    sel = pool[(means[pool] >= m / MATCH) & (means[pool] <= m * MATCH)]
    return sel[sel != i]


def hpa_spleen_max():
    """For each gene (ENSG), the HPA v26 spleen cluster with the highest nCPM and its cell type."""
    keep = []
    with zipfile.ZipFile(PUBLIC / "data/hpa/rna_single_cell_cluster.tsv.zip") as z:
        with z.open(z.namelist()[0]) as fh:
            for chunk in pd.read_csv(io.TextIOWrapper(fh), sep="\t", chunksize=500_000, dtype={"Cluster": str}):
                keep.append(chunk[chunk["Tissue"] == "spleen"])
    sp = pd.concat(keep, ignore_index=True)
    if sp.empty:
        raise RuntimeError("no spleen rows in HPA single-cell clusters")
    endo = sp[sp["Cell type"].str.contains("endothelial")]
    lc = endo[endo["Gene name"] == "STAB2"].sort_values("nCPM", ascending=False)["Cluster"].iloc[0]
    sp = sp.sort_values(["Gene", "nCPM", "Cluster"], ascending=[True, False, True])
    top = sp.drop_duplicates("Gene")
    top = top[top["nCPM"] > 0]
    out = top[["Gene", "Cluster", "Cell type", "nCPM"]].rename(
        columns={"Gene": "ensg", "Cluster": "hpa_max_cluster", "Cell type": "hpa_max_cell_type", "nCPM": "hpa_max_nCPM"})
    return out, lc


def main():
    tpm, genes = read_gct_all(DL / "gtex_v10/gene_tpm_v10_spleen.gct.gz")
    n = tpm.shape[0]
    idx = {}
    for i, g in enumerate(genes["gene"]):
        idx.setdefault(g, i)   # first occurrence of a symbol; the named genes are unique
    dup = genes["gene"][genes["gene"].duplicated()]
    if dup.isin(["CD8A", *MODEL, *NAMED]).any():
        raise RuntimeError("a named gene symbol occurs twice in the GTEx file")
    for g in ["CD8A", *MODEL, *NAMED]:
        if g not in idx:
            raise RuntimeError(f"{g} missing from the GTEx spleen file")
    means = tpm.mean(axis=0)
    y_lin = tpm[:, idx["CD8A"]]
    exclude = {idx[g] for g in ["CD8A", *MODEL]}

    # (i) Matched-gene null for the linear share model.
    X = np.c_[np.ones(n), tpm[:, [idx[g] for g in MODEL]]]
    ry = residualize(X, y_lin)
    all_pool = np.array([i for i in range(tpm.shape[1]) if i not in exclude and means[i] > 0])
    i_stab2 = idx["STAB2"]
    pool = matched(means, i_stab2, all_pool)
    cand = np.r_[i_stab2, pool]
    rg = residualize(X, tpm[:, cand])
    c = (rg * ry[:, None]).sum(axis=0) / (rg ** 2).sum(axis=0)
    share = c * tpm[:, cand].sum(axis=0) / y_lin.sum()
    s_stab2, s_null = share[0], share[1:]
    null_tab = pd.DataFrame({"gene": genes["gene"].to_numpy()[cand], "mean_tpm": means[cand], "share": share})
    null_tab["is_STAB2"] = null_tab["gene"] == "STAB2"
    write_tsv(null_tab.sort_values(["is_STAB2", "share"], ascending=[False, False]), RES / "gtex_share_null.tsv")

    # (ii) Partial correlations on the log scale.
    keep = np.array([i for i in range(tpm.shape[1]) if means[i] > MIN_TPM and i not in exclude])
    Xl = np.c_[np.ones(n), lg(tpm[:, [idx[g] for g in MODEL]])]
    ryl = residualize(Xl, lg(y_lin))
    rgl = residualize(Xl, lg(tpm[:, keep]))
    r = (rgl * ryl[:, None]).sum(axis=0) / np.sqrt((rgl ** 2).sum(axis=0) * (ryl ** 2).sum())
    pc = pd.DataFrame({"ensg": genes["ensg"].to_numpy()[keep], "gene": genes["gene"].to_numpy()[keep],
                       "mean_tpm": means[keep], "partial_r": r})
    hpa, lc_cluster = hpa_spleen_max()
    pc = pc.merge(hpa, on="ensg", how="left")
    pc["hpa_endothelial"] = pc["hpa_max_cell_type"].fillna("").str.contains("endothelial")
    pc["hpa_littoral"] = pc["hpa_max_cluster"] == lc_cluster
    pc = pc.sort_values(["partial_r", "ensg"], ascending=[False, True]).reset_index(drop=True)
    pc["rank"] = np.arange(1, len(pc) + 1)
    # Percentile of every gene among genes within MATCH-fold of its mean TPM.
    order = np.argsort(pc["mean_tpm"].to_numpy())
    mt = pc["mean_tpm"].to_numpy()[order]
    rv = pc["partial_r"].to_numpy()[order]
    pct = np.empty(len(pc))
    lo = np.searchsorted(mt, mt / MATCH, side="left")
    hi = np.searchsorted(mt, mt * MATCH, side="right")
    for k in range(len(pc)):
        win = np.r_[rv[lo[k]:k], rv[k + 1:hi[k]]]
        pct[order[k]] = 100 * (win < rv[k]).mean()
    pc["pct_matched"] = pct
    write_tsv(pc, RES / "gtex_partial_all.tsv")
    write_tsv(pc.head(25), RES / "gtex_partial_top.tsv")
    named = pc[pc["gene"].isin(list(NAMED))].copy()
    named["group"] = named["gene"].map(NAMED)
    named = named.set_index("gene").loc[list(NAMED)].reset_index()
    write_tsv(named, RES / "gtex_partial_named.tsv")

    # (iii) Enrichment of the top genes for an endothelial (or littoral) highest spleen cluster in HPA.
    ann = pc[pc["hpa_max_cell_type"].notna()]
    top = ann.head(TOP)
    out = {
        "n_spleen": int(n), "match_fold": MATCH, "min_tpm": MIN_TPM, "top_n": TOP,
        "share_STAB2": float(s_stab2), "share_null_n": int(len(s_null)),
        "share_null_median": float(np.median(s_null)),
        "share_null_frac_ge_STAB2": float((s_null >= s_stab2).mean()),
        "share_STAB2_pct": float(100 * (s_null < s_stab2).mean()),
        "partial_n_genes": int(len(pc)), "hpa_littoral_cluster": lc_cluster,
        "partial_top10": pc["gene"].head(10).tolist(),
        "partial_top10_r": [float(x) for x in pc["partial_r"].head(10)],
        "partial_top10_hpa": pc["hpa_max_cell_type"].head(10).fillna("none").tolist(),
    }
    for g in NAMED:
        row = pc[pc["gene"] == g].iloc[0]
        out[f"partial_r_{g}"] = float(row["partial_r"])
        out[f"partial_pct_{g}"] = float(row["pct_matched"])
        out[f"partial_rank_{g}"] = int(row["rank"])
    for col, key in [("hpa_endothelial", "endo"), ("hpa_littoral", "littoral")]:
        a = int(top[col].sum())
        b = TOP - a
        c_ = int(ann[col].sum()) - a
        d = len(ann) - TOP - c_
        odds, p = stats.fisher_exact([[a, b], [c_, d]], alternative="greater")
        out[f"top_{key}_n"] = a
        out[f"top_{key}_frac"] = a / TOP
        out[f"bg_{key}_frac"] = float(ann[col].mean())
        out[f"top_{key}_fisher_p"] = float(p)
        out[f"top_{key}_odds"] = float(odds)
    out["n_annotated"] = int(len(ann))
    # Sensitivity: the size of the top set.
    for t_n in (100, 200):
        t_top = ann.head(t_n)
        a = int(t_top["hpa_littoral"].sum())
        c_ = int(ann["hpa_littoral"].sum()) - a
        out[f"top{t_n}_littoral_frac"] = a / t_n
        out[f"top{t_n}_littoral_fisher_p"] = float(stats.fisher_exact(
            [[a, t_n - a], [c_, len(ann) - t_n - c_]], alternative="greater")[1])
    write_json(RES / "gtex_specificity_numbers.json", out)
    for k, v in out.items():
        print(k, v)
    print(pc.head(20)[["gene", "partial_r", "pct_matched", "hpa_max_cluster", "hpa_max_cell_type"]].to_string())
    print(named[["gene", "group", "partial_r", "pct_matched", "rank"]].to_string())


if __name__ == "__main__":
    main()
