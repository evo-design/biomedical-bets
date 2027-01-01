#!/usr/bin/env python3
"""Quantify CD28 / Cd28 expression in NK cells vs CD4 T cells and negative controls across mouse and human atlases.

Reads public bulk RNA-seq (ImmGen ULI, Haemopedia mouse/human, HPA v26, Monaco, Schmiedel/DICE), single-cell RNA-seq
(AIDA Phase 1 v1, OneK1K streamed directly from raw .h5ad counts), surface protein atlases (Hao 2021 CITE-seq,
Triana 2021 BD Rhapsody AbSeq), and mass-spectrometry proteomes (Kim 2014 via PaxDb v6.1).

Writes sorted deterministic TSV tables into results/.
"""
import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import DATA, WORK, RES, CD28_ENSG, CD28_ENSMUSG, CD28_MOUSE_SYM, QC_ENSGS

RES.mkdir(exist_ok=True)


def analyze_bulk_rna():
    rows = []

    # 1. Human bulk immune datasets from HPA v26
    hpa_specs = [
        ("HPA_blood", DATA / "hpa/rna_immune_cell.tsv.zip", "nTPM", "NK-cell", "naive CD4 T-cell"),
        ("Monaco", DATA / "hpa/rna_immune_cell_monaco.tsv.zip", "nTPM", "NK-cell", "naive CD4 T-cell"),
        ("Schmiedel", DATA / "hpa/rna_immune_cell_schmiedel.tsv.zip", "TPM", "NK-cell", "naive CD4 T-cell"),
    ]
    for name, path, valcol, nk_ct, cd4_ct in hpa_specs:
        df = pd.read_csv(path, sep="\t")
        piv = df.pivot_table(index="Gene", columns="Immune cell", values=valcol, aggfunc="mean")
        piv = piv.drop(columns=[c for c in piv.columns if c == "total PBMC"], errors="ignore")
        piv = piv[piv.max(axis=1) > 0]
        rk = piv.rank(axis=0, pct=True)
        for ct in sorted(piv.columns):
            rows.append(dict(
                species="human", dataset=name, unit=valcol, celltype=ct,
                value=float(piv.at[CD28_ENSG, ct]),
                pct_rank=float(rk.at[CD28_ENSG, ct]),
                n_genes=int(piv.shape[0]),
            ))

    # 2. Haemopedia human RNA-seq (RPKM)
    hh = pd.read_csv(DATA / "haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz", sep="\t", index_col=0)
    hh.index = hh.index.astype(str).str.split(".").str[0]
    hh = hh[~hh.index.duplicated()]
    hh = hh.T.groupby([c.rsplit(".", 1)[0] for c in hh.columns]).mean().T
    hh = hh[hh.max(axis=1) > 0]
    rk_hh = hh.rank(axis=0, pct=True)
    for ct in sorted(hh.columns):
        rows.append(dict(
            species="human", dataset="Haemopedia_human", unit="RPKM", celltype=ct,
            value=float(hh.at[CD28_ENSG, ct]),
            pct_rank=float(rk_hh.at[CD28_ENSG, ct]),
            n_genes=int(hh.shape[0]),
        ))

    # 3. Haemopedia mouse RNA-seq (TPM)
    hm = pd.read_csv(DATA / "haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz", sep="\t", index_col=0)
    hm.index = hm.index.astype(str).str.split(".").str[0]
    hm = hm[~hm.index.duplicated()]
    hm = hm.T.groupby([c.rsplit("-", 1)[0] for c in hm.columns]).mean().T
    hm = hm[hm.max(axis=1) > 0]
    rk_hm = hm.rank(axis=0, pct=True)
    for ct in sorted(hm.columns):
        rows.append(dict(
            species="mouse", dataset="Haemopedia_mouse", unit="TPM", celltype=ct,
            value=float(hm.at[CD28_ENSMUSG, ct]),
            pct_rank=float(rk_hm.at[CD28_ENSMUSG, ct]),
            n_genes=int(hm.shape[0]),
        ))

    # 4. ImmGen ULI mouse RNA-seq (raw counts -> per-sample CPM -> population mean)
    im = pd.read_csv(DATA / "immgen/GSE109125_Genes_count_table.tsv.gz", sep="\t").set_index("GeneSymbol")
    im = im.groupby(level=0).sum()
    cpm = im.div(im.sum(axis=0), axis=1) * 1e6
    pops = [c.split("#")[0] for c in cpm.columns]
    im_pop = cpm.T.groupby(pops).mean().T
    im_pop = im_pop[im_pop.max(axis=1) > 0]
    rk_im = im_pop.rank(axis=0, pct=True)
    for ct in sorted(im_pop.columns):
        rows.append(dict(
            species="mouse", dataset="ImmGen_ULI", unit="CPM", celltype=ct,
            value=float(im_pop.at[CD28_MOUSE_SYM, ct]),
            pct_rank=float(rk_im.at[CD28_MOUSE_SYM, ct]),
            n_genes=int(im_pop.shape[0]),
        ))

    df_bulk = pd.DataFrame(rows)
    df_bulk.to_csv(RES / "bulk_rna_cd28.tsv", sep="\t", index=False, float_format="%.6g")
    print("bulk_rna_cd28:", len(df_bulk), "rows", flush=True)


def read_h5_cat(grp):
    if isinstance(grp, h5py.Group) and "categories" in grp and "codes" in grp:
        cats = [x.decode() if isinstance(x, bytes) else str(x) for x in grp["categories"][:]]
        codes = grp["codes"][:]
        return np.array([cats[c] if c >= 0 else "" for c in codes], dtype=object)
    vals = grp[:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in vals], dtype=object)


# Input sizes quoted on the page (cells, donors, antibody panels), written to results/dataset_sizes.tsv by main().
SIZES = []


def stream_h5ad_pseudobulk(path, use_raw, ct_col, dataset_name, chunk_size=50000):
    """Stream CSR raw counts in chunks to compute exact donor x celltype CPMs for CD28 and QC markers."""
    with h5py.File(path, "r") as f:
        donors = read_h5_cat(f["obs"]["donor_id"])
        celltypes = read_h5_cat(f["obs"][ct_col])
        vg = f["raw/var"] if use_raw else f["var"]
        idx_k = vg.attrs.get("_index", "_index")
        if isinstance(idx_k, bytes):
            idx_k = idx_k.decode()
        ens_ids = [
            (x.decode() if isinstance(x, bytes) else str(x)).split(".")[0]
            for x in vg[idx_k][:]
        ]
        gene_idx = {sym: ens_ids.index(ens) for sym, ens in QC_ENSGS.items() if ens in ens_ids}
        assert "CD28" in gene_idx, f"CD28 missing in {dataset_name}"
        target_cols = np.array(sorted(gene_idx.values()), dtype=np.int64)
        col_to_sym = {idx: sym for sym, idx in gene_idx.items()}

        xg = f["raw/X"] if use_raw else f["X"]
        n_cells = int(xg.attrs["shape"][0])
        indptr = xg["indptr"][:]
        indices_ds = xg["indices"]
        data_ds = xg["data"]

        tot_umi = np.zeros(n_cells, dtype=np.float64)
        gene_counts = {sym: np.zeros(n_cells, dtype=np.float64) for sym in gene_idx}
        max_nonint = 0.0

        for start in range(0, n_cells, chunk_size):
            end = min(start + chunk_size, n_cells)
            p0, p1 = int(indptr[start]), int(indptr[end])
            c_idx = indices_ds[p0:p1]
            c_dat = data_ds[p0:p1].astype(np.float64)
            if len(c_dat):
                diff = float(np.max(np.abs(c_dat - np.round(c_dat))))
                if diff > max_nonint:
                    max_nonint = diff
            local_ptr = indptr[start : end + 1] - p0
            # Exact row sums via reduceat over non-empty rows
            lens = np.diff(local_ptr)
            nonempty = lens > 0
            if nonempty.any():
                tot_umi[start:end][nonempty] = np.add.reduceat(c_dat, local_ptr[:-1][nonempty])
            # Extract counts for target marker columns
            mask = np.isin(c_idx, target_cols)
            if mask.any():
                hit_pos = np.nonzero(mask)[0]
                hit_rows = np.searchsorted(local_ptr[1:], hit_pos, side="right")
                hit_cols = c_idx[hit_pos]
                hit_vals = c_dat[hit_pos]
                for col, sym in col_to_sym.items():
                    cm = hit_cols == col
                    if cm.any():
                        np.add.at(gene_counts[sym], start + hit_rows[cm], hit_vals[cm])

    assert max_nonint < 1e-6, f"{dataset_name} raw matrix is non-integer: max diff {max_nonint}"

    df_cells = pd.DataFrame({"donor": donors, "celltype": celltypes, "tot_umi": tot_umi})
    for sym, arr in gene_counts.items():
        df_cells[sym] = arr
    df_cells["n_cells"] = 1

    pb = df_cells.groupby(["donor", "celltype"], sort=True, observed=True).sum().reset_index()
    pb = pb[pb["n_cells"] >= 10].copy()
    for sym in gene_counts:
        pb[f"{sym}_cpm"] = pb[sym] / pb["tot_umi"] * 1e6

    # Summarize per cell type across donors (require >= 3 donors with >= 10 cells)
    ct_rows = []
    for ct, grp in pb.groupby("celltype", sort=True):
        if len(grp) < 3:
            continue
        rec = dict(
            dataset=dataset_name, celltype=ct,
            n_donors=int(len(grp)), n_cells=int(grp["n_cells"].sum()),
            cd28_mean_donor_cpm=float(grp["CD28_cpm"].mean()),
            cd28_median_donor_cpm=float(grp["CD28_cpm"].median()),
            cd28_pooled_cpm=float(grp["CD28"].sum() / grp["tot_umi"].sum() * 1e6),
            cd3d_mean_donor_cpm=float(grp["CD3D_cpm"].mean()),
            nkg7_mean_donor_cpm=float(grp["NKG7_cpm"].mean()),
            cd14_mean_donor_cpm=float(grp["CD14_cpm"].mean()),
        )
        ct_rows.append(rec)
    ct_df = pd.DataFrame(ct_rows)
    SIZES.append(dict(dataset=dataset_name, n_cells=n_cells, n_donors=int(len(set(donors))), n_antibodies=0))
    print(f"{dataset_name}: {n_cells:,} cells, {len(ct_df)} cell types, max_nonint={max_nonint:.1g}", flush=True)
    return pb, ct_df


def analyze_scrna():
    aida_pb, aida_ct = stream_h5ad_pseudobulk(
        DATA / "aida/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad", True, "author_cell_type", "AIDA"
    )
    ok_pb, ok_ct = stream_h5ad_pseudobulk(
        DATA / "onek1k/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad", False, "predicted.celltype.l2", "OneK1K"
    )
    pd.concat([aida_ct, ok_ct], ignore_index=True).to_csv(
        RES / "scrna_celltype_cd28.tsv", sep="\t", index=False, float_format="%.6g"
    )

    # Paired per-donor NK vs naive CD4 T CPMs (donors with >= 10 cells of both)
    donor_rows = []
    for ds, pb, nk_ct, cd4_ct in [
        ("AIDA", aida_pb, "CD16+_NK", "CD4+_T_naive"),
        ("OneK1K", ok_pb, "NK", "CD4 Naive"),
    ]:
        nk = pb[pb.celltype == nk_ct].set_index("donor")
        c4 = pb[pb.celltype == cd4_ct].set_index("donor")
        common = sorted(nk.index.intersection(c4.index))
        for d in common:
            n_v = float(nk.at[d, "CD28_cpm"])
            c_v = float(c4.at[d, "CD28_cpm"])
            donor_rows.append(dict(
                dataset=ds, donor=d,
                nk_n_cells=int(nk.at[d, "n_cells"]),
                cd4_n_cells=int(c4.at[d, "n_cells"]),
                nk_cpm=n_v, cd4_cpm=c_v,
                ratio=(n_v / c_v) if c_v > 0 else np.nan,
            ))
    pd.DataFrame(donor_rows).to_csv(RES / "scrna_donor_nk_vs_cd4.tsv", sep="\t", index=False, float_format="%.6g")


def analyze_hao_citeseq():
    H = DATA / "hao"
    X = scipy.io.mmread(H / "GSM5008738_ADT_3P-matrix.mtx.gz")
    feat = pd.read_csv(H / "GSM5008738_ADT_3P-features.tsv.gz", sep="\t", header=None)[0].tolist()
    bc = pd.read_csv(H / "GSM5008738_ADT_3P-barcodes.tsv.gz", sep="\t", header=None)[0].tolist()
    SIZES.append(dict(dataset="Hao_3P_ADT", n_cells=len(bc), n_donors=0, n_antibodies=len(feat)))
    meta = pd.read_csv(H / "GSE164378_sc.meta.data_3P.csv.gz", index_col=0)
    X = sp.csc_matrix(X)
    if X.shape[0] != len(feat):
        X = X.T.tocsc()
    Xd = np.asarray(X.todense(), dtype=np.float64)  # features x cells

    # Per-cell centered log1p and Seurat CLR (margin = cells)
    lg = np.log1p(Xd)
    cen = lg - lg.mean(axis=0, keepdims=True)
    geo = np.exp(lg.sum(axis=0, keepdims=True) / Xd.shape[0])
    clr = np.log1p(Xd / geo)

    i_cd28 = feat.index("CD28")
    i_cd14 = feat.index("CD14")
    lab = meta.reindex(bc)["celltype.l2"].values
    donor = meta.reindex(bc)["donor"].astype(str).values
    ok = pd.notna(lab)

    df = pd.DataFrame({
        "celltype": lab[ok], "donor": donor[ok],
        "cd28_centred": cen[i_cd28, ok], "cd28_clr": clr[i_cd28, ok], "cd28_raw": Xd[i_cd28, ok],
        "cd14_centred": cen[i_cd14, ok],
    })
    ct_df = df.groupby("celltype", sort=True).agg(
        n_cells=("cd28_centred", "size"),
        cd28_centred=("cd28_centred", "mean"),
        cd28_clr=("cd28_clr", "mean"),
        cd28_raw=("cd28_raw", "mean"),
        cd14_centred=("cd14_centred", "mean"),
    ).reset_index()
    ct_df.to_csv(RES / "hao_adt_cd28.tsv", sep="\t", index=False, float_format="%.6g")

    # Per-donor NK protein fraction across all 8 donors in Hao 2021
    drows = []
    for grp_name, sub in [("all", df)] + [(d, g) for d, g in df.groupby("donor", sort=True)]:
        g = sub.groupby("celltype").mean(numeric_only=True)
        n_ct = sub["celltype"].value_counts()
        rec = dict(donor=grp_name, n_nk=int(n_ct.get("NK", 0)), n_cd4_naive=int(n_ct.get("CD4 Naive", 0)),
                   n_cd14_mono=int(n_ct.get("CD14 Mono", 0)))
        for metric in ("cd28_centred", "cd28_clr", "cd28_raw"):
            nk = float(g.loc["NK", metric])
            mo = float(g.loc["CD14 Mono", metric])
            c4 = float(g.loc["CD4 Naive", metric])
            rec[f"{metric}_nk"] = nk
            rec[f"{metric}_mono"] = mo
            rec[f"{metric}_cd4n"] = c4
            rec[f"{metric}_frac"] = (nk - mo) / (c4 - mo)
        drows.append(rec)
    pd.DataFrame(drows).to_csv(RES / "hao_donor_fractions.tsv", sep="\t", index=False, float_format="%.6g")
    print("hao_adt_cd28:", len(ct_df), "cell types;", len(df), "cells", flush=True)


def analyze_triana_abseq():
    T = WORK / "triana"
    rows, frac_rows = [], []
    for ds, ctcol, grpcol in [("Healthy", "CellTypes", "Batch"), ("200AB_projected", "ct", "Batch")]:
        d = T / ds
        meta = pd.read_csv(d / "meta.tsv", sep="\t", index_col=0, low_memory=False)
        abf = [l.strip() for l in open(d / "AB_counts_features.txt")]
        abc = [l.strip() for l in open(d / "AB_counts_cells.txt")]
        rnf = [l.strip() for l in open(d / "RNA_counts_features.txt")]
        rnc = [l.strip() for l in open(d / "RNA_counts_cells.txt")]
        assert abc == rnc, f"cell mismatch in {ds}"
        SIZES.append(dict(dataset=f"Triana_{ds}", n_cells=len(abc), n_donors=0, n_antibodies=len(abf)))
        meta = meta.loc[abc]
        AB = sp.csr_matrix(scipy.io.mmread(d / "AB_counts.mtx.gz").T).astype(np.float64).toarray()
        RN = sp.csr_matrix(scipy.io.mmread(d / "RNA_counts.mtx.gz").T).astype(np.float64)

        lg = np.log1p(AB)
        cen = lg - lg.mean(axis=1, keepdims=True)
        gm = np.exp(lg.sum(axis=1, keepdims=True) / AB.shape[1])
        clr = np.log1p(AB / gm)

        ia = abf.index("CD28-AB")
        ir = rnf.index("CD28")
        ct = meta[ctcol].astype(str).values
        grp_vals = meta[grpcol].astype(str).values
        groups = [("all", np.ones(len(meta), dtype=bool))] + [
            (gn, grp_vals == gn) for gn in sorted(set(grp_vals))
        ]
        for gn, mask in groups:
            for c in sorted(set(ct[mask])):
                m = mask & (ct == c)
                n = int(m.sum())
                if n < 10:
                    continue
                sub_rn = RN[m, ir].toarray().ravel()
                rows.append(dict(
                    dataset=ds, group=gn, celltype=c, n_cells=n,
                    cd28_centred=float(cen[m, ia].mean()),
                    cd28_clr=float(clr[m, ia].mean()),
                    cd28_raw=float(AB[m, ia].mean()),
                    cd28_rna_det=float((sub_rn > 0).mean()),
                ))
        sub_df = pd.DataFrame([r for r in rows if r["dataset"] == ds])
        need = ["CD56dimCD16+ NK cells", "Classical Monocytes", "CD4+ naive T cells"]
        for gn, g in sub_df.groupby("group", sort=True):
            gs = g.set_index("celltype")
            if not all(x in gs.index for x in need):
                continue
            rec = dict(
                dataset=ds, group=gn,
                n_nk=int(gs.loc[need[0], "n_cells"]),
                n_mono=int(gs.loc[need[1], "n_cells"]),
                n_cd4n=int(gs.loc[need[2], "n_cells"]),
                nk_rna_det=float(gs.loc[need[0], "cd28_rna_det"]),
                cd4n_rna_det=float(gs.loc[need[2], "cd28_rna_det"]),
            )
            for metric in ("cd28_centred", "cd28_clr"):
                nk, mo, c4 = (float(gs.loc[x, metric]) for x in need)
                rec[f"{metric}_nk"] = nk
                rec[f"{metric}_mono"] = mo
                rec[f"{metric}_cd4n"] = c4
                rec[f"{metric}_frac"] = (nk - mo) / (c4 - mo)
            frac_rows.append(rec)

    pd.DataFrame(rows).to_csv(RES / "triana_abseq_cd28.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(frac_rows).to_csv(RES / "triana_fractions.tsv", sep="\t", index=False, float_format="%.6g")
    print("triana_abseq_cd28:", len(rows), "rows;", len(frac_rows), "group fractions", flush=True)


def analyze_paxdb():
    P = DATA / "paxdb"
    files = [
        ("CD4 T cells", "9606-Adult_CD4Tcells_Kim_2014_SEQUEST.txt"),
        ("NK cells", "9606-Adult_NKcells_Kim_2014_SEQUEST.txt"),
        ("B cells", "9606-Adult_Bcells_Kim_2014_SEQUEST.txt"),
        ("Monocytes", "9606-Adult_Monocytes_Kim_2014_SEQUEST.txt"),
    ]
    markers = ["CD28", "CD3D", "CD3E", "CD4", "NCAM1", "NKG7", "PRF1", "GNLY", "MS4A1", "CD14"]
    rows = []
    for ct, fn in files:
        df = pd.read_csv(P / fn, sep="\t", comment="#", names=["gene", "ensp", "ppm", "spectral_count"])
        df["ppm"] = pd.to_numeric(df["ppm"], errors="coerce")
        df["rank_pct"] = df["ppm"].rank(pct=True)
        n_prot = len(df)
        for m in markers:
            hit = df[df["gene"] == m]
            if len(hit):
                r = hit.iloc[0]
                rows.append(dict(
                    celltype=ct, gene=m, detected=True,
                    ppm=float(r["ppm"]), spectral_count=int(r["spectral_count"]),
                    rank_pct=float(r["rank_pct"]), n_proteins=n_prot,
                ))
            else:
                rows.append(dict(
                    celltype=ct, gene=m, detected=False,
                    ppm=0.0, spectral_count=0, rank_pct=np.nan, n_proteins=n_prot,
                ))
    pd.DataFrame(rows).to_csv(RES / "paxdb_kim2014.tsv", sep="\t", index=False, float_format="%.6g")
    print("paxdb_kim2014:", len(rows), "marker rows", flush=True)


def main():
    analyze_bulk_rna()
    analyze_scrna()
    analyze_hao_citeseq()
    analyze_triana_abseq()
    analyze_paxdb()
    pd.DataFrame(SIZES).sort_values("dataset").to_csv(RES / "dataset_sizes.tsv", sep="\t", index=False)
    print("done")


if __name__ == "__main__":
    main()
