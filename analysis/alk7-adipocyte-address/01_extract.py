"""Step 1 (SLURM): reduce the two large single-cell inputs to compact matrices.

HPA v26 single-cell clusters: rna_single_cell_cluster.tsv (about 24 million rows of gene x cluster) becomes two wide
matrices (genes x clusters) of nCPM and read counts, plus a cluster table (tissue, cluster, cell type).

Emont et al. 2022 human white adipose snRNA-seq (GEO GSE176171, Hs10X, 137,684 nuclei): each nucleus is scaled to
counts per 10,000 (CP10K) using its total counts over all genes; we then take the mean CP10K and the fraction of nuclei
with at least one read for every gene in each author cell type (cell_type__custom), overall, per depot (fat__type) and
per biosample.

Outputs (under DATA/alk7-adipocyte-address/intermediate/): hpa_ncpm.parquet, hpa_reads.parquet, emont_*.parquet,
emont_per_sample.npz; small tables under results/: hpa_clusters.tsv, emont_samples.tsv, emont_cell_types.tsv.
"""
import gzip
import os
import zipfile

import numpy as np
import pandas as pd

from common import DL, INT, RES, write_tsv

# For a quick smoke test only: EXTRACT_TEST_LIMIT=N stops each reader after about N rows (outputs are then partial).
LIMIT = int(os.environ.get("EXTRACT_TEST_LIMIT", "0"))


def hpa():
    path = DL / "hpa" / "rna_single_cell_cluster.tsv.zip"
    zf = zipfile.ZipFile(path)
    (name,) = [n for n in zf.namelist() if n.endswith(".tsv")]
    genes, gnames, clusters, clinfo = {}, {}, {}, []
    G_MAX, C_MAX = 30000, 2000
    ncpm = np.full((G_MAX, C_MAX), np.nan, dtype=np.float32)
    reads = np.full((G_MAX, C_MAX), -1, dtype=np.int64)
    nrow = 0
    with zf.open(name) as fh:
        for ch in pd.read_csv(fh, sep="\t", chunksize=2_000_000,
                              dtype={"Gene": str, "Gene name": str, "Tissue": str, "Cluster": str, "Cell type": str,
                                     "Read count": np.int64, "nCPM": np.float64}):
            key = (ch["Tissue"] + "|" + ch["Cluster"]).to_numpy()
            for t, c, ct in ch[["Tissue", "Cluster", "Cell type"]].drop_duplicates().itertuples(index=False):
                k = t + "|" + c
                if k not in clusters:
                    clusters[k] = len(clusters)
                    clinfo.append((k, t, c, ct))
            for g, gn in ch[["Gene", "Gene name"]].drop_duplicates().itertuples(index=False):
                if g not in genes:
                    genes[g] = len(genes)
                    gnames[g] = gn
            gi = pd.Series(ch["Gene"].to_numpy()).map(genes).to_numpy()
            ci = pd.Series(key).map(clusters).to_numpy()
            if np.isfinite(ncpm[gi, ci]).any():
                raise SystemExit("duplicate gene x cluster rows in the HPA file")
            ncpm[gi, ci] = ch["nCPM"].to_numpy()
            reads[gi, ci] = ch["Read count"].to_numpy()
            nrow += len(ch)
            print("HPA rows read", nrow, "genes", len(genes), "clusters", len(clusters), flush=True)
            if LIMIT and nrow >= LIMIT:
                break
    ng, nc = len(genes), len(clusters)
    ncpm, reads = ncpm[:ng, :nc], reads[:ng, :nc]
    if np.isnan(ncpm).any():
        print(f"WARNING: {int(np.isnan(ncpm).sum())} gene x cluster cells missing from the HPA file", flush=True)
    gid = list(genes)
    cols = sorted(clusters, key=clusters.get)
    idx = pd.Index(gid, name="gene_id")
    pd.DataFrame(ncpm, index=idx, columns=cols).sort_index().to_parquet(INT / "hpa_ncpm.parquet")
    pd.DataFrame(reads, index=idx, columns=cols).sort_index().to_parquet(INT / "hpa_reads.parquet")
    pd.DataFrame({"gene_id": gid, "gene_name": [gnames[g] for g in gid]}).sort_values("gene_id").to_parquet(
        INT / "hpa_genes.parquet", index=False)
    cl = pd.DataFrame(clinfo, columns=["key", "tissue", "cluster", "cell_type"]).sort_values("key")
    write_tsv(cl, RES / "hpa_clusters.tsv")
    print("HPA done:", ng, "genes x", nc, "clusters", flush=True)


def emont():
    d = DL / "geo"
    feat = pd.read_csv(d / "GSE176171_Hs10X.counts.features.tsv.gz", sep="\t", header=None,
                       names=["ens", "sym", "kind"])
    feat["ens0"] = feat.ens.str.split(".").str[0]
    bcs = pd.read_csv(d / "GSE176171_Hs10X.counts.barcodes.tsv.gz", header=None)[0].to_numpy()
    meta = pd.read_csv(d / "GSE176171_cell_metadata.tsv.gz", sep="\t",
                       usecols=["cell_id", "biosample_id", "donor_id", "fat__type", "cell_type__custom"])
    meta = meta.set_index("cell_id").reindex(bcs)
    if meta.cell_type__custom.isna().any():
        raise SystemExit(f"{int(meta.cell_type__custom.isna().sum())} barcodes have no metadata row")
    ng, nc = len(feat), len(bcs)
    types, tcode = np.unique(meta.cell_type__custom.to_numpy().astype(str), return_inverse=True)
    samples, scode = np.unique(meta.biosample_id.to_numpy().astype(str), return_inverse=True)
    depots, dcode = np.unique(meta.fat__type.to_numpy().astype(str), return_inverse=True)
    nt, ns, nd = len(types), len(samples), len(depots)

    with gzip.open(d / "GSE176171_Hs10X.counts.mtx.gz", "rt") as fh:
        skip = 0
        line = fh.readline(); skip += 1
        while line.startswith("%"):
            line = fh.readline(); skip += 1
        nr, ncc, nnz = map(int, line.split())
    if (nr, ncc) != (ng, nc):
        raise SystemExit(f"matrix shape {(nr, ncc)} does not match features/barcodes {(ng, nc)}")
    G = np.empty(nnz, dtype=np.int32); C = np.empty(nnz, dtype=np.int32); V = np.empty(nnz, dtype=np.float32)
    tot = np.zeros(nc)
    pos = 0
    for ch in pd.read_csv(d / "GSE176171_Hs10X.counts.mtx.gz", sep=" ", header=None, skiprows=skip,
                          names=["g", "c", "v"], dtype={"g": np.int32, "c": np.int32, "v": np.float32},
                          chunksize=20_000_000, compression="gzip"):
        n = len(ch)
        G[pos:pos + n] = ch.g.to_numpy() - 1
        C[pos:pos + n] = ch.c.to_numpy() - 1
        V[pos:pos + n] = ch.v.to_numpy()
        tot += np.bincount(C[pos:pos + n], weights=V[pos:pos + n], minlength=nc)
        pos += n
        print("Emont entries read", pos, "of", nnz, flush=True)
        if LIMIT and pos >= LIMIT:
            G, C, V = G[:pos], C[:pos], V[:pos]
            break
    if pos != nnz and not LIMIT:
        raise SystemExit(f"read {pos} entries, header says {nnz}")
    if (tot <= 0).any() and not LIMIT:
        raise SystemExit("nuclei with zero total counts")
    cp = (V.astype(np.float64) / tot[C] * 1e4)
    del V

    def agg(code, ncat):
        flat = G.astype(np.int64) * ncat + code[C]
        s = np.bincount(flat, weights=cp, minlength=ng * ncat).reshape(ng, ncat)
        k = np.bincount(flat, minlength=ng * ncat).reshape(ng, ncat)
        return s, k

    idx = pd.Index(feat.ens0, name="gene_id")
    n_type = np.bincount(tcode, minlength=nt)
    s, k = agg(tcode, nt)
    pd.DataFrame(s / n_type, index=idx, columns=types).to_parquet(INT / "emont_type_mean.parquet")
    pd.DataFrame(k / n_type, index=idx, columns=types).to_parquet(INT / "emont_type_frac.parquet")
    feat[["ens0", "ens", "sym"]].rename(columns={"ens0": "gene_id"}).to_parquet(INT / "emont_genes.parquet", index=False)

    # depot x type
    dt = dcode * nt + tcode
    n_dt = np.bincount(dt, minlength=nd * nt)
    s, _ = agg(dt, nd * nt)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = s / n_dt
    cols = [f"{dep}|{t}" for dep in depots for t in types]
    pd.DataFrame(m, index=idx, columns=cols).to_parquet(INT / "emont_depot_type_mean.parquet")

    # sample x type (mean CP10K per gene), kept as float32 in an npz
    st = scode * nt + tcode
    n_st = np.bincount(st, minlength=ns * nt)
    s, _ = agg(st, ns * nt)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = (s / n_st).astype(np.float32).reshape(ng, ns, nt)
    np.savez_compressed(INT / "emont_per_sample.npz", mean=m, samples=samples, types=types,
                        n=n_st.reshape(ns, nt), gene_id=feat.ens0.to_numpy().astype(str))

    sm = (meta.assign(n=1).groupby(["biosample_id", "donor_id", "fat__type"], observed=True)
          .agg(nuclei=("n", "sum"), adipocytes=("cell_type__custom", lambda x: int((x == "adipocyte").sum())))
          .reset_index().sort_values("biosample_id"))
    write_tsv(sm, RES / "emont_samples.tsv")
    ct = pd.DataFrame({"cell_type": types, "nuclei": n_type})
    for j, dep in enumerate(depots):
        ct[f"nuclei_{dep}"] = n_dt[j * nt:(j + 1) * nt]
    write_tsv(ct, RES / "emont_cell_types.tsv")
    print("Emont done:", ng, "genes,", nc, "nuclei,", nt, "types,", ns, "samples, depots", list(depots), flush=True)


if __name__ == "__main__":
    hpa()
    emont()
