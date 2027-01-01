"""Gene-level RNA pseudobulks for colonocytes and tumour epithelium (step 08a; input to the RNA tests R1-R3).

Public raw reads with cell barcodes are not available for these cohorts, so LTR10F-derived reads cannot be assigned to
cells here. These tests ask whether the nearest genes of accessible copies follow the copies' accessibility.

Inputs: Becker et al. 2022 snRNA-seq matrices (GSE201348) with the authors' RNA cell labels; Pelka et al. 2021 scRNA-seq
(GSE178341) with the authors' cluster and specimen tables; results/copy_table.tsv and the shuffled-interval accessibility
table from step 07.

Populations (pseudobulk per donor, CPM, then the mean over donors of log2(CPM + 1)):
  Becker  colonocytes = "Enterocytes" of normal donors B001 and B004; stem = "Stem" of the same samples;
          tumour = all labelled epithelial cells of CRC1, CRC2, CRC3 and A001-C-007
  Pelka   colonocytes = cE04 (Enterocyte 1) and cE05 (Enterocyte 2) of normal specimens;
          tumour = all epithelial (clTopLevel Epi) cells of tumour specimens

Writes DATA/ltr10f-colonocytes/rna_pseudobulk.tsv.gz (per gene and dataset: mean CPM and mean log2(CPM + 1) for each
population) and results/numbers_08a.json (cell and donor counts). Step 08b runs the tests.
"""
import gzip
import json
import re
import tarfile

import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from ltrlib import BASE, RES

DL = BASE / "dl"
NUM = {}

# ---------------------------------------------------------------- Becker snRNA-seq
lab = pd.concat([pd.read_csv(DL / f"becker_labels_rna/{c}_celltypes_rna.tsv", sep="\t").assign(compartment=c)
                 for c in ("epithelial", "stromal", "immune")], ignore_index=True)
lab["barcode"] = lab.Cell.str.split("_").str[-1]
NORMAL_SAMPLES = sorted(s for s in lab.Sample.unique() if re.match(r"B00[14]-A-", s))
TUMOUR_SAMPLES = ["A001-C-007", "CRC1_8810", "CRC2_15564", "CRC3_11773"]
epi = lab[lab.compartment == "epithelial"]
pops_b = {
    "colonocyte": epi[epi.Sample.isin(NORMAL_SAMPLES) & (epi.CellType == "Enterocytes")],
    "stem": epi[epi.Sample.isin(NORMAL_SAMPLES) & (epi.CellType == "Stem")],
    "tumour": epi[epi.Sample.isin(TUMOUR_SAMPLES)],
}
sums_b = {k: {} for k in pops_b}
genes_b = None
with tarfile.open(DL / "gse201348/GSE201348_RAW.tar") as tf:
    names = tf.getnames()
    for s in NORMAL_SAMPLES + TUMOUR_SAMPLES:
        pre = [n for n in names if re.match(rf"GSM\d+_{re.escape(s)}_", n)]
        fm = [n for n in pre if n.endswith("matrix.mtx.gz")]
        fb = [n for n in pre if n.endswith("barcodes.tsv.gz")]
        ff = [n for n in pre if n.endswith("features.tsv.gz")]
        if len(fm) != 1 or len(fb) != 1 or len(ff) != 1:
            raise SystemExit(f"matrix files for {s}: {pre}")
        X = sp.csc_matrix(scipy.io.mmread(gzip.GzipFile(fileobj=tf.extractfile(fm[0]))))  # genes x cells
        bc = pd.read_csv(tf.extractfile(fb[0]), header=None, compression="gzip")[0].str.replace(r"-\d+$", "",
                                                                                                regex=True)
        ft = pd.read_csv(tf.extractfile(ff[0]), header=None, sep="\t", compression="gzip")
        g = ft[1].astype(str).to_numpy()
        if genes_b is None:
            genes_b = g
        elif not np.array_equal(genes_b, g):
            raise SystemExit(f"feature order differs in {s}")
        idx = pd.Index(bc)
        for k, c in pops_b.items():
            cc = c[c.Sample == s]
            if cc.empty:
                continue
            j = idx.get_indexer(cc.barcode)
            if (j < 0).mean() > 0.1:
                print(f"warning: {s} {k}: {(j < 0).sum()} of {len(j)} labelled barcodes not in the matrix", flush=True)
            j = j[j >= 0]
            donor = cc.Donor.iloc[0]
            v = np.asarray(X[:, j].sum(1)).ravel()
            sums_b[k][donor] = sums_b[k].get(donor, 0) + v
            NUM[f"becker_rna_cells_{k}"] = NUM.get(f"becker_rna_cells_{k}", 0) + int(len(j))
        print("becker", s, X.shape, flush=True)

# ---------------------------------------------------------------- Pelka scRNA-seq
meta = pd.read_csv(DL / "gse178341/GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz")
clu = pd.read_csv(DL / "gse178341/GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz")
mc = meta.merge(clu, left_on="cellID", right_on="sampleID", how="inner")
if len(mc) != len(meta):
    raise SystemExit("Pelka metadata and cluster tables do not align")
sel_p = {
    "colonocyte": mc[(mc.SPECIMEN_TYPE == "N") & mc.cl295v11SubShort.isin(["cE04", "cE05"])],
    "tumour": mc[(mc.SPECIMEN_TYPE == "T") & (mc.clTopLevel == "Epi")],
}
with h5py.File(DL / "gse178341/GSE178341_crc10x_full_c295v4_submit.h5", "r") as h:
    grp = h["matrix"] if "matrix" in h else h[list(h.keys())[0]]
    bcs = pd.Index(grp["barcodes"][:].astype(str))
    feat = grp["features/name"][:].astype(str) if "features" in grp else grp["gene_names"][:].astype(str)
    shape = tuple(grp["shape"][:])
    indptr = grp["indptr"][:]
    print("pelka matrix", shape, len(bcs), flush=True)
    if shape[1] != len(bcs) or shape[0] != len(feat):
        raise SystemExit("unexpected Pelka matrix layout")
    # population x donor indicator over all cells, then one pass over the matrix in column blocks
    cols, keys = [], []
    for k, c in sel_p.items():
        j_all = bcs.get_indexer(c.cellID)
        if (j_all < 0).any():
            raise SystemExit(f"{(j_all < 0).sum()} Pelka {k} cells missing from the matrix")
        for pid in sorted(c.PID.unique()):
            keys.append((k, pid))
            cols.append(j_all[(c.PID == pid).to_numpy()])
        NUM[f"pelka_cells_{k}"] = int(len(c))
        NUM[f"pelka_donors_{k}"] = int(c.PID.nunique())
    ind_rows = np.concatenate(cols)
    ind_cols = np.concatenate([np.full(len(x), i) for i, x in enumerate(cols)])
    IND = sp.csr_matrix((np.ones(len(ind_rows)), (ind_rows, ind_cols)), shape=(shape[1], len(keys)))
    acc = np.zeros((shape[0], len(keys)))
    # the arrays are stored as one or two huge gzip chunks, so read each once rather than in slices
    data_all, ind_all = grp["data"][:], grp["indices"][:]
    nz = data_all[:1_000_000]
    if not np.allclose(nz, np.round(nz)):
        raise SystemExit("Pelka matrix does not hold integer counts")
    step = 20_000
    for s0 in range(0, shape[1], step):
        s1 = min(shape[1], s0 + step)
        sub = IND[s0:s1]
        if sub.nnz == 0:
            continue
        a, b = indptr[s0], indptr[s1]
        X = sp.csc_matrix((data_all[a:b], ind_all[a:b], indptr[s0:s1 + 1] - a),
                          shape=(shape[0], s1 - s0))
        acc += np.asarray((X @ sub).todense())
    del data_all, ind_all
    sums_p = {k: {} for k in sel_p}
    for i, (k, pid) in enumerate(keys):
        sums_p[k][pid] = acc[:, i]
    for k in sel_p:
        print("pelka", k, NUM[f"pelka_cells_{k}"], "cells", len(sums_p[k]), "donors", flush=True)


def summarise(sums, genes):
    """Per population: mean over donors of log2(CPM + 1) and mean CPM, indexed by gene symbol (first occurrence)."""
    out = {}
    for k, d in sums.items():
        cpm = np.vstack([v / v.sum() * 1e6 for v in d.values()])
        out[f"log2cpm_{k}"] = np.log2(cpm + 1).mean(0)
        out[f"cpm_{k}"] = cpm.mean(0)
    df = pd.DataFrame(out, index=genes)
    return df[~df.index.duplicated()]


eb = summarise(sums_b, genes_b)
ep = summarise(sums_p, feat)
NUM["becker_rna_donors_colonocyte"] = len(sums_b["colonocyte"])
NUM["becker_rna_donors_tumour"] = len(sums_b["tumour"])

pb = pd.concat([eb.add_prefix("becker_"), ep.add_prefix("pelka_")], axis=1)
pb.index.name = "gene"
pb.sort_index().to_csv(BASE / "rna_pseudobulk.tsv.gz", sep="\t", float_format="%.6g")
json.dump(NUM, open(RES / "numbers_08a.json", "w"), indent=1, sort_keys=True)
print(json.dumps(NUM, indent=1, sort_keys=True), flush=True)
