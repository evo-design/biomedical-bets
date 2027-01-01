"""Step 02: compare the merged blocks with the 103 per-sample files deposited in GSE246987_RAW.tar, and scan the
per-sample files themselves for repeats.

Inputs : DATA/geo/raw/ (22 RNA libraries as 10x barcodes/features/matrix files; 20 T-cell and 17 B-cell receptor
         contig annotation files), WORK/merged_counts.npz and WORK/merged_genes.txt from step 01, the merged metadata.
Outputs: results/raw_member_sha256.tsv   SHA-256 of every archive member, and groups of identical members
         results/barcode_overlaps.tsv    every merged block against every per-sample file: barcodes shared (the
                                         block's sample suffix removed)
         results/block_vs_file_r.tsv     every merged block against every RNA file with >= 20 shared barcodes: median
                                         per-cell Pearson r between the merged counts and the deposited raw counts,
                                         over up to 500 shared cells (fixed seed) and genes whose symbol is unique in both
         results/rna_files.tsv           per RNA file: barcodes, cells passing the paper's QC (200-6,000 detected genes
                                         and under 15% mitochondrial counts), repeated cells within the file
         results/rna_pairs.tsv           per pair of RNA files: cells (passing QC) with identical content in both
         results/vdj_pairs.tsv           per pair of receptor files: identical contig records shared
         results/vdj_to_rna.tsv          per receptor file: share of its barcodes found in each RNA file (best and own)
"""
import gzip
import hashlib
import itertools
import re

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import META, RAW, RES, WORK, file_key

RES.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(0)

# archive members
members = sorted(p.name for p in RAW.iterdir() if p.is_file() and not p.name.startswith("."))
sha = []
for m in members:
    h = hashlib.sha256()
    with open(RAW / m, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    sha.append([m, h.hexdigest(), (RAW / m).stat().st_size])
S = pd.DataFrame(sha, columns=["member", "sha256", "bytes"])
S["n_members_with_this_sha256"] = S.groupby("sha256")["member"].transform("size")
S.to_csv(RES / "raw_member_sha256.tsv", sep="\t", index=False)
print("archive members", len(S), "members sharing a digest", int((S.n_members_with_this_sha256 > 1).sum()), flush=True)

rna = sorted({re.sub(r"_matrix\.mtx\.gz$", "", m) for m in members if m.endswith("_matrix.mtx.gz")})
vdj = sorted(m for m in members if "contig_annotations" in m)

meta = pd.read_csv(META, sep="\t", index_col=0)
meta.columns = [c.replace(".", "_") for c in meta.columns]
meta["bc"] = [x.rsplit("_", 1)[0] for x in meta.index]
blocks = sorted(meta.orig_ident.unique())
block_idx = {k: np.flatnonzero(meta.orig_ident.to_numpy() == k) for k in blocks}
block_bc = {k: meta.bc.to_numpy()[block_idx[k]] for k in blocks}
X = sp.load_npz(WORK / "merged_counts.npz").tocsr()
genes = pd.Index((WORK / "merged_genes.txt").read_text().split("\n")[:-1])
assert X.shape == (len(meta), len(genes))
gpos = pd.Series(np.arange(len(genes)), index=genes)
gpos = gpos[~gpos.index.duplicated(keep=False)]

ov_rows, r_rows, file_rows, hashes = [], [], [], {}
for s in rna:
    bcs = pd.read_csv(RAW / f"{s}_barcodes.tsv.gz", sep="\t", header=None)[0].to_numpy()
    ft = pd.read_csv(RAW / f"{s}_features.tsv.gz", sep="\t", header=None)
    M = scipy.io.mmread(str(RAW / f"{s}_matrix.mtx.gz")).tocsc().astype(np.int64)  # features x barcodes
    assert M.shape == (len(ft), len(bcs)), (s, M.shape)
    sym = ft[1].to_numpy()
    mito = np.array([str(x).startswith("MT-") for x in sym])
    ngenes = np.diff(M.indptr)
    tot = np.asarray(M.sum(0)).ravel()
    mt = np.asarray(M[mito].sum(0)).ravel()
    pct_mt = np.where(tot > 0, 100 * mt / np.maximum(tot, 1), 0)
    qc = (ngenes >= 200) & (ngenes <= 6000) & (pct_mt < 15)
    hs = []
    for j in np.flatnonzero(qc):
        a, z = M.indptr[j], M.indptr[j + 1]
        hs.append(hashlib.sha1(M.indices[a:z].astype(np.int32).tobytes() + M.data[a:z].astype(np.int32).tobytes()).hexdigest())
    hs = np.array(hs, dtype=object)
    hashes[s] = set(hs)
    file_rows.append([s, file_key(s), len(bcs), int(qc.sum()), int(len(hs) - len(set(hs))), int(M.nnz)])
    sbc = set(bcs)
    for k in blocks:
        ov_rows.append([s, "rna", k, len(sbc), len(block_bc[k]), int(np.isin(block_bc[k], bcs).sum())])
    # per-cell correlation between merged counts and the deposited raw counts
    fs = pd.Series(np.arange(len(sym)), index=sym)
    fs = fs[~fs.index.duplicated(keep=False)]
    common_genes = gpos.index.intersection(fs.index)
    mcols, fcols = gpos[common_genes].to_numpy(), fs[common_genes].to_numpy()
    Mt = M.T.tocsr()
    bpos = pd.Series(np.arange(len(bcs)), index=bcs)
    for k in blocks:
        idx = block_idx[k]
        ok = np.flatnonzero(np.isin(block_bc[k], bcs))
        if len(ok) < 20:
            r_rows.append([k, s, len(ok), 0, np.nan])
            continue
        pick = np.sort(rng.choice(ok, 500, replace=False)) if len(ok) > 500 else ok
        A = X[idx[pick]][:, mcols].toarray().astype(np.float64)
        B = Mt[bpos[block_bc[k][pick]].to_numpy()][:, fcols].toarray().astype(np.float64)
        rs = [np.corrcoef(u, v)[0, 1] for u, v in zip(A, B) if u.std() > 0 and v.std() > 0]
        r_rows.append([k, s, len(ok), len(rs), float(np.median(rs))])
    print(s, file_rows[-1], flush=True)
    del M, Mt

for f in vdj:
    d = pd.read_csv(RAW / f, usecols=["barcode"])
    sbc = set(d.barcode)
    kind = "tcr" if "_vdj_t" in f else "bcr"
    for k in blocks:
        ov_rows.append([f, kind, k, len(sbc), len(block_bc[k]), int(np.isin(block_bc[k], list(sbc)).sum())])

OV = pd.DataFrame(ov_rows, columns=["file", "kind", "block", "n_file_barcodes", "n_block_cells", "shared"])
OV.to_csv(RES / "barcode_overlaps.tsv", sep="\t", index=False)
R = pd.DataFrame(r_rows, columns=["block", "rna_file", "shared_barcodes", "cells_used", "median_cell_r"])
R.to_csv(RES / "block_vs_file_r.tsv", sep="\t", index=False)
F = pd.DataFrame(file_rows, columns=["rna_file", "label", "n_barcodes", "n_pass_qc", "repeated_cells_within_file", "nnz"])
F.to_csv(RES / "rna_files.tsv", sep="\t", index=False)

pr = []
for x, y in itertools.combinations(rna, 2):
    pr.append([x, y, len(hashes[x] & hashes[y])])
pd.DataFrame(pr, columns=["file_a", "file_b", "shared_cells"]).to_csv(RES / "rna_pairs.tsv", sep="\t", index=False)

keys, vbc = {}, {}
for f in vdj:
    d = pd.read_csv(RAW / f)
    cdr = "cdr3_nt" if "cdr3_nt" in d.columns else "cdr3"
    k = (d["barcode"].astype(str) + "|" + d["contig_id"].astype(str) + "|" + d[cdr].astype(str) + "|" +
         d["umis"].astype(str) + "|" + d["reads"].astype(str))
    keys[f] = set(k)
    vbc[f] = set(d["barcode"])
vp = []
for x, y in itertools.combinations(vdj, 2):
    vp.append([x, y, len(keys[x] & keys[y])])
pd.DataFrame(vp, columns=["file_a", "file_b", "shared_contigs"]).to_csv(RES / "vdj_pairs.tsv", sep="\t", index=False)

rna_bc = {s: set(pd.read_csv(RAW / f"{s}_barcodes.tsv.gz", sep="\t", header=None)[0]) for s in rna}
vm = []
for f in vdj:
    fr = {s: len(vbc[f] & rna_bc[s]) / len(vbc[f]) for s in rna}
    best = max(fr, key=fr.get)
    own = [s for s in rna if file_key(s) == file_key(f)]
    vm.append([f, file_key(f), len(vbc[f]), best, fr[best], own[0] if own else "", fr[own[0]] if own else np.nan])
pd.DataFrame(vm, columns=["vdj_file", "label", "n_barcodes", "best_rna", "best_frac", "own_rna", "own_frac"]).to_csv(
    RES / "vdj_to_rna.tsv", sep="\t", index=False)
print("done", flush=True)
