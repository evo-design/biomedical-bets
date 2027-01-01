"""Step 01: read the merged GEO release of GSE246987 and test whether any two sample blocks are the same.

Inputs : DATA/geo/GSE246987_counts.txt.gz (dense text, genes x cells, values log1p of processed counts; the header
         holds column numbers 1..N, so cells are matched to metadata rows by position) and
         DATA/geo/GSE246987_metadata.txt.gz (barcode with sample suffix, batch, group, sample block, author cluster).
Outputs: results/identity.json          block layout, SHA-256 of each block of the flagged pair, element-wise comparison
         results/block_pairs.tsv        for all 231 block pairs: shared barcodes (suffix removed) and shared cells by
                                        exact content hash
         results/content_dups.tsv       every content hash carried by more than one cell, by block pair
         WORK/merged_counts.npz         cells x genes sparse matrix of integer counts (round(expm1(value)))
         WORK/merged_genes.txt          gene names in matrix order
The SHA-256 of a block is taken over the text lines "gene<TAB>v1<TAB>...<TAB>vn\n" (header removed), the same bytes
that `gzip -dc | tail -n +2 | cut -f1,<block columns> | sha256sum` would hash.
"""
import gzip
import hashlib
import itertools
import json

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import COUNTS, META, RES, WORK, COPY_BLOCK, SOURCE_BLOCK

RES.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(META, sep="\t", index_col=0)
meta.columns = [c.replace(".", "_") for c in meta.columns]
# cells per block and cluster: all that step 03 needs from the metadata, so it can run from results/ alone
(meta.groupby(["orig_ident", "cluster"]).size().rename("cells").reset_index()
 .to_csv(RES / "cell_counts.tsv", sep="\t", index=False))
n_cells = len(meta)
ident = meta["orig_ident"].to_numpy()
# blocks must be contiguous runs of columns
ranges = {}
for i, s in enumerate(ident):
    if s in ranges:
        assert ranges[s][1] == i - 1, f"block {s} is not contiguous"
        ranges[s][1] = i
    else:
        ranges[s] = [i, i]
blocks = sorted(ranges)
a0, a1 = ranges[COPY_BLOCK]
b0, b1 = ranges[SOURCE_BLOCK]
bc = np.array([x.rsplit("_", 1)[0] for x in meta.index])

hA, hB = hashlib.sha256(), hashlib.sha256()
genes, indptr, indices, data = [], [0], [], []
nz_a = nz_b = 0
diff_rows = diff_fields = 0
max_dev = 0.0
with gzip.open(COUNTS, "rb") as f:
    head = f.readline().rstrip(b"\r\n").split(b"\t")
    assert head[0] == b"gene_name" and len(head) == n_cells + 1, (head[0], len(head), n_cells)
    assert [h.decode() for h in head[1:]] == [str(i) for i in range(1, n_cells + 1)], "unexpected counts header"
    for gi, line in enumerate(f):
        line = line.rstrip(b"\r\n")
        fields = line.split(b"\t")
        assert len(fields) == n_cells + 1, (gi, len(fields))
        g = fields[0]
        fa = fields[1 + a0:2 + a1]
        fb = fields[1 + b0:2 + b1]
        hA.update(g + b"\t" + b"\t".join(fa) + b"\n")
        hB.update(g + b"\t" + b"\t".join(fb) + b"\n")
        if fa != fb:
            diff_rows += 1
            diff_fields += sum(1 for x, y in zip(fa, fb) if x != y)
        v = np.fromstring(line[len(g) + 1:], sep="\t")
        assert v.size == n_cells, (gi, v.size)
        nz = np.flatnonzero(v)
        nz_a += int(((nz >= a0) & (nz <= a1)).sum())
        nz_b += int(((nz >= b0) & (nz <= b1)).sum())
        x = np.expm1(v[nz])
        r = np.round(x)
        if nz.size:
            max_dev = max(max_dev, float(np.abs(x - r).max()))
        genes.append(g.decode().strip('"'))
        indices.append(nz.astype(np.int32))
        data.append(r.astype(np.int32))
        indptr.append(indptr[-1] + nz.size)
        if (gi + 1) % 5000 == 0:
            print(gi + 1, "genes read", flush=True)

G = sp.csr_matrix((np.concatenate(data), np.concatenate(indices), np.array(indptr, dtype=np.int64)),
                  shape=(len(genes), n_cells))
del data, indices
X = G.T.tocsr()
del G
X.sort_indices()
sp.save_npz(WORK / "merged_counts.npz", X, compressed=False)
(WORK / "merged_genes.txt").write_text("\n".join(genes) + "\n")

# exact per-cell content hashes (gene indices and integer counts)
chash = np.empty(n_cells, dtype=object)
for j in range(n_cells):
    s, e = X.indptr[j], X.indptr[j + 1]
    chash[j] = hashlib.sha1(X.indices[s:e].tobytes() + X.data[s:e].tobytes()).hexdigest()
ch = pd.DataFrame({"hash": chash, "block": ident})
multi = ch[ch.duplicated("hash", keep=False)]
grp = multi.groupby("hash")["block"]
dup_groups = pd.DataFrame({"blocks": grp.agg(lambda s: ";".join(sorted(set(s)))), "n_cells": grp.size()})
cd = (dup_groups.groupby("blocks").agg(n_hashes=("n_cells", "size"), n_cells=("n_cells", "sum"))
      .reset_index().sort_values("blocks"))
cd.to_csv(RES / "content_dups.tsv", sep="\t", index=False)

sets_bc = {k: set(bc[ranges[k][0]:ranges[k][1] + 1]) for k in blocks}
sets_h = {k: set(chash[ranges[k][0]:ranges[k][1] + 1]) for k in blocks}
rows = []
for x, y in itertools.combinations(blocks, 2):
    rows.append([x, y, len(sets_bc[x]), len(sets_bc[y]), len(sets_bc[x] & sets_bc[y]), len(sets_h[x] & sets_h[y])])
bp = pd.DataFrame(rows, columns=["block_a", "block_b", "n_a", "n_b", "shared_barcodes", "shared_content_hashes"])
bp.to_csv(RES / "block_pairs.tsv", sep="\t", index=False)

pa = slice(a0, a1 + 1)
pb = slice(b0, b1 + 1)
res = {
    "cells": int(n_cells), "genes": len(genes), "nonzeros": int(X.nnz),
    "max_abs_expm1_minus_round": max_dev,
    "blocks": {k: {"first_column": ranges[k][0] + 1, "last_column": ranges[k][1] + 1,
                   "cells": ranges[k][1] - ranges[k][0] + 1} for k in blocks},
    "copy_block": COPY_BLOCK, "source_block": SOURCE_BLOCK,
    "sha256_copy_block": hA.hexdigest(), "sha256_source_block": hB.hexdigest(),
    "fields_per_block": len(genes) * (a1 - a0 + 1),
    "differing_rows": diff_rows, "differing_fields": diff_fields,
    "nonzeros_copy_block": nz_a, "nonzeros_source_block": nz_b,
    "same_barcodes_same_order": bool((bc[pa] == bc[pb]).all()),
    "same_cluster_labels": bool((meta["cluster"].to_numpy()[pa] == meta["cluster"].to_numpy()[pb]).all()),
    "differing_entries_integer_matrix": int((X[pa] != X[pb]).nnz),
    "cells_with_shared_content_hash": int(len(multi)),
    "content_hash_groups": int(multi["hash"].nunique()),
}
json.dump(res, open(RES / "identity.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: v for k, v in res.items() if k != "blocks"}, indent=1))
print(cd.head(50).to_string(index=False))
