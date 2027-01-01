"""Checks of the 16 GEO samples of GSE264331: file and content hashes of each count matrix, sex-chromosome genes, and
how well each matrix's spot depth fits each sample's tissue mask (and each low-resolution image).

Content digest: SHA-256 over the barcodes, feature IDs and names, counts, indices, column pointers and shape of the
sparse matrix, so two files with different bytes but the same counts share a digest. Mask fit: Mann-Whitney AUC of
total UMIs per spot (or detected genes per spot) for spots the mask marks in tissue against the rest. Image fit: AUC
of image darkness at each spot centre for the same split. Donor identifiers in the file names are not written out;
each file is described by its dbGaP slide-sample name and capture area.
"""
import gzip
import hashlib
import io
import json
import re

import h5py
import numpy as np
import pandas as pd
from PIL import Image

from common import D, auc, write

S = D / "samples"
Y_GENES = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"]

# GEO sample records: title and disease state
soft = (D / "geo" / "samples_soft.txt").read_text().split("^SAMPLE = ")[1:]
meta = {}
for blk in soft:
    gsm = blk.split("\n")[0].strip()
    meta[gsm] = dict(title=re.search(r"!Sample_title = (.*)", blk).group(1).strip(),
                     label=re.search(r"disease state: (.*)", blk).group(1).strip(),
                     last_update=re.search(r"!Sample_last_update_date = (.*)", blk).group(1).strip())
gsms = sorted(meta)
assert len(gsms) == 16


def one(gsm, pattern):
    m = sorted(S.glob(f"{gsm}_*{pattern}"))
    assert len(m) == 1, (gsm, pattern, m)
    return m[0]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


rows, spots, masks, dark = [], {}, {}, {}
for gsm in gsms:
    p = one(gsm, "raw_feature_bc_matrix.h5")
    m = re.match(r"GSM\d+_[^-]+-(Vis\d)_(S\d)_([0-9A-Z]+)_raw_feature_bc_matrix\.h5$", p.name)
    slide, samp, area = m.groups()
    with h5py.File(p, "r") as f:
        lib = ";".join(x.decode() for x in np.atleast_1d(f.attrs["library_ids"]))
        g = f["matrix"]
        bc, data, ind, ptr, shape = (g[k][:] for k in ("barcodes", "data", "indices", "indptr", "shape"))
        fid, fname = g["features"]["id"][:], g["features"]["name"][:]
    h = hashlib.sha256()
    for a in (bc, fid, fname, data, ind, ptr, shape):
        h.update(np.ascontiguousarray(a).tobytes())
    cs = np.concatenate([[0], np.cumsum(data.astype(np.int64))])
    depth = cs[ptr[1:]] - cs[ptr[:-1]]
    spots[gsm] = pd.DataFrame({"depth": depth.astype(float), "genes": np.diff(ptr).astype(float)},
                              index=pd.Index([b.decode() for b in bc]))
    names = np.array([x.decode() for x in fname])
    total = float(data.sum())
    gene_sum = lambda gl: float(data[np.isin(ind, np.where(np.isin(names, gl))[0])].sum())
    assert set(Y_GENES + ["XIST"]) <= set(names)
    pos = pd.read_csv(one(gsm, "tissue_positions.csv.gz"), header=None)
    if not str(pos.iloc[0, 1]).isdigit():
        pos = pos.iloc[1:]
    pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    pos = pos.set_index("barcode").astype(int)
    masks[gsm] = pos.in_tissue
    # image darkness at spot centres (3 x 3 pixel mean in the low-resolution image)
    sf = json.load(gzip.open(one(gsm, "scalefactors_json.json.gz"), "rt"))["tissue_lowres_scalef"]
    img = np.asarray(Image.open(io.BytesIO(gzip.open(one(gsm, "tissue_lowres_image.png.gz"), "rb").read())).convert("L"),
                     dtype=float)
    rr = np.clip(np.round(pos.pxl_row.values * sf).astype(int), 0, img.shape[0] - 1)
    cc = np.clip(np.round(pos.pxl_col.values * sf).astype(int), 0, img.shape[1] - 1)
    v = np.zeros(len(rr))
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            v += img[np.clip(rr + dr, 0, img.shape[0] - 1), np.clip(cc + dc, 0, img.shape[1] - 1)]
    dark[gsm] = pd.Series(255 - v / 9, index=pos.index)
    rows.append(dict(gsm=gsm, title=meta[gsm]["title"], label=meta[gsm]["label"], last_update=meta[gsm]["last_update"],
                     file_dbgap=f"{slide}_{samp}", file_area=area, library_ids=lib, file_bytes=p.stat().st_size,
                     file_sha256=sha(p), content_sha256=h.hexdigest(), barcodes=int(shape[1]), total_umi=int(total),
                     in_tissue=int(pos.in_tissue.sum()), mask_sha256=sha(one(gsm, "tissue_positions.csv.gz")),
                     xist_cpm=gene_sum(["XIST"]) / total * 1e6, y_cpm=gene_sum(Y_GENES) / total * 1e6))
F = pd.DataFrame(rows)
write(F, "files.tsv")
print(F.drop(columns=["file_sha256", "content_sha256", "mask_sha256", "library_ids"]).to_string(index=False))
print("distinct file SHA-256:", F.file_sha256.nunique(), "| distinct content digests:", F.content_sha256.nunique(),
      "| distinct mask files:", F.mask_sha256.nunique())

# 16 x 16 fits: rows are matrices (or images), columns are masks
fit = {k: pd.DataFrame(index=gsms, columns=gsms, dtype=float) for k in ("depth", "genes", "image")}
for gm in gsms:
    for gk in gsms:
        mk = masks[gk]
        common = spots[gm].index.intersection(mk.index)
        lab = mk.loc[common].values == 1
        fit["depth"].loc[gm, gk] = auc(spots[gm].loc[common, "depth"].values, lab)
        fit["genes"].loc[gm, gk] = auc(spots[gm].loc[common, "genes"].values, lab)
        common = dark[gm].index.intersection(mk.index)
        fit["image"].loc[gm, gk] = auc(dark[gm].loc[common].values, mk.loc[common].values == 1)
for k, t in fit.items():
    t.index.name = "row_sample"
    write(t, f"fit_{k}.tsv", index=True, float_format="%.10g")

# Per-spot depth of the two matrices that share a digest and of one pair of sequential sections, for the figure
dup = F[F.content_sha256.duplicated(keep=False)].gsm.tolist()
assert len(dup) == 2, dup
ctrl = F[F.title.isin(["Vis5-1A", "Vis5-1B"])].gsm.tolist()
pairs = []
for name, (a, b) in (("duplicate", dup), ("sequential", ctrl)):
    common = spots[a].index.intersection(spots[b].index)
    pairs.append(pd.DataFrame({"pair": name, "barcode": common, "depth_a": spots[a].loc[common, "depth"].values,
                               "depth_b": spots[b].loc[common, "depth"].values,
                               "in_tissue_a": masks[a].reindex(common).values}))
pairs = pd.concat(pairs)
pairs = pairs[pairs.in_tissue_a == 1].drop(columns="in_tissue_a")
write(pairs.sort_values(["pair", "barcode"]), "spot_pairs.tsv")
