"""GSE310554 (prefrontal cortex; paired vascular-enriched and parenchymal nuclei preparations from control and
Alzheimer's disease donors): per-sample pseudo-bulks of endothelial and other nuclei.

Input: the GEO raw counts matrix (a dense gene x nucleus table) and the cell metadata table. Endothelial nuclei are the
authors' high-level label "Endothelial"; every other labelled nucleus counts as "other". A sample is one library
(orig.ident: one donor and one preparation). The matrix is read one gene line at a time. For each sample we write the
summed counts of endothelial nuclei, the number of endothelial nuclei with a nonzero count, and the summed counts of
other nuclei, per gene, together with the summed totals over all genes (which reproduce the authors' nCount_RNA).
Gene symbols are mapped to HGNC protein-coding symbols in 04c_brain_snrna.py.
"""
import gzip
import sys
import time

import numpy as np
import pandas as pd

from common import DL, INTER, RES, write_tsv

SRC = DL / "gse310554"
OUT = INTER / "gse310554"
OUT.mkdir(parents=True, exist_ok=True)
EC_LABEL = "Endothelial"


def parse_counts(a):
    """Parse one matrix line (bytes after the gene name, as uint8) of tab-separated non-negative integers. Raises on
    anything that is not an integer."""
    if a.size and a[-1] == 10:
        a = a[:-1]
    if a.size and a[-1] == 13:
        a = a[:-1]
    ends = np.r_[np.flatnonzero(a == 9), a.size]
    starts = np.r_[0, ends[:-1] + 1]
    lens = ends - starts
    d = a.astype(np.int16) - 48
    if ((d < 0) | (d > 9))[a != 9].any() or (lens == 0).any():
        raise ValueError("matrix line has a field that is not a non-negative integer")
    vals = np.zeros(len(ends), dtype=np.float64)
    for L in np.unique(lens):
        idx = np.flatnonzero(lens == L)
        acc = np.zeros(len(idx), dtype=np.int64)
        for j in range(L):
            acc = acc * 10 + d[starts[idx] + j]
        vals[idx] = acc
    return vals


def main(max_genes=None):
    """max_genes: read only the first lines of the matrix (a quick test; outputs go to a test folder)."""
    t0 = time.time()
    out, res = (OUT, RES) if max_genes is None else (OUT / "test", OUT / "test")
    out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(SRC / "GSE310554_cell_metadata.tsv.gz", sep="\t", low_memory=False,
                       dtype={"orig.ident": str, "barcode": str})
    lab = meta["highlevel_manual_annotations"].astype(str)
    print("nuclei", len(meta), "labels", lab.value_counts().to_dict(), flush=True)
    with gzip.open(SRC / "GSE310554_raw_counts_matrix.tsv.gz", "rb") as f:
        header = f.readline().decode().rstrip("\r\n").split("\t")
        cells = header[1:]                               # the first field is the gene-name column
        if len(cells) != len(meta):
            raise RuntimeError(f"matrix has {len(cells)} nuclei, metadata {len(meta)}")
        pos = pd.Series(np.arange(len(cells)), index=cells)
        meta["col"] = meta["barcode"].map(pos)
        if meta["col"].isna().any():
            raise RuntimeError(f"{int(meta['col'].isna().sum())} metadata barcodes are not in the matrix")
        meta["col"] = meta["col"].astype(int)
        samples = sorted(meta["orig.ident"].unique())
        sidx = pd.Categorical(meta["orig.ident"], categories=samples).codes
        is_ec = (lab == EC_LABEL).to_numpy()
        ec_cols, ec_s = meta["col"].to_numpy()[is_ec], sidx[is_ec]
        ot_cols, ot_s = meta["col"].to_numpy()[~is_ec], sidx[~is_ec]
        ns = len(samples)
        genes, ec_sum, ec_nex, ot_sum = [], [], [], []
        tot_ec = np.zeros(ns)
        tot_ot = np.zeros(ns)
        per_cell_total = np.zeros(len(cells))
        for k, line in enumerate(f):
            if max_genes is not None and k >= max_genes:
                break
            tab = line.index(b"\t")
            g = line[:tab].decode()
            v = parse_counts(np.frombuffer(line, dtype=np.uint8, offset=tab + 1))
            if v.size != len(cells):
                raise RuntimeError(f"gene line {k} ({g}) has {v.size} values")
            per_cell_total += v
            xe, xo = v[ec_cols], v[ot_cols]
            se = np.bincount(ec_s, weights=xe, minlength=ns)
            so = np.bincount(ot_s, weights=xo, minlength=ns)
            tot_ec += se
            tot_ot += so
            genes.append(g)
            ec_sum.append(se)
            ec_nex.append(np.bincount(ec_s, weights=(xe > 0).astype(np.float64), minlength=ns))
            ot_sum.append(so)
            if (k + 1) % 5000 == 0:
                print(f"genes read {k + 1}, {time.time() - t0:.0f} s", flush=True)
    print(f"genes read {len(genes)}, {time.time() - t0:.0f} s", flush=True)
    if len(set(genes)) != len(genes):
        print(f"WARNING: {len(genes) - len(set(genes))} duplicated gene names; they are summed later", flush=True)
    ratio = per_cell_total[meta["col"].to_numpy()] / meta["nCount_RNA"].to_numpy()
    print("recomputed totals / nCount_RNA: median", float(np.median(ratio)), "min", float(ratio.min()),
          "max", float(ratio.max()), flush=True)
    for name, arr in (("ec_sum", ec_sum), ("ec_nexpr", ec_nex), ("other_sum", ot_sum)):
        df = pd.DataFrame(np.vstack(arr), columns=samples)
        df.insert(0, "gene", genes)
        df.to_parquet(out / f"{name}.parquet", index=False)
    first = meta.groupby("orig.ident").agg(donor=("donor_ID", "first"), diagnosis=("diagnosis", "first"),
                                           prep=("prep", "first"), age=("age", "first"), sex=("sex", "first"))
    s = pd.DataFrame({"sample": samples,
                      "n_ec": np.bincount(ec_s, minlength=ns), "tot_ec": tot_ec,
                      "n_other": np.bincount(ot_s, minlength=ns), "tot_other": tot_ot})
    s = s.merge(first.reset_index().rename(columns={"orig.ident": "sample"}), on="sample", how="left")
    write_tsv(s, res / "gse310554_samples.tsv", sort="sample")
    print("samples", ns, "endothelial nuclei", int(is_ec.sum()), flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else None)
