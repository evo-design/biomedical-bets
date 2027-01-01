"""Step 03. Reads of every skip and inclusion junction of the internal coding exons in GTEx v8 (recount3), pooled per
GTEx sub-tissue (SMTSD).

For each recount3 GTEx project the MatrixMarket count file is streamed once; only rows of target junctions are kept.
Per junction and sub-tissue: total reads, samples with >= 1 read and samples with >= 2 reads. Junctions are matched on
chromosome, first and last intronic base (strand ignored; duplicates on both strands are summed).

Usage: python 03_junctions.py [n_workers [PROJECT ...]]
Outputs: $BB_DATA/natural-skip-screen/jcounts/<PROJECT>.tsv.gz and <PROJECT>.samples.tsv; _COMPLETE when
every project has been counted in one run
"""
import gzip
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.csv as pacsv

from common import BIG, JX, R3, read_tsv, write_tsv

PROJECTS = sorted(p.name for p in R3.iterdir() if p.is_dir())


def targets():
    ex = read_tsv(BIG / "exons.tsv.gz", usecols=["chrom", "skip_s", "skip_e", "il_s", "il_e", "ir_s", "ir_e"])
    t = pd.concat([ex[["chrom", f"{k}_s", f"{k}_e"]].set_axis(["chrom", "start", "end"], axis=1)
                   for k in ("skip", "il", "ir")]).drop_duplicates()
    return t


def one(p):
    out = JX / f"{p}.tsv.gz"
    d = R3 / p
    T = targets()
    rr = pd.read_csv(d / f"gtex.junctions.{p}.ALL.RR.gz", sep="\t", usecols=["chromosome", "start", "end"],
                     dtype={"chromosome": str, "start": np.int64, "end": np.int64})
    rr.columns = ["chrom", "start", "end"]
    rr["row"] = np.arange(1, len(rr) + 1)          # MatrixMarket rows are 1-based
    hit = rr.merge(T, on=["chrom", "start", "end"])
    if hit.empty:
        raise RuntimeError(f"{p}: no target junctions found; coordinate convention mismatch?")
    ids = pd.read_csv(d / f"gtex.junctions.{p}.ALL.ID.gz", sep="\t")["rail_id"].to_numpy()
    md = pd.read_csv(d / f"gtex.gtex.{p}.MD.gz", sep="\t", usecols=["rail_id", "SMTSD"], dtype={"SMTSD": str})
    t_of = dict(zip(md.rail_id, md.SMTSD))
    col_t = np.array([t_of.get(r) or "NA" for r in ids])
    if (col_t == "NA").any():
        print(f"WARNING {p}: {(col_t == 'NA').sum()} samples without SMTSD", flush=True)
    levels, code = np.unique(col_t, return_inverse=True)
    nl = len(levels)
    tidx = np.full(len(rr) + 2, -1, dtype=np.int64)       # MatrixMarket row -> index of the target junction row
    tidx[hit.row.to_numpy()] = np.arange(len(hit))
    nt = len(hit)
    reads = np.zeros(nt * nl, dtype=np.int64)
    n1 = np.zeros(nt * nl, dtype=np.int64)
    n2 = np.zeros(nt * nl, dtype=np.int64)
    # serial reader: a threaded reader parses ahead of this loop and can hold a whole matrix in memory
    opts = pacsv.ReadOptions(skip_rows=3, column_names=["r", "c", "v"], block_size=1 << 26, use_threads=False)
    popts = pacsv.ParseOptions(delimiter="\t")
    copts = pacsv.ConvertOptions(column_types={"r": pa.int64(), "c": pa.int64(), "v": pa.int64()})
    nnz = 0
    with pa.input_stream(str(d / f"gtex.junctions.{p}.ALL.MM.gz"), compression="gzip") as fh:
        for b in pacsv.open_csv(fh, read_options=opts, parse_options=popts, convert_options=copts):
            r = b.column(0).to_numpy()
            nnz += len(r)
            ti = tidx[r]
            m = ti >= 0
            if m.any():
                v = b.column(2).to_numpy()[m]
                key = ti[m] * nl + code[b.column(1).to_numpy()[m] - 1]
                reads += np.bincount(key, weights=v, minlength=nt * nl).astype(np.int64)
                n1 += np.bincount(key, minlength=nt * nl)
                n2 += np.bincount(key, weights=(v >= 2), minlength=nt * nl).astype(np.int64)
    with gzip.open(d / f"gtex.junctions.{p}.ALL.MM.gz", "rt") as fh:
        fh.readline(), fh.readline()
        n_rows, n_cols, n_nz = map(int, fh.readline().split())
    if nnz != n_nz or n_cols != len(ids) or n_rows != len(rr):
        raise RuntimeError(f"{p}: MatrixMarket size mismatch (entries {nnz} vs {n_nz}; columns {n_cols} vs {len(ids)})")
    k = np.flatnonzero(n1)
    agg = pd.DataFrame({"chrom": hit.chrom.to_numpy()[k // nl], "start": hit.start.to_numpy()[k // nl],
                        "end": hit.end.to_numpy()[k // nl], "smtsd": levels[k % nl],
                        "reads": reads[k], "n_ge1": n1[k], "n_ge2": n2[k]})
    agg = agg.groupby(["chrom", "start", "end", "smtsd"], as_index=False)[["reads", "n_ge1", "n_ge2"]].sum()
    agg = agg.sort_values(["chrom", "start", "end", "smtsd"])
    write_tsv(pd.DataFrame({"smtsd": levels, "n_samples": np.bincount(code)}), JX / f"{p}.samples.tsv")
    write_tsv(agg, out)
    return f"{p}: {len(rr)} junctions, {len(hit)} targets present, {nnz} entries, {len(ids)} samples, {len(levels)} sub-tissues"


def main():
    JX.mkdir(parents=True, exist_ok=True)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    todo = sys.argv[2:] or PROJECTS
    size = {p: (R3 / p / f"gtex.junctions.{p}.ALL.MM.gz").stat().st_size for p in todo}
    order = sorted(todo, key=lambda p: -size[p])   # largest first
    print(f"{len(order)} projects, {n} workers", flush=True)
    done = JX / "_COMPLETE"
    done.unlink(missing_ok=True)
    with Pool(n) as pool:
        for msg in pool.imap_unordered(one, order):
            print(msg, flush=True)
    if set(order) == set(PROJECTS):
        done.write_text("\n".join(sorted(PROJECTS)) + "\n")


if __name__ == "__main__":
    main()
