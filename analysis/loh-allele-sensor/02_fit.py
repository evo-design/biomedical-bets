"""Per-gene beta-binomial fits of single-cell allele fractions in four public F1 hybrid mouse datasets.

    python 02_fit.py <ncpu>

D1: 682 male CAST/EiJ x C57BL/6J fibroblasts, Smart-seq3 (Johnsson et al. 2022).
D2: 224 female reciprocal-cross fibroblasts, earlier Smart-seq3 protocol (Larsson et al. 2019).
D3: male F1 embryonic stem cells, earlier protocol (Larsson et al. 2019).
D4: control-siRNA fibroblasts of the Smart-seq3 siRNA screen (Johnsson et al. 2022).
Writes WORK/fits_<ds>.tsv.gz (every fitted gene) and WORK/cells_<ds>.json (cells used).
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pyreadr

import common as C

NCPU = int(sys.argv[1]) if len(sys.argv) > 1 else 1
gt = pd.read_csv(C.WORK / "gene_table.tsv.gz", sep="\t", index_col=0)


def map_symbols(df):
    """Map symbol-indexed rows to Ensembl mouse gene IDs through unique gene names of the annotation."""
    nm = gt.reset_index()[["GeneStableID", "GeneName"]].dropna()
    cnt = nm.GeneName.value_counts()
    uniq = nm[nm.GeneName.map(cnt) == 1].set_index("GeneName").GeneStableID
    ids = df.index.map(uniq)
    df = df[~pd.isna(ids)].copy()
    df.index = ids[~pd.isna(ids)]
    return df[~df.index.duplicated(keep=False)]


def load(ds):
    if ds == "D1":
        c = pd.read_csv(C.DL / "lncRNAs_bursting/ss3_n682_fibs_umiCountsC57.csv", index_col=0)
        k = pd.read_csv(C.DL / "lncRNAs_bursting/ss3_n682_fibs_umiCountsCast.csv", index_col=0)
    elif ds == "D2":
        c = map_symbols(pd.read_csv(C.DL / "txburst/SS3_c57_UMIs_concat.csv", index_col=0))
        k = map_symbols(pd.read_csv(C.DL / "txburst/SS3_cast_UMIs_concat.csv", index_col=0))
    elif ds == "D3":
        c = map_symbols(pd.read_csv(C.DL / "txburst/SS3_c57_UMIs_mESC.csv", index_col=0))
        k = map_symbols(pd.read_csv(C.DL / "txburst/SS3_cast_UMIs_mESC.csv", index_col=0))
    elif ds == "D4":
        meta = pyreadr.read_r(str(C.DL / "lncRNAs_bursting/ss3_n4298_fibs_siKD_meta.rds"))[None]
        sel = meta[(meta.siRNA.astype(str) == "siCont") & (meta.experimentalPASS.astype(str).str.upper() == "TRUE")]
        cells = sorted(set(sel.Sample.astype(str)))
        c = pyreadr.read_r(str(C.DL / "lncRNAs_bursting/ss3_n4298_fibs_siKD_umiC57.rds"))[None]
        k = pyreadr.read_r(str(C.DL / "lncRNAs_bursting/ss3_n4298_fibs_siKD_umiCast.rds"))[None]
        c = c[[x for x in c.columns if x in cells]]
        k = k[[x for x in k.columns if x in cells]]
    kset = set(k.columns)
    cells = [x for x in c.columns if x in kset]
    gset = set(k.index)
    genes = [x for x in c.index if x in gset]
    if not cells or not genes:
        raise RuntimeError(f"{ds}: no paired cells or genes")
    return c.loc[genes, cells].astype(float), k.loc[genes, cells].astype(float)


def per_gene(args):
    gid, a, b, check = args
    ok = ~np.isnan(a) & ~np.isnan(b)
    a, b = a[ok], b[ok]
    n = a + b
    m = n >= 1
    a, b, n = a[m], b[m], n[m]
    rec = dict(gene=gid, n_cells_ge1=int(m.sum()), n_cells_ge5=int((n >= 5).sum()),
               mean_n=float(n.mean()) if n.size else 0.0, total_c57=float(a.sum()), total_cast=float(b.sum()))
    if rec["n_cells_ge5"] < C.FIT_MIN_CELLS5:
        return rec
    f = C.fit_bb(a, b)
    rec.update({k: f[k] for k in ("mu", "s", "rho", "alpha", "beta", "mu_pooled", "p_lrt", "converged")})
    rec.update(C.beta_tails(f["alpha"], f["beta"]))
    if check:  # observed against expected tails, only for genes that pass the human filters (slow)
        rc = C.raw_tail_check(a, b, f, nmin=20)
        rec.update({"raw20_" + k: v for k, v in rc.items()})
    return rec


def ln_gene(args):
    gid, a, b = args
    ok = ~np.isnan(a) & ~np.isnan(b)
    a, b = a[ok], b[ok]
    m = (a + b) >= 1
    return dict(gene=gid, **C.fit_ln(a[m], b[m]))


if __name__ == "__main__":
    C.WORK.mkdir(parents=True, exist_ok=True)
    for ds in ("D1", "D2", "D3", "D4"):
        t0 = time.time()
        Cm, Km = load(ds)
        json.dump(dict(cells=list(map(str, Cm.columns)), n_genes_paired=int(Cm.shape[0])),
                  open(C.WORK / f"cells_{ds}.json", "w"))
        Cv, Kv = Cm.values, Km.values
        pre = set(gt.index[gt.H1 & gt.H2 & gt.autosomal & (gt.imprinted.fillna("") == "") & gt.ensembl_gene_id.notna()])
        jobs = [(g, Cv[i], Kv[i], g in pre) for i, g in enumerate(Cm.index)]
        with Pool(NCPU) as p:
            recs = p.map(per_gene, jobs, chunksize=50)
        res = pd.DataFrame(recs).set_index("gene").sort_index()
        res["fitted"] = res["rho"].notna()
        res.to_csv(C.WORK / f"fits_{ds}.tsv.gz", sep="\t", compression="gzip")
        print(f"[{ds}] cells {Cm.shape[1]} genes {Cm.shape[0]} fitted {int(res.fitted.sum())} ({time.time() - t0:.0f} s)",
              flush=True)
        if ds == "D1":
            # logit-normal sensitivity fits for the human-filtered candidates
            cand = sorted(pre)
            pos = {g: i for i, g in enumerate(Cm.index)}
            lj = [(g, Cv[pos[g]], Kv[pos[g]]) for g in cand if g in pos and bool(res.loc[g, "fitted"])]
            with Pool(NCPU) as p:
                lrec = p.map(ln_gene, lj, chunksize=4)
            pd.DataFrame(lrec).set_index("gene").sort_index().to_csv(C.WORK / "ln_D1.tsv.gz", sep="\t", compression="gzip")
            print(f"[D1] logit-normal fits {len(lrec)} ({time.time() - t0:.0f} s)", flush=True)
