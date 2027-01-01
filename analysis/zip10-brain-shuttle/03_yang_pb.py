"""Yang et al. 2022 (GEO GSE163577): call endothelial nuclei per sample and build per-sample pseudo-bulks.

Input: the 25 per-sample 10x filtered matrices (vascular-enriched nuclei from hippocampus and superior frontal cortex
of control and Alzheimer's disease donors) and the GEO sample table. GEO carries no cell annotations, so nuclei are
called by markers (common.py): QC >= 300 genes and >= 500 UMI; endothelial = >= 3 of 7 pan-endothelial markers
detected and < 2 UMI of each exclusion marker (neuronal, immune, mural); other = <= 1 endothelial marker detected.
Writes, per sample, summed counts and the number of expressing nuclei for endothelial and other nuclei.
"""
import re
import tarfile
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import (DL, INTER, RES, EC_MARKERS, EXCLUDE_MARKERS, MIN_GENES, MIN_UMI, hgnc, ens_map, write_tsv)

OUT = INTER / "yang"
OUT.mkdir(parents=True, exist_ok=True)


def geo_samples(path):
    rows, cur = [], None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=")[1].strip()}
            rows.append(cur)
        elif line.startswith("!Sample_title"):
            cur["title"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_characteristics_ch1"):
            k, v = line.split("=", 1)[1].strip().split(":", 1)
            cur[k.strip().replace(" ", "_")] = v.strip()
    return pd.DataFrame(rows)


def read_10x(tgz, tmp):
    with tarfile.open(tgz) as tf:
        tf.extractall(tmp, filter="data")
    d = next(Path(tmp).rglob("matrix.mtx.gz")).parent
    m = scipy.io.mmread(d / "matrix.mtx.gz").tocsc().astype(np.float64)   # genes x nuclei
    feat = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None)
    return m, feat[0].astype(str).str.replace(r"\.\d+$", "", regex=True).to_numpy(), feat[1].astype(str).to_numpy()


def main():
    meta = geo_samples(DL / "yang" / "GSE163577_samples.soft.txt")
    em = ens_map(hgnc())
    rows = []
    for tgz in sorted((DL / "yang").glob("GSM*_filtered_feature_bc_matrix.tar.gz")):
        gsm = re.match(r"(GSM\d+)_", tgz.name).group(1)
        with tempfile.TemporaryDirectory(dir=INTER) as tmp:
            m, ens, sym = read_10x(tgz, tmp)
        # Map to HGNC protein-coding symbols by Ensembl ID; sum duplicate IDs.
        gene = pd.Series(ens).map(em)
        keep = gene.notna().to_numpy()
        if keep.sum() < 15000:
            raise RuntimeError(f"{gsm}: only {keep.sum()} genes map to HGNC protein-coding symbols")
        total = np.asarray(m.sum(axis=0)).ravel()            # all features, per nucleus
        ngenes = np.asarray((m > 0).sum(axis=0)).ravel()
        mp = m[keep, :]
        g = gene[keep].to_numpy()
        uniq = np.array(sorted(set(g)))
        A = sp.csr_matrix((np.ones(len(g)), (np.searchsorted(uniq, g), np.arange(len(g)))), shape=(len(uniq), len(g)))
        mp = (A @ mp).tocsr()                                # unique genes x nuclei
        idx = {s: i for i, s in enumerate(uniq)}
        for s in EC_MARKERS + EXCLUDE_MARKERS:
            if s not in idx:
                raise RuntimeError(f"{gsm}: marker {s} missing")
        ecm = np.vstack([mp[idx[s], :].toarray().ravel() for s in EC_MARKERS])
        exm = np.vstack([mp[idx[s], :].toarray().ravel() for s in EXCLUDE_MARKERS])
        n_ec_markers = (ecm > 0).sum(axis=0)
        qc = (ngenes >= MIN_GENES) & (total >= MIN_UMI)
        is_ec = qc & (n_ec_markers >= 3) & (exm < 2).all(axis=0)
        is_other = qc & (n_ec_markers <= 1)
        for label, mask in (("ec", is_ec), ("other", is_other)):
            sub = mp[:, mask]
            df = pd.DataFrame({"gene": uniq,
                               "sum": np.asarray(sub.sum(axis=1)).ravel(),
                               "n_expr": np.asarray((sub > 0).sum(axis=1)).ravel()})
            df.to_parquet(OUT / f"{gsm}_{label}.parquet", index=False)
            rows.append({"gsm": gsm, "group": label, "n_nuclei": int(mask.sum()), "total_umi": float(total[mask].sum())})
        print(gsm, "nuclei", m.shape[1], "qc", int(qc.sum()), "ec", int(is_ec.sum()), "other", int(is_other.sum()),
              flush=True)
    s = pd.DataFrame(rows).merge(meta, on="gsm", how="left")
    if s["disease"].isna().any():
        raise RuntimeError("GEO sample table does not cover every matrix")
    write_tsv(s, RES / "yang_samples.tsv", sort=["gsm", "group"])


if __name__ == "__main__":
    main()
