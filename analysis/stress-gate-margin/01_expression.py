#!/usr/bin/env python3
"""Rebuild TPM from recount3 base-pair coverage and keep the genes this analysis scores.

For every recount3 gene-sum file (22 TCGA carcinoma projects, 32 GTEx tissues, 76 SRA studies) the step divides each
gene's base-pair coverage by its union-exon length (column 6 of the GENCODE v26 gene rows in the recount3 annotation),
divides by the per-sample sum over all genes and multiplies by 10^6 (TPM). It keeps the ATF4-target genes, the
proliferation control genes and the genes of four published gene sets, and writes

  DATA/stress-gate-margin/derived/expr.parquet     one row per sample: source, project, external_id, TPM per gene id
  DATA/stress-gate-margin/derived/samples.parquet  sample metadata from the recount3 metadata files
  results/gene_map.tsv                             gene symbol -> GENCODE v26 gene id for every gene set
Run through SLURM (8 cores, 64 GB; steps 01 to 03 take about 1 minute together; 3.6 GB of compressed input).
"""
import gzip
import json
import os
import re
from multiprocessing import Pool

import numpy as np
import pandas as pd

from common import ALIAS, CARC, DERIVED, GENESETS, ISR10, OWN, PROLIF, R3, RESULTS


def read_gtf():
    rows = []
    with gzip.open(R3 / "human.gene_sums.G026.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if p[2] != "gene":
                continue
            a = p[8]
            rows.append((re.search(r'gene_id "([^"]+)"', a).group(1), re.search(r'gene_name "([^"]+)"', a).group(1),
                         re.search(r'gene_type "([^"]+)"', a).group(1), p[0], int(p[5])))
    return pd.DataFrame(rows, columns=["gene_id", "gene", "gene_type", "chrom", "bp_length"])


def map_symbols(gtf, sets):
    """Map symbols to one gene id each: primary chromosomes, protein-coding first, then current-name aliases."""
    cand = gtf[gtf["chrom"].str.match(r"^chr[0-9XYM]+$")].copy()
    cand["pc"] = (cand["gene_type"] != "protein_coding").astype(int)
    cand = cand.sort_values(["gene", "pc", "gene_id"]).drop_duplicates("gene", keep="first").set_index("gene")
    rows = []
    for name, syms in sets.items():
        for s in syms:
            if s in cand.index:
                rows.append((name, s, cand.at[s, "gene_id"], s))
            elif ALIAS.get(s) in cand.index:
                rows.append((name, s, cand.at[ALIAS[s], "gene_id"], ALIAS[s]))
            else:
                rows.append((name, s, "", ""))
    gm = pd.DataFrame(rows, columns=["set", "symbol", "gene_id", "gencode_v26_name"])
    for name in ("ISR10", "PROLIF"):
        miss = gm[(gm["set"] == name) & (gm["gene_id"] == "")]
        if len(miss):
            raise RuntimeError(f"{name} genes missing from the annotation: {miss['symbol'].tolist()}")
    return gm


def tpm_file(args):
    path, lengths, keep = args
    m = pd.read_csv(path, sep="\t", comment="#", index_col=0, engine="c")
    m = m.astype(np.float64)
    ln = lengths.reindex(m.index)
    if ln.isna().any():
        raise RuntimeError(f"{path}: {int(ln.isna().sum())} genes without a length")
    rpk = m.div(ln.values, axis=0)
    tot = rpk.sum(axis=0)
    if (tot <= 0).any():
        raise RuntimeError(f"{path}: samples with zero total coverage")
    sub = rpk.reindex(keep)
    if sub.isna().any().any():
        raise RuntimeError(f"{path}: kept genes missing from the gene-sum file")
    tpm = (sub / tot * 1e6).T
    parts = str(path).split(os.sep)
    src, project = parts[-5], parts[-2]
    tpm.insert(0, "external_id", tpm.index.astype(str))
    tpm.insert(0, "project", project)
    tpm.insert(0, "source", src)
    print(f"{src} {project}: {tpm.shape[0]} samples", flush=True)
    return tpm.reset_index(drop=True)


def read_md(src, kind, cols):
    out = []
    for f in sorted(R3.glob(f"{src}/metadata/*/*/{src}.{kind}.*.MD.gz")):
        d = pd.read_csv(f, sep="\t", dtype=str, usecols=lambda c: c in cols, low_memory=False)
        d["project"] = f.parent.name
        out.append(d)
    if not out:
        raise FileNotFoundError(f"no {src}.{kind} metadata under {R3}")
    return pd.concat(out, ignore_index=True)


def samples():
    qc_cols = {"rail_id", "external_id", "star.number_of_input_reads"}
    rows = []
    t = read_md("tcga", "tcga", {"rail_id", "external_id", "tcga_barcode", "gdc_cases.case_id",
                                 "gdc_cases.samples.sample_type"})
    t = t.rename(columns={"tcga_barcode": "barcode", "gdc_cases.case_id": "case_id",
                          "gdc_cases.samples.sample_type": "sample_type"})
    rows.append(t.assign(source="tcga"))
    g = read_md("gtex", "gtex", {"rail_id", "external_id", "SMTS", "SMTSD", "SMTSISCH"})
    rows.append(g.assign(source="gtex"))
    s = read_md("sra", "sra", {"rail_id", "external_id", "sample_acc", "sample_title", "sample_attributes"})
    rows.append(s.assign(source="sra"))
    md = pd.concat(rows, ignore_index=True)
    qc = pd.concat([read_md(src, "recount_qc", qc_cols).assign(source=src) for src in ("tcga", "gtex", "sra")],
                   ignore_index=True).rename(columns={"star.number_of_input_reads": "n_input_reads"})
    qc = qc.drop(columns="project")
    md = md.merge(qc, on=["source", "rail_id", "external_id"], how="left", validate="one_to_one")
    md["n_input_reads"] = pd.to_numeric(md["n_input_reads"], errors="raise")
    if md["n_input_reads"].isna().any():
        raise RuntimeError(f"{int(md['n_input_reads'].isna().sum())} samples without a read count")
    return md


def main():
    DERIVED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    gtf = read_gtf()
    sets = {"ISR10": ISR10, "PROLIF": PROLIF}
    for k in GENESETS:
        d = json.load(open(OWN / "msigdb" / f"{k}.json"))
        sets[k] = d[k]["geneSymbols"]
    gm = map_symbols(gtf, sets)
    gm.to_csv(RESULTS / "gene_map.tsv", sep="\t", index=False)
    keep = sorted(set(gm.loc[gm["gene_id"] != "", "gene_id"]))
    print(f"genes kept: {len(keep)}; unmapped symbols: {int((gm['gene_id'] == '').sum())}", flush=True)

    files = sorted(R3.glob("tcga/gene_sums/*/*/tcga.gene_sums.*.G026.gz"))
    files = [f for f in files if f.parent.name in CARC]
    files += sorted(R3.glob("gtex/gene_sums/*/*/gtex.gene_sums.*.G026.gz"))
    files += sorted(R3.glob("sra/gene_sums/*/*/sra.gene_sums.*.G026.gz"))
    if len(files) != 130:
        raise RuntimeError(f"expected 130 gene-sum files, found {len(files)}")
    lengths = gtf.set_index("gene_id")["bp_length"].astype(float)
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "2"))) as pool:
        parts = pool.map(tpm_file, [(f, lengths, keep) for f in files], chunksize=1)
    expr = pd.concat(parts, ignore_index=True).sort_values(["source", "project", "external_id"]).reset_index(drop=True)
    if expr.duplicated(["source", "external_id"]).any():
        raise RuntimeError("duplicated samples across gene-sum files")
    expr.to_parquet(DERIVED / "expr.parquet", index=False)
    md = samples()
    md.sort_values(["source", "project", "external_id"]).to_parquet(DERIVED / "samples.parquet", index=False)
    miss = expr.merge(md, on=["source", "external_id"], how="left", indicator=True)
    nmiss = int((miss["_merge"] == "left_only").sum())
    if nmiss:
        raise RuntimeError(f"{nmiss} expression samples without metadata")
    print(f"wrote {len(expr)} samples x {len(keep)} genes", flush=True)


if __name__ == "__main__":
    main()
