#!/usr/bin/env python3
"""Extract the per-sample TCGA PanCanAtlas table used by every later step.

Inputs (fetch_data.sh): GISTIC2 thresholded gene calls, ABSOLUTE purity and segments, the TCGA Clinical Data Resource
and the DNA-methylation leukocyte fraction (GDC PanCanAtlas page); EB++ RNA (UCSC Xena PanCanAtlas hub); UCSC hg19
RefSeq gene models.

Output: $BB_DATA/mtap-purity/intermediate/tcga_samples.tsv, one row per 15-character sample barcode with GISTIC calls
(first aliquot by name), cancer type, ABSOLUTE purity, ploidy and call status, leukocyte fraction (first aliquot by
name), log2(EB++ + 1) RNA of the genes in common.RNA_GENES, and ABSOLUTE total copy number at each coding-exon centre
of MTAP and CDKN2A (p16).
"""
import gzip

import numpy as np
import pandas as pd

from common import DL, INT, RNA_GENES, gene_models

T = DL / "tcga"
GISTIC_GENES = ["MTAP", "CDKN2A", "CDKN2B"]


def stream_rows(path, genes, opener=open, skip=1):
    """Return (header, {gene: values}) for the requested gene rows of a genes x samples text matrix."""
    want, out = set(genes), {}
    with opener(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            g = line[: line.index("\t")]
            if g in want:
                out[g] = line.rstrip("\n").split("\t")[skip:]
                if len(out) == len(want):
                    break
    missing = want - set(out)
    if missing:
        raise SystemExit(f"genes missing from {path.name}: {sorted(missing)}")
    return header[skip:], out


def value_at(seg, pos, value_col):
    """For each sample, the value of the segment covering each position (NaN if no segment covers it)."""
    out = {}
    for s, d in seg.groupby("sample", sort=True):
        st, en, v = d["Start"].to_numpy(), d["End"].to_numpy(), d[value_col].to_numpy()
        rec = {}
        for name, p in pos:
            hit = np.nonzero((st <= p) & (en >= p))[0]
            rec[name] = v[hit[0]] if len(hit) else np.nan
        out[s] = rec
    return pd.DataFrame.from_dict(out, orient="index")


def main():
    gm = gene_models()
    pos = [(f"{g}_e{i}", c) for g in ["MTAP", "CDKN2A"] for i, c in enumerate(gm[g]["centers"], 1)]

    cdr = pd.read_excel(T / "TCGA-CDR-SupplementalTableS1.xlsx", sheet_name="TCGA-CDR", usecols=["bcr_patient_barcode", "type"])
    cdr = cdr.drop_duplicates("bcr_patient_barcode").set_index("bcr_patient_barcode")["type"]

    ab = pd.read_csv(T / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
    ab = ab.rename(columns={"array": "sample_id", "call status": "abs_call"})[["sample_id", "abs_call", "purity", "ploidy"]]
    ab = ab.drop_duplicates("sample_id").set_index("sample_id")

    hdr, rows = stream_rows(T / "all_thresholded.by_genes_whitelisted.tsv", GISTIC_GENES, skip=3)
    gis = pd.DataFrame({f"gistic_{g}": pd.to_numeric(pd.Series(v)).values for g, v in rows.items()}, index=hdr)
    gis = gis.sort_index()
    gis["sample_id"] = gis.index.str[:15]
    gis = gis.drop_duplicates("sample_id").set_index("sample_id")

    hdr, rows = stream_rows(T / "EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz", RNA_GENES, opener=gzip.open)
    rna = pd.DataFrame({f"rna_{g}": pd.to_numeric(pd.Series(v), errors="coerce").values for g, v in rows.items()}, index=hdr)
    rna = rna[~rna.index.duplicated()]

    lf = pd.read_csv(T / "TCGA_all_leuk_estimate.masked.20170107.tsv", sep="\t", header=None, names=["lf_type", "aliquot", "leuk_frac"])
    lf = lf.sort_values("aliquot")
    lf["sample_id"] = lf["aliquot"].str[:15]
    lf = lf.drop_duplicates("sample_id").set_index("sample_id")[["leuk_frac"]]

    abseg = pd.read_csv(T / "TCGA_mastercalls.abs_segtabs.fixed.txt", sep="\t", low_memory=False,
                        usecols=["Sample", "Chromosome", "Start", "End", "Modal_Total_CN"])
    chrom = abseg["Chromosome"].astype(str).str.replace(".0", "", regex=False)
    lo, hi = min(p for _, p in pos), max(p for _, p in pos)
    abseg = abseg[(chrom == "9") & (abseg["End"] >= lo) & (abseg["Start"] <= hi)]
    abseg = abseg.rename(columns={"Sample": "sample"}).sort_values(["sample", "Start"]).reset_index(drop=True)
    abcn = value_at(abseg, pos, "Modal_Total_CN")
    abcn.columns = [f"abscn_{c}" for c in abcn.columns]

    df = gis.join(rna, how="left").join(ab, how="left").join(lf, how="left").join(abcn, how="left")
    df.index.name = "sample"
    df["patient"] = df.index.str[:12]
    df["sample_type"] = df.index.str[13:15]
    df["type"] = df["patient"].map(cdr)
    df = df.reset_index().sort_values("sample")
    df.to_csv(INT / "tcga_samples.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"samples with GISTIC calls: {len(df)}; with RNA: {df['rna_MTAP'].notna().sum()}; "
          f"with ABSOLUTE purity: {df['purity'].notna().sum()}; with leukocyte fraction: {df['leuk_frac'].notna().sum()}; "
          f"with ABSOLUTE MTAP exon CN: {df['abscn_MTAP_e1'].notna().sum()}; with type: {df['type'].notna().sum()}")
    if df["rna_MTAP"].notna().sum() == 0 or df["purity"].notna().sum() == 0:
        raise SystemExit("empty join: check sample barcodes")


if __name__ == "__main__":
    main()
