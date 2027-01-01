"""Step 03: TCGA PanCanAtlas expression of the surface genes and the diagnostic genes, and sample annotations.

Streams the EB++ batch-corrected RNA-seq matrix (genes x samples, 1.9 GB) and keeps the rows whose symbol is any
current, previous or alias symbol of a surface gene, or one of the diagnostic genes. Conventions: the symbol is the part
of "SYMBOL|Entrez" before the bar; rows with symbol "?" are dropped and the first row of a repeated symbol is kept;
samples are cut to 15-character barcodes (first column kept when two aliquots share one); values become
log2(max(x, 0) + 1) as float32. Sample annotations: cancer type from the TCGA clinical data resource (by patient),
sample type from the barcode, purity from ABSOLUTE.
Writes DATA/replaceable-lineages/intermediate/tcga_expr_subset.parquet, tcga_samples.parquet and
results/tcga_gene_map.tsv (surface gene -> EB++ column).
"""
import io

import numpy as np
import pandas as pd

from common import (EBPP, CDR, ABSOLUTE, INTER, RES, TCGA_EXPR, TCGA_SAMPLES, DIAG_GENES, EBPP_ALIAS, check_md5)


def main():
    for p in (EBPP, CDR, ABSOLUTE):
        check_md5(p)
    genes = pd.read_csv(INTER / "surface_genes.tsv", sep="\t", index_col=0)
    syn = {g: s.split("|") for g, s in genes["syn"].items()}
    wanted = {s for v in syn.values() for s in v} | set(DIAG_GENES) | set(EBPP_ALIAS.values())

    seen, keep_lines = set(), []
    with open(EBPP) as f:
        header = f.readline()
        for line in f:
            sym = line[:line.index("\t")].strip("\"").split("|")[0]
            if sym in seen:
                continue
            seen.add(sym)
            if sym != "?" and sym in wanted:
                keep_lines.append(line)
    seen.discard("?")
    print("EB++ symbols:", len(seen), "| rows kept:", len(keep_lines))

    # surface gene -> EB++ column: the first synonym (current symbol, SURFY symbol, previous, alias) present in EB++
    rows = []
    for g, s in syn.items():
        col = next((x for x in s if x in seen), None)
        rows.append(dict(sym=g, tcga=col))
    gm = pd.DataFrame(rows).sort_values("sym")
    RES.mkdir(exist_ok=True)
    gm.to_csv(RES / "tcga_gene_map.tsv", sep="\t", index=False)
    print("surface genes with an EB++ column:", int(gm["tcga"].notna().sum()), "of", len(gm))

    e = pd.read_csv(io.StringIO(header + "".join(keep_lines)), sep="\t", index_col=0)
    e.index = e.index.str.split("|").str[0]
    e = e.T
    e.index = e.index.str[:15]
    e = e[~e.index.duplicated(keep="first")]
    e = np.log2(e.clip(lower=0) + 1).astype("float32")
    e = e[sorted(e.columns)]
    e.index.name = "sample"
    e.to_parquet(TCGA_EXPR)
    print("expression subset:", e.shape)

    cdr = pd.read_excel(CDR, sheet_name=0)[["bcr_patient_barcode", "type"]]
    cdr.columns = ["patient", "cancer_type"]
    assert not cdr["patient"].duplicated().any()
    ab = pd.read_csv(ABSOLUTE, sep="\t")
    ab["sample"] = ab["array"].str[:15]
    ab = ab[["sample", "purity"]].drop_duplicates("sample")
    si = pd.DataFrame({"sample": e.index})
    si["patient"] = si["sample"].str[:12]
    si["sample_type_code"] = si["sample"].str[13:15]
    si = si.merge(cdr, on="patient", how="left").merge(ab, on="sample", how="left")
    si.to_parquet(TCGA_SAMPLES)
    print("samples:", len(si), "| with cancer type:", int(si["cancer_type"].notna().sum()),
          "| with purity:", int(si["purity"].notna().sum()))


if __name__ == "__main__":
    main()
