"""F10 in bulk RNA-seq of sorted blood and immune cells, human and mouse.

Haemopedia (one laboratory and pipeline for both species): raw gene counts, converted here to counts per million
(CPM) per sample so that the two species share a unit. ImmGen ultra-low-input RNA-seq (mouse, GSE109125): gene counts,
converted to CPM. Monaco et al. 2019 (human blood, GSE107011): the published TPM, with CD14 as a check that the
monocyte samples are monocytes. Writes results/bulk_f10_samples.tsv (one row per sample) and results/bulk_f10_summary.tsv
(median, minimum, and maximum per source and cell type).
"""
import pandas as pd

from common import IN, RES, log

B = IN / "bulk"
HS_F10, MM_F10, HS_CD14 = "ENSG00000126218", "ENSMUSG00000031444", "ENSG00000170458"
rows = []


def one(index, ident, what):
    hits = [i for i in index if str(i).split(".")[0] == ident]
    if len(hits) != 1:
        raise SystemExit(f"{what}: {ident} found {len(hits)} times")
    return hits[0]


# Haemopedia, human and mouse, raw counts -> CPM
for sp, f, gid, sep in (("human", "GSE115736_Haemopedia-Human-RNASeq_raw.txt.gz", HS_F10, "."),
                        ("mouse", "GSE116177_Haemopedia-Mouse-RNASeq_raw.txt.gz", MM_F10, "-")):
    d = pd.read_csv(B / f, sep="\t", index_col=0)
    d = d.loc[:, ~d.columns.str.startswith("Unnamed")]
    cpm = d / d.sum(axis=0) * 1e6
    v = cpm.loc[one(d.index, gid, f)]
    for sample, x in v.items():
        rows.append({"source": "Haemopedia", "species": sp, "unit": "CPM", "gene": "F10",
                     "cell": sample.rsplit(sep, 1)[0], "sample": sample, "value": float(x)})

# ImmGen ULI RNA-seq, mouse, counts by gene symbol -> CPM
im = pd.read_csv(B / "GSE109125_Gene_count_table_GENCODE_vM25.csv.gz", index_col=0)
num = im.select_dtypes("number")
if (im.index == "F10").sum() != 1:
    raise SystemExit("ImmGen: F10 row not unique")
v = (num / num.sum(axis=0) * 1e6).loc["F10"]
for sample, x in v.items():
    rows.append({"source": "ImmGen", "species": "mouse", "unit": "CPM", "gene": "F10", "cell": sample.split("#")[0],
                 "sample": sample, "value": float(x)})

# Monaco 2019, human, TPM
mo = pd.read_csv(B / "GSE107011_Processed_data_TPM.txt.gz", sep="\t", index_col=0)
for gene, gid in (("F10", HS_F10), ("CD14", HS_CD14)):
    v = mo.loc[one(mo.index, gid, "Monaco")]
    for sample, x in v.items():
        rows.append({"source": "Monaco", "species": "human", "unit": "TPM", "gene": gene,
                     "cell": sample.split("_", 1)[1], "sample": sample, "value": float(x)})

S = pd.DataFrame(rows)
S.to_csv(RES / "bulk_f10_samples.tsv", sep="\t", index=False, float_format="%.6g")
T = (S.groupby(["source", "species", "unit", "gene", "cell"]).value.agg(["median", "min", "max", "size"])
     .rename(columns={"size": "n"}).reset_index())
T.to_csv(RES / "bulk_f10_summary.tsv", sep="\t", index=False, float_format="%.6g")
keep = T.cell.str.contains("Mono|mono|Mo\\.|^Mac", regex=True)
log(T[keep].round(3).to_string())
