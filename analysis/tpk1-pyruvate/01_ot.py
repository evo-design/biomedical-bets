"""Step 01: Open Targets Platform 26.12 credible sets and colocalizations at the TPK1 locus.

Selects every GWAS credible set whose lead variant lies in chr7:144.30-145.40 Mb (GRCh38), then reads the
colocalisation table (200 parquet files, one at a time, a few columns at a time) for rows whose left locus is one of
those sets, and labels the right-hand credible set with its study, QTL type, gene, and tissue or cell type.

Writes
  results/ot_gwas_window.tsv   GWAS credible sets with a lead in the window (study, trait, lead, publication)
  results/ot_coloc.tsv         colocalization rows whose left locus is one of those sets, right side annotated
  results/ot_target.tsv        gene symbol and position of TPK1 and of every gene with a QTL set in those rows

Every table is read one file or row group at a time, so memory stays low (about 2 GB).
"""
import sys
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
OT = DATA / "tpk1-pyruvate" / "dl" / "opentargets_26.12"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
CHROM, START, END = "7", 144_300_000, 145_400_000


def to_pandas(t):
    """Decode dictionary columns (some use unsigned indices, which pandas conversion rejects) and convert."""
    cols = [c.cast(f.type.value_type) if pa.types.is_dictionary(f.type) else c for f, c in zip(t.schema, t.columns)]
    return pa.table(cols, names=t.column_names).to_pandas()


# ------------------------------------------------------------------ credible sets on chromosome 7
cs_cols = ["id", "chromosome", "studyId", "studyType", "leadVariantId", "fineMappingMethod", "confidence"]


def scan(files, columns, keep):
    """Read parquet files one row group at a time, keeping the rows where keep(table) is true."""
    out = []
    for f in files:
        pf = pq.ParquetFile(f)
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=columns, use_threads=False)
            t = t.filter(keep(t))
            if t.num_rows:
                out.append(to_pandas(t))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=columns)


cs = scan(sorted((OT / "credible_set").glob("*.parquet")), cs_cols,
          lambda t: pc.equal(t.column("chromosome").cast(pa.string()), CHROM))
if cs.empty:
    raise RuntimeError("no chromosome 7 credible sets read")
cs["leadPos"] = cs.leadVariantId.str.split("_").str[1].astype(int)
print(f"chromosome 7 credible sets: {len(cs)}")

# ------------------------------------------------------------------ studies of those sets
st_cols = ["studyId", "projectId", "studyType", "traitFromSource", "geneId", "biosampleFromSourceId", "pubmedId",
           "publicationFirstAuthor", "nSamples", "condition"]
want = pa.array(cs.studyId.unique())
st = scan(sorted((OT / "study").glob("*.parquet")), st_cols, lambda t: pc.is_in(t.column("studyId"), value_set=want))
st = st.drop(columns=["studyType"]).drop_duplicates("studyId")
cs = cs.merge(st, on="studyId", how="left")

tg = to_pandas(pq.read_table(sorted((OT / "target").glob("*.parquet")), columns=["id", "approvedSymbol", "genomicLocation"]))
tg["gchr"] = tg.genomicLocation.map(lambda g: g["chromosome"])
tg["gstart"] = tg.genomicLocation.map(lambda g: g["start"])
tg["gend"] = tg.genomicLocation.map(lambda g: g["end"])
tg["gstrand"] = tg.genomicLocation.map(lambda g: g["strand"])
tg = tg.drop(columns="genomicLocation").rename(columns={"id": "geneId"})
cs = cs.merge(tg[["geneId", "approvedSymbol"]], on="geneId", how="left")

win = cs[(cs.studyType == "gwas") & cs.leadPos.between(START, END)].copy()
win = win.sort_values(["traitFromSource", "studyId", "leadVariantId"]).reset_index(drop=True)
win.drop(columns=["approvedSymbol", "geneId", "biosampleFromSourceId"]).to_csv(RES / "ot_gwas_window.tsv", sep="\t", index=False)
print(f"GWAS credible sets with a lead in chr{CHROM}:{START}-{END}: {len(win)}")

# ------------------------------------------------------------------ colocalisation rows with a left locus in the window
ids = pa.array(win.id.unique())
co_cols = ["leftLocusId", "rightLocusId", "rightStudyType", "chromosome", "colocalisationMethod",
           "numberColocalisingVariants", "h3", "h4", "clpp", "betaRatioSignAverage"]
parts = []
files = sorted((OT / "colocalisation").glob("*.parquet"))
if len(files) != 200:
    raise RuntimeError(f"expected 200 colocalisation files, found {len(files)}")
for f in files:
    pf = pq.ParquetFile(f)
    left = pf.read(columns=["leftLocusId"], use_threads=False).column(0)
    mask = pc.is_in(left, value_set=ids)
    if pc.any(mask).as_py():
        t = pf.read(columns=co_cols, use_threads=False).filter(mask)
        parts.append(to_pandas(t))
co = pd.concat(parts, ignore_index=True)
print(f"colocalization rows with a window set on the left: {len(co)}")

right = cs.rename(columns={c: "right_" + c for c in cs.columns})
co = co.merge(right[["right_id", "right_studyId", "right_projectId", "right_traitFromSource", "right_approvedSymbol",
                     "right_geneId", "right_biosampleFromSourceId", "right_leadVariantId", "right_condition"]],
              left_on="rightLocusId", right_on="right_id", how="left").drop(columns="right_id")
if co.right_studyId.isna().any():
    raise RuntimeError(f"{co.right_studyId.isna().sum()} right loci not found among chromosome 7 credible sets")
leftc = win[["id", "studyId", "traitFromSource", "leadVariantId", "projectId"]].rename(
    columns={"id": "leftLocusId", "studyId": "left_studyId", "traitFromSource": "left_trait",
             "leadVariantId": "left_lead", "projectId": "left_projectId"})
co = co.merge(leftc, on="leftLocusId", how="left")
co = co.sort_values(["left_studyId", "left_lead", "rightStudyType", "right_studyId", "rightLocusId"]).reset_index(drop=True)
co.to_csv(RES / "ot_coloc.tsv", sep="\t", index=False)

genes = set(co.right_geneId.dropna()) | set(tg.loc[tg.approvedSymbol == "TPK1", "geneId"])
tg[tg.geneId.isin(genes)].sort_values("geneId").to_csv(RES / "ot_target.tsv", sep="\t", index=False)
print("done")
