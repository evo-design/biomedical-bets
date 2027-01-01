"""Step 1 (SLURM). Extract every Open Targets 26.12 colocalisation that touches a credible set overlapping
chr12:100-400 kb (the SLC6A13 locus), annotated with the study of each side.
Writes results/ot_coloc_slc6a13.tsv.gz."""
import glob

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from common import OT, RES, WINDOW

chrom, lo, hi = WINDOW


def undict(t):
    """Decode dictionary-encoded columns (pandas cannot convert unsigned dictionary indices)."""
    return pa.table({n: (c.cast(c.type.value_type) if pa.types.is_dictionary(c.type) else c)
                     for n, c in zip(t.column_names, t.columns)})


cs = pq.read_table(OT / "credible_set" / "00000000.parquet",
                   columns=["id", "chromosome", "locusStart", "locusEnd", "studyId", "studyType", "leadVariantId"])
cs = undict(cs)
cs = cs.filter(pc.and_(pc.equal(cs["chromosome"], chrom),
                       pc.and_(pc.less(cs["locusStart"], hi), pc.greater(cs["locusEnd"], lo)))).to_pandas()
print("credible sets in window:", len(cs), flush=True)
ids = set(cs["id"])
st = pd.concat([undict(pq.read_table(f, columns=["studyId", "studyType", "traitFromSource", "geneId", "biosampleFromSourceId",
                                                 "publicationFirstAuthor", "projectId", "condition"])).to_pandas()
                for f in sorted(glob.glob(str(OT / "study" / "*.parquet")))])
cs = cs.merge(st.drop(columns=["studyType"]), on="studyId", how="left")
rows = []
for f in sorted(glob.glob(str(OT / "colocalisation" / "*.parquet"))):
    t = undict(pq.read_table(f, filters=[("chromosome", "=", chrom)])).to_pandas()
    t = t[t["leftLocusId"].isin(ids) | t["rightLocusId"].isin(ids)]
    if len(t):
        rows.append(t)
co = pd.concat(rows, ignore_index=True)
print("colocalisation rows:", len(co), flush=True)
keep = ["id", "studyId", "studyType", "traitFromSource", "geneId", "biosampleFromSourceId", "publicationFirstAuthor",
        "projectId", "leadVariantId"]
co = co.merge(cs[keep].add_prefix("left_"), left_on="leftLocusId", right_on="left_id", how="left")
co = co.merge(cs[keep].add_prefix("right_"), left_on="rightLocusId", right_on="right_id", how="left")
co = co.drop(columns=["left_id", "right_id"])
co = co.sort_values(["leftLocusId", "rightLocusId", "colocalisationMethod"]).reset_index(drop=True)
co.to_csv(RES / "ot_coloc_slc6a13.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0},
          float_format="%.6g")
print("done", flush=True)
