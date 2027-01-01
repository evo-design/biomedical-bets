"""Step 1 (SLURM): extract the Open Targets Platform 26.12 rows this analysis needs into small TSV files under
DATA/aoc3-diabetes-linkage/tables/.

(a) every variant of every credible set of the UK Biobank Pharma Proteomics Project (UKB-PPP) Olink AOC3 study, with
the set's lead variant and locus; (b) every variant of the FinnGen R12 type 2 diabetes (T2D) credible sets on
chromosome 17; (c) every Open Targets colocalisation row that pairs an AOC3 pQTL credible set with any GWAS credible
set, with the GWAS study record. Run with python -I as a SLURM step.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.dataset as ds  # noqa: E402
from common import DL, FG_T2D, TAB, UKBPPP_AOC3, write_tsv  # noqa: E402

OT = DL / "opentargets_26.12"


def to_df(tbl):
    """Arrow table to pandas, decoding dictionary-encoded columns (unsigned indices are not supported by pandas)."""
    cols = {n: (pc.cast(c, pa.large_string()) if pa.types.is_dictionary(c.type) else c)
            for n, c in zip(tbl.column_names, tbl.columns)}
    return pa.table(cols).to_pandas()


cs = to_df(ds.dataset(OT / "credible_set").to_table(
    columns=["id", "studyId", "studyType", "leadVariantId", "fineMappingMethod", "chromosome", "locusStart",
             "locusEnd", "logBayesFactor"],
    filter=pc.field("studyId").isin([UKBPPP_AOC3, FG_T2D])))
print(f"credible sets of the two studies: {len(cs)}", flush=True)
csv_cols = ["credibleSetId", "variantId", "pValueMantissa", "pValueExponent", "effectAlleleFrequency", "sampleSize",
            "reportedBeta", "reportedStandardError", "posteriorProbability", "logBayesFactor", "conditionalBeta",
            "conditionalStandardError"]
cv = ds.dataset(OT / "credible_set_variant")

# (a) UKB-PPP AOC3 credible sets
aoc3 = cs[cs["studyId"] == UKBPPP_AOC3]
if aoc3.empty:
    raise RuntimeError(f"no credible sets for {UKBPPP_AOC3}")
a = to_df(cv.to_table(columns=csv_cols, filter=pc.field("credibleSetId").isin(aoc3["id"].tolist())))
a = a.merge(aoc3.rename(columns={"id": "credibleSetId"}), on="credibleSetId")
write_tsv(a.sort_values(["chromosome", "leadVariantId", "posteriorProbability"], ascending=[True, True, False]),
          TAB / "ot_ukbppp_aoc3_cs.tsv")

# (b) FinnGen R12 T2D credible sets on chromosome 17
t2d = cs[(cs["studyId"] == FG_T2D) & (cs["chromosome"] == "17")]
if t2d.empty:
    raise RuntimeError(f"no chromosome 17 credible sets for {FG_T2D}")
b = to_df(cv.to_table(columns=csv_cols, filter=pc.field("credibleSetId").isin(t2d["id"].tolist())))
b = b.merge(t2d.rename(columns={"id": "credibleSetId"}), on="credibleSetId")
write_tsv(b.sort_values(["leadVariantId", "posteriorProbability"], ascending=[True, False]),
          TAB / "ot_finngen_t2d_chr17_cs.tsv")

# (c) colocalisation rows that involve an AOC3 pQTL credible set
ids = aoc3["id"].tolist()
co = ds.dataset(OT / "colocalisation")
c = to_df(co.to_table(filter=(pc.field("chromosome") == "17")
                      & (pc.field("leftLocusId").isin(ids) | pc.field("rightLocusId").isin(ids))))
print(f"colocalisation rows with an AOC3 set: {len(c)}", flush=True)
if c.empty:
    raise RuntimeError("no colocalisation rows for the AOC3 credible sets")
c["aoc3LocusId"] = c["leftLocusId"].where(c["leftLocusId"].isin(ids), c["rightLocusId"])
c["otherLocusId"] = c["rightLocusId"].where(c["leftLocusId"].isin(ids), c["leftLocusId"])
others = to_df(ds.dataset(OT / "credible_set").to_table(
    columns=["id", "studyId", "studyType", "leadVariantId"], filter=pc.field("id").isin(c["otherLocusId"].tolist())))
c = c.merge(others.rename(columns={"id": "otherLocusId", "studyId": "otherStudyId", "studyType": "otherStudyType",
                                   "leadVariantId": "otherLeadVariantId"}), on="otherLocusId", how="left")
c = c.merge(aoc3[["id", "leadVariantId"]].rename(columns={"id": "aoc3LocusId", "leadVariantId": "aoc3LeadVariantId"}),
            on="aoc3LocusId", how="left")
st = to_df(ds.dataset(OT / "study").to_table(
    columns=["studyId", "projectId", "traitFromSource", "pubmedId", "publicationFirstAuthor", "nCases", "nControls",
             "nSamples"],
    filter=pc.field("studyId").isin(c["otherStudyId"].dropna().unique().tolist())))
c = c.merge(st.rename(columns={"studyId": "otherStudyId"}), on="otherStudyId", how="left")
c = c[c["otherStudyType"] == "gwas"]
write_tsv(c.sort_values(["otherStudyId", "colocalisationMethod"]), TAB / "ot_coloc_aoc3_gwas.tsv")
fg = st[st["studyId"] == FG_T2D]
print(fg.to_string(), flush=True)
