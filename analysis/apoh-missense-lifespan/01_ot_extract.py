"""Step 1 (SLURM): extract the APOH pQTL credible sets, their member variants, and every colocalisation involving
them from the Open Targets Platform 26.12 bulk tables.

Studies: the UK Biobank Pharma Proteomics Project (UKB-PPP) Olink APOH study and the Fenland SomaScan v4 APOH study.
Outputs (results/): ot_sets.tsv (credible sets, ranked by log Bayes factor within study), ot_set_variants.tsv.gz
(members with marginal and conditional betas), ot_coloc.tsv (colocalisation rows with the partner study and trait).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.dataset as ds  # noqa: E402
from common import OLINK, OT, RES, SOMA, write_tsv  # noqa: E402


def table(name, columns, flt):
    """Read the filtered rows of an Open Targets dataset; dictionary-encoded columns are decoded to strings."""
    t = ds.dataset(OT / name, format="parquet").to_table(columns=columns, filter=flt)
    for i, f in enumerate(t.schema):
        if pa.types.is_dictionary(f.type):
            t = t.set_column(i, f.name, pc.cast(t.column(i), pa.string()))
    return t.to_pandas()


STUDY_COLS = ["studyId", "projectId", "studyType", "traitFromSource", "geneId", "biosampleId", "nSamples"]
CS_COLS = ["id", "studyId", "studyType", "chromosome", "leadVariantId", "fineMappingMethod", "logBayesFactor",
           "locusStart", "locusEnd"]

# 1. credible sets of the two APOH studies
cs = table("credible_set", CS_COLS, ds.field("studyId").isin([OLINK, SOMA]))
if cs.empty:
    raise SystemExit("no APOH credible sets found")
cs = cs.sort_values(["studyId", "logBayesFactor"], ascending=[True, False]).reset_index(drop=True)
cs["rank"] = cs.groupby("studyId").cumcount() + 1
ids = list(cs["id"])
print(cs[["studyId", "rank", "leadVariantId", "logBayesFactor"]].to_string(), flush=True)

# 2. member variants
v = table("credible_set_variant", None, ds.field("credibleSetId").isin(ids))
v["qualityControls"] = v["qualityControls"].apply(lambda q: ";".join(q) if q is not None else "")
v = v.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True])
print("member variants:", len(v), flush=True)

# 3. colocalisation rows involving these sets (either side)
co = table("colocalisation", None, ds.field("leftLocusId").isin(ids) | ds.field("rightLocusId").isin(ids))
print("colocalisation rows:", len(co), flush=True)
co["apohLocusId"] = co["rightLocusId"].where(co["rightLocusId"].isin(ids), co["leftLocusId"])
co["otherLocusId"] = co["leftLocusId"].where(co["rightLocusId"].isin(ids), co["rightLocusId"])
oth = table("credible_set", ["id", "studyId", "leadVariantId"], ds.field("id").isin(sorted(set(co["otherLocusId"]))))
st = table("study", STUDY_COLS, ds.field("studyId").isin(sorted(set(oth["studyId"]) | {OLINK, SOMA})))
oth = oth.merge(st, on="studyId", how="left").rename(columns={"id": "otherLocusId", "studyId": "otherStudyId",
                                                               "leadVariantId": "otherLead"})
co = co.merge(oth, on="otherLocusId", how="left")
co = co.merge(cs[["id", "studyId", "rank", "leadVariantId"]].rename(
    columns={"id": "apohLocusId", "studyId": "apohStudyId", "rank": "apohRank", "leadVariantId": "apohLead"}),
    on="apohLocusId", how="left")
co = co.sort_values(["apohStudyId", "apohRank", "h4", "otherStudyId", "colocalisationMethod"],
                    ascending=[True, True, False, True, True])

cs = cs.merge(st[["studyId", "projectId", "traitFromSource", "nSamples"]], on="studyId", how="left")
write_tsv(cs, RES / "ot_sets.tsv")
write_tsv(v, RES / "ot_set_variants.tsv.gz")
write_tsv(co, RES / "ot_coloc.tsv")
