"""Step 2 (SLURM): Open Targets Platform 26.12, every credible set that contains either ADH1A allele.

Reads the credible_set_variant, credible_set, and study tables and writes, for every credible set (GWAS and
molecular QTL) with rs28364331 (4_99280138_A_G) or rs138883026 (4_99280228_C_A) among its members, the set's study,
trait, first author, sample size, lead variant, fine-mapping method, and the allele's posterior probability, beta,
standard error, and P value. Betas are for the alternative allele (G for rs28364331, A for rs138883026).
Output: results/ot_sets_with_alleles.tsv.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pyarrow as pa  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.dataset as ds  # noqa: E402
from common import OT, RES, write_tsv  # noqa: E402

IDS = ["4_99280138_A_G", "4_99280228_C_A"]


def table(name, columns, flt):
    t = ds.dataset(OT / name, format="parquet").to_table(columns=columns, filter=flt)
    for i, f in enumerate(t.schema):
        if pa.types.is_dictionary(f.type):
            t = t.set_column(i, f.name, pc.cast(t.column(i), pa.string()))
    return t.to_pandas()


v = table("credible_set_variant", ["credibleSetId", "variantId", "posteriorProbability", "reportedBeta",
                                    "reportedStandardError", "pValueMantissa", "pValueExponent",
                                    "effectAlleleFrequency"], ds.field("variantId").isin(IDS))
if v.empty:
    raise SystemExit("no credible-set rows for the ADH1A alleles")
cs = table("credible_set", ["id", "studyId", "studyType", "leadVariantId", "fineMappingMethod"],
           ds.field("id").isin(list(v["credibleSetId"].unique())))
st = table("study", ["studyId", "traitFromSource", "geneId", "publicationFirstAuthor", "nSamples"],
           ds.field("studyId").isin(list(cs["studyId"].unique())))
out = (v.merge(cs.rename(columns={"id": "credibleSetId"}), on="credibleSetId", how="left")
        .merge(st, on="studyId", how="left"))
out = out.rename(columns={"posteriorProbability": "pip", "reportedBeta": "beta", "reportedStandardError": "se",
                          "pValueMantissa": "p_mantissa", "pValueExponent": "p_exponent",
                          "effectAlleleFrequency": "eaf"})
out = out[["variantId", "studyType", "studyId", "traitFromSource", "publicationFirstAuthor", "nSamples", "geneId",
           "leadVariantId", "fineMappingMethod", "pip", "beta", "se", "p_mantissa", "p_exponent", "eaf",
           "credibleSetId"]]
out = out.sort_values(["variantId", "studyType", "traitFromSource", "studyId", "credibleSetId"]).reset_index(drop=True)
write_tsv(out, RES / "ot_sets_with_alleles.tsv")
print(out.groupby(["variantId", "studyType"]).size().to_string())
