"""Step 1: extract the Open Targets Platform 26.12 rows this analysis uses (SLURM; about 2 minutes, under 16 GB).

Writes to results/:
  ot_cndp1_studies.tsv   every plasma, serum, or CSF CNDP1 protein study (pQTL or GWAS of the protein level)
  ot_ukbppp_count.tsv    number of UK Biobank Pharma Proteomics Project protein studies in the release
  ot_urine_studies.tsv   sample sizes of the three urine metabolite studies
  ot_cndp1_credsets.tsv  every credible set of those studies, with lead-variant statistics
  ot_variant_sets.tsv    every credible set (any study type) that contains rs8102710 or rs4932922
  ot_l2g.tsv             locus-to-gene scores of the chr19 CNDP1 credible sets
  ot_coloc.tsv           colocalizations (H4 > 0.8) of chr19 CNDP1 credible sets with molecular-QTL credible sets
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds

from common import CNDP1_ENSG, OT, RES, RS4932922, RS8102710, write_tsv

STUDY_COLS = ["studyId", "projectId", "studyType", "traitFromSource", "geneId", "biosampleFromSourceId", "biosampleId",
              "publicationFirstAuthor", "publicationDate", "pubmedId", "nSamples", "initialSampleSize", "condition"]
CS_COLS = ["id", "studyId", "chromosome", "leadVariantId", "locusStart", "locusEnd", "fineMappingMethod", "confidence"]
CSV_COLS = ["credibleSetId", "variantId", "reportedBeta", "reportedStandardError", "pValueMantissa", "pValueExponent",
            "posteriorProbability", "effectAlleleFrequency"]


def table(name, columns, flt=None):
    t = ds.dataset(OT / name, format="parquet").to_table(columns=columns, filter=flt)
    fields = [pa.field(f.name, f.type.value_type) if pa.types.is_dictionary(f.type) else f for f in t.schema]
    t = t.cast(pa.schema(fields)).to_pandas()
    print(f"{name}: {len(t)} rows", flush=True)
    return t


study = table("study", STUDY_COLS)
pat = r"CNDP1|Beta-Ala-His dipeptidase|carnosine dipeptidase 1"
is_prot = study.studyType.isin(["pqtl", "gwas"]) & (
    study.traitFromSource.fillna("").str.contains(pat, case=False, regex=True) | (study.geneId == CNDP1_ENSG))
prot = study[is_prot & (study.studyType != "eqtl")].copy()
prot = prot[~prot.traitFromSource.str.contains("urine", case=False)]
if prot.empty:
    raise SystemExit("no CNDP1 protein studies found")
write_tsv(prot.sort_values("studyId").reset_index(drop=True), RES / "ot_cndp1_studies.tsv")
uri = study[study.studyId.isin(["GCST90264901", "GCST90265347", "GCST90265558"])]
write_tsv(uri[["studyId", "traitFromSource", "nSamples", "pubmedId"]].sort_values("studyId").reset_index(drop=True),
          RES / "ot_urine_studies.tsv")
cnt = study.groupby(["projectId", "studyType"]).size().rename("n_studies").reset_index()
write_tsv(cnt[cnt.projectId == "UKB_PPP_EUR"].reset_index(drop=True), RES / "ot_ukbppp_count.tsv")

cs = table("credible_set", CS_COLS, ds.field("studyId").isin(sorted(prot.studyId)))
cs["chromosome"] = cs.chromosome.astype(str)
ids = sorted(cs.id)
csv = table("credible_set_variant", CSV_COLS, ds.field("credibleSetId").isin(ids))
lead = csv.merge(cs[["id", "leadVariantId"]], left_on=["credibleSetId", "variantId"], right_on=["id", "leadVariantId"])
lead = lead.drop(columns=["id", "leadVariantId", "variantId"]).rename(columns=lambda c: c if c == "credibleSetId" else "lead_" + c)
out = cs.merge(lead, left_on="id", right_on="credibleSetId", how="left").drop(columns=["credibleSetId"])
for tag, v in (("rs8102710", RS8102710), ("rs4932922", RS4932922)):
    m = csv[csv.variantId == v][["credibleSetId", "reportedBeta", "pValueMantissa", "pValueExponent", "posteriorProbability"]]
    m = m.rename(columns={"reportedBeta": f"{tag}_beta", "pValueMantissa": f"{tag}_pmant",
                          "pValueExponent": f"{tag}_pexp", "posteriorProbability": f"{tag}_pip"})
    out = out.merge(m, left_on="id", right_on="credibleSetId", how="left").drop(columns=["credibleSetId"])
out = out.merge(prot[["studyId", "projectId", "publicationFirstAuthor", "traitFromSource", "nSamples"]], on="studyId")
out["pos"] = out.leadVariantId.str.split("_").str[1].astype(int)
out = out.sort_values(["chromosome", "pos", "studyId"]).reset_index(drop=True)
write_tsv(out, RES / "ot_cndp1_credsets.tsv")

# credible sets of any study type containing either ZNF675 allele
vs = table("credible_set_variant", CSV_COLS, ds.field("variantId").isin([RS8102710, RS4932922]))
vcs = table("credible_set", CS_COLS, ds.field("id").isin(sorted(vs.credibleSetId)))
vs = vs.merge(vcs[["id", "studyId", "leadVariantId"]], left_on="credibleSetId", right_on="id").drop(columns=["id"])
vs = vs.merge(study[STUDY_COLS], on="studyId", how="left")
tg = table("target", ["id", "approvedSymbol"])
sym = dict(zip(tg.id, tg.approvedSymbol))
vs["geneSymbol"] = vs.geneId.map(sym)
vs = vs.sort_values(["variantId", "studyType", "geneSymbol", "studyId", "credibleSetId"]).reset_index(drop=True)
write_tsv(vs, RES / "ot_variant_sets.tsv")

# locus-to-gene scores and colocalisations of the chr19 CNDP1 credible sets
c19 = sorted(out[out.chromosome == "19"].id)
l2g = table("l2g_prediction", ["credibleSetId", "geneId", "score"], ds.field("credibleSetId").isin(c19))
l2g["geneSymbol"] = l2g.geneId.map(sym)
write_tsv(l2g.sort_values(["credibleSetId", "score"], ascending=[True, False]).reset_index(drop=True), RES / "ot_l2g.tsv")

co = table("colocalisation", None, (ds.field("leftLocusId").isin(c19) | ds.field("rightLocusId").isin(c19))
           & (ds.field("h4") > 0.8))
co["cndp1Set"] = co.leftLocusId.where(co.leftLocusId.isin(c19), co.rightLocusId)
co["otherSet"] = co.rightLocusId.where(co.leftLocusId.isin(c19), co.leftLocusId)
oth = table("credible_set", ["id", "studyId", "leadVariantId"], ds.field("id").isin(sorted(set(co.otherSet))))
oth = oth.merge(study[["studyId", "studyType", "projectId", "geneId", "traitFromSource", "biosampleId"]], on="studyId", how="left")
oth["geneSymbol"] = oth.geneId.map(sym)
co = co.merge(oth.rename(columns={"id": "otherSet", "studyId": "otherStudy", "leadVariantId": "otherLead",
                                  "studyType": "otherType", "projectId": "otherProject"}), on="otherSet", how="left")
co = co.sort_values(["cndp1Set", "otherType", "geneSymbol", "otherSet", "colocalisationMethod"]).reset_index(drop=True)
write_tsv(co, RES / "ot_coloc.tsv")
