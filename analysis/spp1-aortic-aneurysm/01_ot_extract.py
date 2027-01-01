"""Step 1 (SLURM): extract from the Open Targets Platform 26.12 bulk tables every colocalization between an SPP1
molecular QTL credible set (any QTL type) and a GWAS credible set for an aortic aneurysm trait, with the study
metadata of both sides, and the members of those GWAS credible sets.

It also counts, for the neighboring genes MEPE, IBSP, and DMP1, the QTL studies and credible sets in the platform and
their colocalization rows with the same aneurysm GWAS credible sets.

Outputs (results/): ot_aneurysm_studies.tsv, ot_spp1_coloc_aneurysm.tsv, ot_aneurysm_set_members.tsv.gz,
ot_neighbor_genes.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.dataset as ds  # noqa: E402
from common import GENES, OT, SPP1, write_tsv  # noqa: E402


def table(name, columns, flt):
    """Read the filtered rows of an Open Targets dataset; dictionary-encoded columns are decoded to strings."""
    t = ds.dataset(OT / name, format="parquet").to_table(columns=columns, filter=flt)
    for i, f in enumerate(t.schema):
        if pa.types.is_dictionary(f.type):
            t = t.set_column(i, f.name, pc.cast(t.column(i), pa.string()))
    return t.to_pandas()


STUDY_COLS = ["studyId", "projectId", "studyType", "traitFromSource", "geneId", "biosampleFromSourceId",
              "condition", "nSamples", "nCases", "nControls", "pubmedId", "publicationFirstAuthor"]
CS_COLS = ["id", "studyId", "studyType", "chromosome", "leadVariantId", "fineMappingMethod", "locusStart", "locusEnd"]

st = table("study", STUDY_COLS, None)
qtl = st[st["geneId"] == SPP1].copy()
gw = st[(st["studyType"] == "gwas") & st["traitFromSource"].fillna("").str.contains("aneurysm", case=False)].copy()
if qtl.empty or gw.empty:
    raise SystemExit(f"no studies: SPP1 QTL {len(qtl)}, aneurysm GWAS {len(gw)}")
print("SPP1 QTL studies", len(qtl), qtl["studyType"].value_counts().to_dict(), "| aneurysm GWAS", len(gw), flush=True)

qcs = table("credible_set", CS_COLS, ds.field("studyId").isin(list(qtl["studyId"])))
gcs = table("credible_set", CS_COLS, ds.field("studyId").isin(list(gw["studyId"])) & (ds.field("chromosome") == "4"))
print("SPP1 QTL sets", len(qcs), "| aneurysm GWAS sets on chr4", len(gcs), flush=True)

co = table("colocalisation", None, ds.field("leftLocusId").isin(list(gcs["id"])) &
           ds.field("rightLocusId").isin(list(qcs["id"])))
if co.empty:
    raise SystemExit("no colocalization rows between SPP1 QTL sets and aneurysm GWAS sets")
g = gcs.rename(columns={c: "gwas_" + c for c in gcs.columns}).merge(
    gw.rename(columns={c: "gwas_" + c for c in gw.columns}), on="gwas_studyId")
q = qcs.rename(columns={c: "qtl_" + c for c in qcs.columns}).merge(
    qtl.rename(columns={c: "qtl_" + c for c in qtl.columns}), on="qtl_studyId")
co = co.merge(g, left_on="leftLocusId", right_on="gwas_id").merge(q, left_on="rightLocusId", right_on="qtl_id")
co = co.drop(columns=["gwas_id", "qtl_id"]).sort_values(["gwas_studyId", "qtl_studyId", "colocalisationMethod"])
write_tsv(co, "ot_spp1_coloc_aneurysm.tsv")
write_tsv(gw.sort_values("studyId"), "ot_aneurysm_studies.tsv")

ids = sorted(co["leftLocusId"].unique())
mem = table("credible_set_variant", ["credibleSetId", "variantId", "pValueMantissa", "pValueExponent",
                                     "reportedBeta", "reportedStandardError", "posteriorProbability"],
            ds.field("credibleSetId").isin(ids))
write_tsv(mem.sort_values(["credibleSetId", "variantId"]), "ot_aneurysm_set_members.tsv.gz")

# neighboring genes: QTL studies and credible sets in the platform, and colocalization rows with the aneurysm sets
nb = st[st["geneId"].isin([g for g in GENES if g != SPP1])]
ncs = table("credible_set", CS_COLS, ds.field("studyId").isin(list(nb["studyId"])))
nco = table("colocalisation", None, ds.field("leftLocusId").isin(list(gcs["id"])) &
            ds.field("rightLocusId").isin(list(ncs["id"])))
ncs = ncs.merge(nb[["studyId", "geneId"]], on="studyId")
nco = nco.merge(ncs[["id", "geneId"]], left_on="rightLocusId", right_on="id")
rows = []
for g in sorted(nb["geneId"].unique(), key=lambda x: GENES[x]):
    c = nco[nco.geneId == g]
    rows.append({"gene": GENES[g], "gene_id": g, "n_qtl_studies": int((nb.geneId == g).sum()),
                 "n_qtl_credible_sets": int((ncs.geneId == g).sum()), "n_coloc_rows_aneurysm": int(len(c)),
                 "max_h4": float(c.h4.max()) if len(c) else float("nan")})
print("neighbor genes", rows, flush=True)
write_tsv(pd.DataFrame(rows), "ot_neighbor_genes.tsv")
