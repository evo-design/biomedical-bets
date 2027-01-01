"""Open Targets 26.12: every fine-mapped credible set for acisoga and N-acetylisoputreanine (and their earlier unnamed
labels X-12688 and X-03056) with a lead variant in GRCh38 chr17:4.70-5.40 Mb, the members of each set, locus-to-gene
scores, and every colocalisation partner (with the partner study's gene, tissue or cell type, and project).
Runs under SLURM (01_ot_region.sbatch): the colocalisation table is about 12 GB.
Writes results/ot_credsets.tsv, results/ot_members.tsv and results/ot_coloc.tsv.
"""
import glob

import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds

from common import OT, RES



def to_pandas(t):
    """Arrow table to pandas, decoding dictionary columns (some use unsigned indices that pandas cannot take)."""
    cols = [c.cast(pa.string()) if pa.types.is_dictionary(c.type) else c for c in t.columns]
    return pa.table(cols, names=t.column_names).to_pandas()


PAT = r"acisoga|isoputreanine|X-12688|X-03056|Oxopyrrolidin"
CHR, START, END = "17", 4_700_000, 5_400_000

st = to_pandas(ds.dataset(str(OT / "study"), format="parquet").to_table(
    columns=["studyId", "traitFromSource", "geneId", "studyType", "biosampleId", "projectId", "pubmedId",
             "publicationFirstAuthor", "nSamples"]))
st["studyType"] = st.studyType.astype(str)
tgt = to_pandas(ds.dataset(str(OT / "target"), format="parquet").to_table(columns=["id", "approvedSymbol"]))
sym = dict(zip(tgt.id, tgt.approvedSymbol))
mst = st[st.traitFromSource.fillna("").str.contains(PAT, case=False, regex=True)]
print("metabolite studies matching the trait pattern:", len(mst), flush=True)

cs = to_pandas(ds.dataset(str(OT / "credible_set"), format="parquet").to_table(
    columns=["id", "studyId", "leadVariantId", "fineMappingMethod", "chromosome"]))
cs["chromosome"] = cs.chromosome.astype(str)
cs["fineMappingMethod"] = cs.fineMappingMethod.astype(str)
cs["leadpos"] = cs.leadVariantId.str.split("_").str[1].astype(int)
reg = cs[(cs.chromosome == CHR) & cs.leadpos.between(START, END) & cs.studyId.isin(mst.studyId)].copy()
reg = reg.merge(st, on="studyId", how="left")
ids = sorted(reg.id)
print("credible sets in the window:", len(ids), flush=True)
if not ids:
    raise SystemExit("no credible sets found")

mem = to_pandas(ds.dataset(str(OT / "credible_set_variant"), format="parquet").to_table(
    filter=ds.field("credibleSetId").isin(ids),
    columns=["credibleSetId", "variantId", "reportedBeta", "reportedStandardError", "pValueMantissa",
             "pValueExponent", "posteriorProbability", "effectAlleleFrequency", "sampleSize"]))
mem = mem.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True])
mem.to_csv(RES / "ot_members.tsv", sep="\t", index=False)

lead = mem.merge(reg[["id", "leadVariantId"]], left_on="credibleSetId", right_on="id")
lead = lead[lead.variantId == lead.leadVariantId].drop(columns=["id", "leadVariantId"]).add_prefix("lead_")
l2g = to_pandas(ds.dataset(str(OT / "l2g_prediction"), format="parquet").to_table(
    columns=["credibleSetId", "geneId", "score"], filter=ds.field("credibleSetId").isin(ids)))
l2g["sym"] = l2g.geneId.map(sym)
l2g = l2g.sort_values(["credibleSetId", "score"], ascending=[True, False])
top = l2g.groupby("credibleSetId").head(4).groupby("credibleSetId").apply(
    lambda d: ";".join(f"{s}:{v:.3f}" for s, v in zip(d.sym, d.score)), include_groups=False).rename("l2g_top4")
nvar = mem.groupby("credibleSetId").size().rename("n_variants")
reg = reg.merge(lead, left_on="id", right_on="lead_credibleSetId", how="left")
reg = reg.merge(nvar, left_on="id", right_index=True, how="left").merge(top, left_on="id", right_index=True, how="left")
reg = reg.drop(columns=["lead_credibleSetId"]).sort_values(["traitFromSource", "studyId", "leadVariantId"])
reg.to_csv(RES / "ot_credsets.tsv", sep="\t", index=False)

co = ds.dataset(sorted(glob.glob(str(OT / "colocalisation" / "*.parquet"))), format="parquet")
c = to_pandas(co.to_table(filter=(ds.field("chromosome") == CHR) &
                (ds.field("leftLocusId").isin(ids) | ds.field("rightLocusId").isin(ids))))
partners = set(c.leftLocusId) | set(c.rightLocusId)
meta = cs[cs.id.isin(partners)][["id", "studyId", "leadVariantId"]].merge(
    st[["studyId", "traitFromSource", "geneId", "studyType", "biosampleId", "projectId"]], on="studyId", how="left")
meta = meta.set_index("id")
rows = []
for r in c.itertuples():
    left_is_met = r.leftLocusId in ids
    m_id, p_id = (r.leftLocusId, r.rightLocusId) if left_is_met else (r.rightLocusId, r.leftLocusId)
    p = meta.loc[p_id] if p_id in meta.index else None
    rows.append(dict(metab_locus=m_id, partner_locus=p_id, method=str(r.colocalisationMethod), h3=r.h3, h4=r.h4,
                     clpp=r.clpp, beta_ratio_sign=r.betaRatioSignAverage, n_coloc_variants=r.numberColocalisingVariants,
                     partner_study=None if p is None else p.studyId,
                     partner_type=None if p is None else p.studyType,
                     partner_trait=None if p is None else p.traitFromSource,
                     partner_gene=None if p is None else p.geneId,
                     partner_symbol=None if p is None else sym.get(p.geneId),
                     partner_biosample=None if p is None else p.biosampleId,
                     partner_project=None if p is None else p.projectId,
                     partner_lead=None if p is None else p.leadVariantId))
out = pd.DataFrame(rows).sort_values(["metab_locus", "partner_study", "partner_locus", "method"]).reset_index(drop=True)
out.to_csv(RES / "ot_coloc.tsv", sep="\t", index=False)
print("colocalisation rows:", len(out), flush=True)
