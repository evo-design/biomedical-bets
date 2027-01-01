"""Open Targets 26.12: fine-mapped credible sets for plasma FAD (CLSA, METSIM) and for circulating PCYOX1 protein
(every study whose target is PCYOX1, plus the Fenland SomaScan study), the members of every set, and every
colocalisation test between a FAD set and a PCYOX1 protein set.
Runs under SLURM (01_ot.sbatch): the colocalisation table is about 12 GB.
Writes results/ot_sets.tsv, results/ot_members.tsv and results/ot_coloc.tsv.
"""
import glob

import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds

from common import OT, RES, STUDY, PCYOX1_GENE


def to_pandas(t):
    """Arrow table to pandas, decoding dictionary columns (some use unsigned indices that pandas cannot take)."""
    cols = [c.cast(pa.string()) if pa.types.is_dictionary(c.type) else c for c in t.columns]
    return pa.table(cols, names=t.column_names).to_pandas()


st = to_pandas(ds.dataset(str(OT / "study"), format="parquet").to_table(
    columns=["studyId", "traitFromSource", "geneId", "studyType", "projectId", "pubmedId", "publicationFirstAuthor",
             "nSamples"]))
st["studyType"] = st.studyType.astype(str)
fad_ids = {STUDY["clsa_fad"], STUDY["metsim_fad"]}
prot = st[((st.geneId == PCYOX1_GENE) & (st.studyType == "pqtl")) | (st.studyId == STUDY["fenland_pcyox1"])
          | st.traitFromSource.fillna("").str.contains(r"^Prenylcysteine oxidase 1", regex=True)]
prot_ids = set(prot.studyId)
print("FAD studies:", sorted(fad_ids), "PCYOX1 protein studies:", sorted(prot_ids), flush=True)
if not prot_ids or not fad_ids <= set(st.studyId):
    raise SystemExit("expected studies not found in the Open Targets study table")
keep = st[st.studyId.isin(fad_ids | prot_ids)].copy()
keep["group"] = ["FAD" if s in fad_ids else "PCYOX1 protein" for s in keep.studyId]

cs = to_pandas(ds.dataset(str(OT / "credible_set"), format="parquet").to_table(
    columns=["id", "studyId", "leadVariantId", "fineMappingMethod", "chromosome", "confidence"],
    filter=ds.field("studyId").isin(sorted(keep.studyId))))
cs = cs.merge(keep, on="studyId", how="left")
ids = sorted(cs.id)
print("credible sets:", len(ids), flush=True)
if not ids:
    raise SystemExit("no credible sets found")

mem = to_pandas(ds.dataset(str(OT / "credible_set_variant"), format="parquet").to_table(
    filter=ds.field("credibleSetId").isin(ids),
    columns=["credibleSetId", "variantId", "reportedBeta", "reportedStandardError", "pValueMantissa",
             "pValueExponent", "posteriorProbability", "effectAlleleFrequency", "sampleSize"]))
mem = mem.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True])
mem.to_csv(RES / "ot_members.tsv", sep="\t", index=False)
nvar = mem.groupby("credibleSetId").size().rename("n_variants")
cs = cs.merge(nvar, left_on="id", right_index=True, how="left")
cs.sort_values(["group", "studyId", "leadVariantId"]).to_csv(RES / "ot_sets.tsv", sep="\t", index=False)

co = ds.dataset(sorted(glob.glob(str(OT / "colocalisation" / "*.parquet"))), format="parquet")
c = to_pandas(co.to_table(filter=ds.field("leftLocusId").isin(ids) & ds.field("rightLocusId").isin(ids)))
grp = dict(zip(cs.id, cs.group))
c = c[[grp[a] != grp[b] for a, b in zip(c.leftLocusId, c.rightLocusId)]]
meta = cs.set_index("id")
rows = []
for r in c.itertuples():
    f_id, p_id = (r.leftLocusId, r.rightLocusId) if grp[r.leftLocusId] == "FAD" else (r.rightLocusId, r.leftLocusId)
    rows.append(dict(fad_set=f_id, fad_study=meta.loc[f_id, "studyId"], fad_lead=meta.loc[f_id, "leadVariantId"],
                     protein_set=p_id, protein_study=meta.loc[p_id, "studyId"],
                     protein_lead=meta.loc[p_id, "leadVariantId"], method=str(r.colocalisationMethod), h3=r.h3,
                     h4=r.h4, clpp=r.clpp, beta_ratio_sign=r.betaRatioSignAverage,
                     n_coloc_variants=r.numberColocalisingVariants))
out = pd.DataFrame(rows)
if len(out):
    out = out.sort_values(["fad_study", "fad_lead", "protein_study", "protein_lead", "method"]).reset_index(drop=True)
out.to_csv(RES / "ot_coloc.tsv", sep="\t", index=False)
print("colocalisation rows:", len(out), flush=True)
