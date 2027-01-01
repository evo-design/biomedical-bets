"""Step 1 (SLURM, about 48 GB): extract what the analysis needs from Open Targets 26.12 and the GWAS Catalog.

(a) Fine-mapped credible sets of four plasma lipidome GWAS (Landstra 2026, Cadby 2022, Ottensmann 2023, Harshfield
    2021) with the lead variant's allele frequency, effect, and p value, and each set's lipid class.
(b) For every low-frequency Landstra lead variant (lead minor allele frequency below 0.05): all Open Targets credible
    sets it leads or belongs to in any study, their locus-to-gene scores, target-disease evidence rows, and
    colocalizations.
(c) GWAS Catalog association rows of three studies (Landstra 2026, Faquih 2026, Schlosser 2023) and every catalog row
    at the position of a Landstra lead variant.
Outputs go to DATA/rhineland-pi-loci/work/.
"""
import glob
import io
import re
import zipfile

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds
import pyarrow.parquet as pq

from common import OT, GC, WORK, STUDY_PMIDS

# ---------------------------------------------------------------------------------------------------- (a) lipidome
st = pq.read_table(OT / "study", columns=["studyId", "pubmedId", "publicationFirstAuthor", "traitFromSource",
                                          "nSamples", "projectId"]).to_pandas()
lst = st[st.pubmedId.isin(list(STUDY_PMIDS))].copy()
print("lipidome studies:", lst.groupby("pubmedId").size().to_dict())
cs = pq.read_table(OT / "credible_set", columns=["id", "chromosome", "studyId", "leadVariantId", "fineMappingMethod",
                                                 "confidence"])
cs_all = cs.select(["id", "studyId", "leadVariantId"]).to_pandas()
cs = cs.filter(pc.is_in(cs["studyId"], pa.array(lst.studyId.tolist())))
for c in ["chromosome", "fineMappingMethod", "confidence"]:
    cs = cs.set_column(cs.schema.get_field_index(c), c, pc.cast(cs[c], pa.string()))
csd = cs.to_pandas()
print("lipidome credible sets:", len(csd))
dset = ds.dataset(str(OT / "credible_set_variant"), format="parquet")
cols = ["credibleSetId", "variantId", "pValueMantissa", "pValueExponent", "effectAlleleFrequency", "sampleSize",
        "reportedBeta", "reportedStandardError", "posteriorProbability"]
v = dset.to_table(columns=cols, filter=ds.field("credibleSetId").isin(pa.array(csd.id.tolist()))).to_pandas()
print("lipidome credible-set variants:", len(v))
lead = v.merge(csd[["id", "leadVariantId"]], left_on=["credibleSetId", "variantId"], right_on=["id", "leadVariantId"])
lead = lead.drop_duplicates("credibleSetId").set_index("credibleSetId")
csd = csd.merge(lst[["studyId", "pubmedId", "publicationFirstAuthor", "traitFromSource", "nSamples"]], on="studyId")
csd["eaf"] = csd.id.map(lead.effectAlleleFrequency)
csd["beta"] = csd.id.map(lead.reportedBeta)
csd["se"] = csd.id.map(lead.reportedStandardError)
csd["log10p"] = csd.id.map(np.log10(lead.pValueMantissa) + lead.pValueExponent)
csd["n_cs_var"] = csd.id.map(v.groupby("credibleSetId").size())


def lipid_class(t):
    """PI, LPI, PI-O, or other, from the first species named in the trait."""
    s = t.strip().lower()
    first = re.split(r"\s+/\s+|\s*\|\s*", s)[0]
    if first.startswith("lysophosphatidylinositol"):
        return "LPI"
    if first.startswith("phosphatidylinositol-o") or first.startswith("phosphatidylinositol o"):
        return "PI-O"
    if first.startswith("phosphatidylinositol"):
        return "PI"
    return "other"


csd["cls"] = csd.traitFromSource.map(lipid_class)
csd["maf"] = np.minimum(csd.eaf, 1 - csd.eaf)
csd = csd.sort_values("id")
csd.to_csv(WORK / "ot_lipid_cs.tsv.gz", sep="\t", index=False)

# ---------------------------------------------------------------------------------------------- (b) reach in OT
land = csd[(csd.pubmedId == "42069741") & csd.maf.notna()]
rare_ids = sorted(set(land[land.maf < 0.05].leadVariantId))
print("low-frequency Landstra lead variants:", len(rare_ids))
stt = st[["studyId", "traitFromSource", "publicationFirstAuthor", "projectId", "pubmedId"]]
led = cs_all[cs_all.leadVariantId.isin(rare_ids)].merge(stt, on="studyId", how="left").sort_values("id")
led.to_csv(WORK / "ot_reach_led.tsv.gz", sep="\t", index=False)
mem = dset.to_table(filter=ds.field("variantId").isin(pa.array(rare_ids)),
                    columns=["credibleSetId", "variantId", "posteriorProbability"]).to_pandas()
mem = mem.merge(cs_all, left_on="credibleSetId", right_on="id", how="left").merge(stt, on="studyId", how="left")
mem.sort_values(["credibleSetId", "variantId"]).to_csv(WORK / "ot_reach_member.tsv.gz", sep="\t", index=False)
ids = pa.array(led.id.tolist())
l2g = ds.dataset(str(OT / "l2g_prediction"), format="parquet").to_table(
    filter=ds.field("credibleSetId").isin(ids), columns=["credibleSetId", "geneId", "score"]).to_pandas()
tg = pq.read_table(OT / "target", columns=["id", "approvedSymbol"]).to_pandas()
l2g = l2g.merge(tg, left_on="geneId", right_on="id", how="left").drop(columns="id")
l2g.sort_values(["credibleSetId", "geneId"]).to_csv(WORK / "ot_reach_l2g.tsv.gz", sep="\t", index=False)
ev = ds.dataset(str(OT / "evidence_gwas_credible_sets"), format="parquet").to_table(
    filter=ds.field("studyLocusId").isin(ids), columns=["studyLocusId", "targetId", "diseaseId", "score"]).to_pandas()
dis = pq.read_table(OT / "disease", columns=["id", "name"]).to_pandas()
ev = ev.merge(tg, left_on="targetId", right_on="id", how="left").drop(columns="id") \
       .merge(dis, left_on="diseaseId", right_on="id", how="left").drop(columns="id")
ev.sort_values(["studyLocusId", "targetId", "diseaseId"]).to_csv(WORK / "ot_reach_evidence.tsv.gz", sep="\t", index=False)
co = ds.dataset(str(OT / "colocalisation"), format="parquet")
co = co.to_table(filter=ds.field("leftLocusId").isin(ids) | ds.field("rightLocusId").isin(ids)).to_pandas()
keep = [c for c in ["leftLocusId", "rightLocusId", "rightStudyType", "colocalisationMethod", "h4", "clpp"] if c in co.columns]
co[keep].sort_values(keep[:4]).to_csv(WORK / "ot_reach_coloc.tsv.gz", sep="\t", index=False)
print("reach: led", len(led), "member rows", len(mem), "l2g", len(l2g), "evidence", len(ev), "coloc", len(co))
# study annotation of colocalization partners
part = set(co.leftLocusId) | set(co.rightLocusId)
cs_all[cs_all.id.isin(part)].merge(stt, on="studyId", how="left").sort_values("id") \
    .to_csv(WORK / "ot_reach_coloc_partners.tsv.gz", sep="\t", index=False)

# ------------------------------------------------------------------------------------------- (c) GWAS Catalog
zp = zipfile.ZipFile(GC / "gwas-catalog-associations_ontology-annotated-full.zip")
name = [n for n in zp.namelist() if n.endswith(".tsv")][0]
gc = pd.read_csv(io.TextIOWrapper(zp.open(name), encoding="utf-8"), sep="\t", dtype=str, low_memory=False)
gc["cp"] = gc["CHR_ID"].astype(str) + "_" + gc["CHR_POS"].astype(str)
lead_pos = {f"{x.split('_')[0]}_{x.split('_')[1]}" for x in land.leadVariantId}
sel = gc[gc["PUBMEDID"].isin(["42069741", "42426908", "37277652"]) | gc["cp"].isin(lead_pos)]
sel = sel.sort_values(["PUBMEDID", "cp", "DISEASE/TRAIT", "SNPS", "P-VALUE"])
sel.to_csv(WORK / "gc_assoc_subset.tsv.gz", sep="\t", index=False)
print("GWAS Catalog rows kept:", len(sel), "of", len(gc))
