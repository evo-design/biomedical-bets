#!/usr/bin/env python3
"""Step 1 (SLURM): cis credible sets and colocalisations from Open Targets 26.12 for the clock analysis and for DLK1.

Writes (work files under DATA/dlk1-clock-age/work/, DLK1 tables under results/)
  work/sun_top_cis.tsv          for every INTERVAL SomaScan (Sun et al. 2018) protein study, its top cis credible set
                                (largest log Bayes factor) with the lead variant's beta and SE
  work/sun_top_variants.tsv     every variant of those credible sets (beta, SE, posterior probability)
  work/sun_top_coloc.tsv        colocalisations of those credible sets with FinnGen R12 credible sets (h4 >= 0.8)
  results/dlk1_credible_sets.tsv  all DLK1 cis credible sets (UKB-PPP Olink and SomaScan), numbered by log Bayes factor
  results/dlk1_set_variants.tsv   every variant of the DLK1 credible sets
  results/dlk1_coloc.tsv          colocalisations of the DLK1 credible sets with GWAS credible sets (h4 >= 0.8)

cis: lead on the gene's chromosome within 1 Mb of its transcription start (gene start on the plus strand, end on the
minus strand); MHC (chr6:25.5-34.0 Mb) excluded.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
WORK = DATA / "dlk1-clock-age" / "work"
RES.mkdir(exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)
OT = DATA / "dlk1-clock-age" / "dl" / "opentargets_26.12"


def strcol(t, name):
    i = t.schema.get_field_index(name)
    return t.set_column(i, name, pc.cast(t[name], pa.string()))


st = pd.concat([strcol(pq.read_table(f, columns=["studyId", "projectId", "studyType", "traitFromSource", "geneId"]),
                       "studyType").to_pandas() for f in sorted((OT / "study").glob("*.parquet"))], ignore_index=True)
tg = pq.read_table(OT / "target" / "00000000.parquet", columns=["id", "approvedSymbol", "genomicLocation"]).to_pandas()
tg["gchr"] = tg.genomicLocation.map(lambda g: str(g["chromosome"]))
tg["tss"] = tg.genomicLocation.map(lambda g: int(g["start"]) if int(g["strand"]) == 1 else int(g["end"]))
tg = tg.drop(columns=["genomicLocation"]).rename(columns={"id": "geneId", "approvedSymbol": "symbol"})
dlk1 = tg[tg.symbol == "DLK1"]
if len(dlk1) != 1:
    raise SystemExit(f"expected one DLK1 target row, got {len(dlk1)}")
dlk1_id = dlk1.geneId.iloc[0]

pst = st[(st.studyType == "pqtl") & (st.projectId.isin(["Sun_2018"]) |
                                     ((st.projectId == "UKB_PPP_EUR") & (st.geneId == dlk1_id)))]
print("pQTL studies:", pst.projectId.value_counts().to_dict())

t = strcol(pq.read_table(OT / "credible_set" / "00000000.parquet",
                         columns=["id", "studyId", "studyType", "leadVariantId", "logBayesFactor"]), "studyType")
cs_all = t.to_pandas()
del t
cs = cs_all[cs_all.studyId.isin(set(pst.studyId))].rename(columns={"id": "credibleSetId"}).merge(
    pst[["studyId", "projectId", "traitFromSource", "geneId"]], on="studyId").merge(tg, on="geneId", how="left")
cs["lchr"] = cs.leadVariantId.str.split("_").str[0]
cs["lpos"] = cs.leadVariantId.str.split("_").str[1].astype(int)
cs = cs[(cs.lchr == cs.gchr) & ((cs.lpos - cs.tss).abs() <= 1_000_000)
        & ~((cs.lchr == "6") & cs.lpos.between(25_500_000, 34_000_000))].copy()
cs = cs.sort_values(["studyId", "logBayesFactor"], ascending=[True, False]).reset_index(drop=True)
cs["signal"] = cs.groupby("studyId").cumcount() + 1
sun_top = cs[(cs.projectId == "Sun_2018") & (cs.signal == 1)]
dl = cs[cs.geneId == dlk1_id]
print("Sun_2018 studies with a cis credible set:", len(sun_top), "| DLK1 cis credible sets:", dl.projectId.value_counts().to_dict())

ids = pa.array(sorted(set(sun_top.credibleSetId) | set(dl.credibleSetId)))
vrows = []
for f in sorted((OT / "credible_set_variant").glob("*.parquet")):
    v = pq.read_table(f, columns=["credibleSetId", "variantId", "reportedBeta", "reportedStandardError", "pValueMantissa",
                                  "pValueExponent", "effectAlleleFrequency", "posteriorProbability"])
    v = v.filter(pc.is_in(v["credibleSetId"], value_set=ids))
    vrows.append(v.to_pandas())
var = pd.concat(vrows, ignore_index=True).sort_values(["credibleSetId", "variantId"]).reset_index(drop=True)
var["p"] = var.pValueMantissa.astype(float) * 10.0 ** var.pValueExponent.astype(float)
lead = cs.merge(var, left_on=["credibleSetId", "leadVariantId"], right_on=["credibleSetId", "variantId"], how="left")
if lead[lead.credibleSetId.isin(ids.to_pylist())].reportedBeta.isna().any():
    raise SystemExit("lead statistics missing for some credible sets")
cols = ["projectId", "studyId", "traitFromSource", "symbol", "signal", "credibleSetId", "leadVariantId", "logBayesFactor",
        "reportedBeta", "reportedStandardError", "p", "effectAlleleFrequency", "posteriorProbability"]
lead[lead.credibleSetId.isin(set(sun_top.credibleSetId))][cols].to_csv(WORK / "sun_top_cis.tsv", sep="\t", index=False,
                                                                       float_format="%.6g")
var[var.credibleSetId.isin(set(sun_top.credibleSetId))].drop(columns=["pValueMantissa", "pValueExponent"]).to_csv(
    WORK / "sun_top_variants.tsv", sep="\t", index=False, float_format="%.6g")
lead[lead.geneId == dlk1_id][cols].sort_values(["projectId", "signal"]).to_csv(RES / "dlk1_credible_sets.tsv", sep="\t",
                                                                              index=False, float_format="%.6g")
var.merge(dl[["credibleSetId", "projectId", "studyId", "signal"]], on="credibleSetId").drop(
    columns=["pValueMantissa", "pValueExponent"]).to_csv(RES / "dlk1_set_variants.tsv", sep="\t", index=False,
                                                          float_format="%.6g")

rows = []
for f in sorted((OT / "colocalisation").glob("*.parquet")):
    c = pq.read_table(f, columns=["leftLocusId", "rightLocusId", "rightStudyType", "h4", "betaRatioSignAverage"],
                      filters=[("rightStudyType", "=", "pqtl")])
    c = c.filter(pc.and_(pc.is_in(c["rightLocusId"], value_set=ids), pc.greater_equal(pc.fill_null(c["h4"], -1.0), 0.8)))
    rows.append(c.drop(["rightStudyType"]).to_pandas())
co = pd.concat(rows, ignore_index=True)
left = cs_all[cs_all.id.isin(set(co.leftLocusId))][["id", "studyId", "studyType", "leadVariantId"]].rename(
    columns={"id": "leftLocusId", "studyId": "leftStudyId", "studyType": "leftStudyType", "leadVariantId": "leftLead"})
co = co.merge(left, on="leftLocusId", how="left")
co = co[co.leftStudyType == "gwas"].merge(st[["studyId", "projectId", "traitFromSource"]].rename(
    columns={"studyId": "leftStudyId", "projectId": "leftProject", "traitFromSource": "leftTrait"}), on="leftStudyId", how="left")
co = co.merge(cs[["credibleSetId", "projectId", "studyId", "symbol", "signal", "leadVariantId"]], left_on="rightLocusId",
              right_on="credibleSetId").drop(columns=["credibleSetId"])
co = co.sort_values(["projectId", "studyId", "signal", "leftStudyId", "leftLocusId"]).reset_index(drop=True)
co[co.rightLocusId.isin(set(sun_top.credibleSetId)) & (co.leftProject == "FINNGEN_R12")].to_csv(
    WORK / "sun_top_coloc.tsv", sep="\t", index=False, float_format="%.6g")
cd = co[co.rightLocusId.isin(set(dl.credibleSetId))]
cd.to_csv(RES / "dlk1_coloc.tsv", sep="\t", index=False, float_format="%.6g")
print("Sun top-set FinnGen colocalisations (h4 >= 0.8):", int((co.rightLocusId.isin(set(sun_top.credibleSetId))
                                                              & (co.leftProject == "FINNGEN_R12")).sum()))
print(cd[cd.leftProject == "FINNGEN_R12"][["projectId", "signal", "leftStudyId", "h4", "betaRatioSignAverage"]].to_string())
print(lead[lead.geneId == dlk1_id][["projectId", "signal", "leadVariantId", "logBayesFactor", "reportedBeta", "p",
                                    "effectAlleleFrequency"]].to_string())
