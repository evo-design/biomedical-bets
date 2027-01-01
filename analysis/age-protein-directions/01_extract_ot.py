#!/usr/bin/env python3
"""Step 1 (SLURM): pull the plasma-protein cis credible sets and their disease colocalizations out of Open Targets 26.12.

Reads the Open Targets parquet tables in DL/opentargets_26.12 and writes two intermediate tables to
DATA/age-protein-directions/work/:

  pqtl_credsets.parquet  credible sets of the UK Biobank Pharma Proteomics Project (Olink, European ancestry;
                         project UKB_PPP_EUR) and of the INTERVAL SomaScan study (Sun et al. 2018; project Sun_2018),
                         with the gene, its location, the lead variant and a cis flag
  pqtl_coloc.parquet     every colocalization of a cis credible set from those two projects with a GWAS credible set
                         at h4 >= 0.8, with the GWAS study, its project and trait, h4 and the beta-ratio sign

cis: the lead variant lies on the gene's chromosome within 1 Mb of its transcription start (gene start on the plus
strand, gene end on the minus strand); leads in the MHC (chr6:25.5-34.0 Mb) are dropped.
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

SLUG = "age-protein-directions"
OT = DATA / SLUG / "dl" / "opentargets_26.12"
WORK = DATA / SLUG / "work"
WORK.mkdir(parents=True, exist_ok=True)
PROJECTS = ["UKB_PPP_EUR", "Sun_2018"]
H4_MIN = 0.8

# ---------------------------------------------------------------- studies
st = pd.concat([pq.read_table(f, columns=["studyId", "projectId", "studyType", "traitFromSource", "geneId"]).to_pandas()
                for f in sorted((OT / "study").glob("*.parquet"))], ignore_index=True)
pst = st[(st.studyType == "pqtl") & st.projectId.isin(PROJECTS)].copy()
print("pQTL studies:", pst.projectId.value_counts().to_dict())
if pst.empty:
    raise SystemExit("no pQTL studies found")

# ---------------------------------------------------------------- targets
tg = pq.read_table(OT / "target" / "00000000.parquet", columns=["id", "approvedSymbol", "genomicLocation"]).to_pandas()
tg["gchr"] = tg.genomicLocation.map(lambda g: str(g["chromosome"]))
tg["gstart"] = tg.genomicLocation.map(lambda g: int(g["start"]))
tg["gend"] = tg.genomicLocation.map(lambda g: int(g["end"]))
tg["gstrand"] = tg.genomicLocation.map(lambda g: int(g["strand"]))
tg = tg.drop(columns="genomicLocation").rename(columns={"id": "geneId", "approvedSymbol": "symbol"}).drop_duplicates("geneId")

# ---------------------------------------------------------------- credible sets
t = pq.read_table(OT / "credible_set" / "00000000.parquet", columns=["id", "studyId", "studyType", "leadVariantId", "logBayesFactor"])
t = t.set_column(t.schema.get_field_index("studyType"), "studyType", pc.cast(t["studyType"], pa.string()))
cs_all = t.to_pandas()
del t
cs = cs_all[cs_all.studyId.isin(set(pst.studyId))].rename(columns={"id": "credibleSetId"}).copy()
cs = cs.merge(pst[["studyId", "projectId", "traitFromSource", "geneId"]], on="studyId", how="left")
cs = cs.merge(tg, on="geneId", how="left")
cs["lchr"] = cs.leadVariantId.str.split("_").str[0]
cs["lpos"] = cs.leadVariantId.str.split("_").str[1].astype(int)
cs["tss"] = np.where(cs.gstrand == 1, cs.gstart, cs.gend)
mhc = (cs.lchr == "6") & cs.lpos.between(25_500_000, 34_000_000)
cs["cis"] = (cs.lchr == cs.gchr) & ((cs.lpos - cs.tss).abs() <= 1_000_000) & ~mhc
cs = cs.sort_values("credibleSetId").reset_index(drop=True)
cs.to_parquet(WORK / "pqtl_credsets.parquet", index=False)
print("credible sets:", cs.groupby("projectId").size().to_dict(), "cis:", cs[cs.cis].groupby("projectId").size().to_dict())

# ---------------------------------------------------------------- colocalizations (right = pQTL credible set)
want = set(cs.loc[cs.cis, "credibleSetId"])
WANT = pa.array(sorted(want))
parts = sorted((OT / "colocalisation").glob("*.parquet"))
if len(parts) != 200:
    raise SystemExit(f"expected 200 colocalisation parts, found {len(parts)}")
rows = []
for i, f in enumerate(parts):
    t = pq.read_table(f, columns=["leftLocusId", "rightLocusId", "rightStudyType", "h4", "betaRatioSignAverage"],
                      filters=[("rightStudyType", "=", "pqtl")])
    t = t.filter(pc.and_(pc.is_in(t["rightLocusId"], value_set=WANT),
                         pc.greater_equal(pc.fill_null(t["h4"], -1.0), H4_MIN)))
    rows.append(t.to_pandas())
    if i % 20 == 0:
        print(f"  part {i}: kept {len(rows[-1])}", flush=True)
co = pd.concat(rows, ignore_index=True)
print("colocalizations kept (h4 >= 0.8, cis pQTL on the right):", len(co))

left = cs_all[cs_all.id.isin(set(co.leftLocusId))][["id", "studyId", "studyType"]].rename(
    columns={"id": "leftLocusId", "studyId": "leftStudyId", "studyType": "leftStudyType"})
co = co.merge(left, on="leftLocusId", how="left")
if co.leftStudyId.isna().any():
    raise SystemExit(f"{int(co.leftStudyId.isna().sum())} colocalizations with an unknown left credible set")
print("left study types:", co.leftStudyType.value_counts().to_dict())
co = co[co.leftStudyType == "gwas"].copy()
co = co.merge(st[["studyId", "projectId", "traitFromSource"]].rename(
    columns={"studyId": "leftStudyId", "projectId": "leftProject", "traitFromSource": "leftTrait"}), on="leftStudyId", how="left")
co = co.sort_values(["rightLocusId", "leftStudyId", "leftLocusId"]).reset_index(drop=True)
co.to_parquet(WORK / "pqtl_coloc.parquet", index=False)
print("written:", WORK / "pqtl_coloc.parquet", len(co), "rows; projects:", co.leftProject.value_counts().head(10).to_dict())
