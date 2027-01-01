"""Step 1 (SLURM): extract from the Open Targets Platform 26.12 bulk tables

  - the credible sets and members of the UKB-PPP Olink CTSH study and the INTERVAL SomaScan CTSH.8465.52.3 study;
  - the FinnGen R12 coronary heart disease (I9_CHD) credible sets on chromosome 15 and their members;
  - every colocalization row involving those FinnGen sets or the Olink CTSH sets, with the partner study, its gene,
    and its tissue or cell type;
  - the members of the partner QTL credible sets that colocalize with the FinnGen sets (to read the posterior
    probability of the colocalizing CTSH variant in ADAMTS7 and MORF4L1 expression sets);
  - locus-to-gene (L2G) scores of the FinnGen chromosome-15 sets.

Outputs (results/): ot_ctsh_sets.tsv, ot_ctsh_members.tsv.gz, ot_chd_sets.tsv, ot_chd_members.tsv.gz,
ot_coloc_chd.tsv, ot_coloc_ctsh.tsv, ot_partner_members.tsv.gz, ot_l2g_chd.tsv.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pyarrow as pa  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.dataset as ds  # noqa: E402
from common import CHD, CHR, OLINK, OT, RES, SOMA, write_tsv  # noqa: E402


def table(name, columns, flt):
    """Read the filtered rows of an Open Targets dataset; dictionary-encoded columns are decoded to strings."""
    t = ds.dataset(OT / name, format="parquet").to_table(columns=columns, filter=flt)
    for i, f in enumerate(t.schema):
        if pa.types.is_dictionary(f.type):
            t = t.set_column(i, f.name, pc.cast(t.column(i), pa.string()))
    return t.to_pandas()


def qc_join(df):
    df["qualityControls"] = df["qualityControls"].apply(lambda q: ";".join(q) if q is not None else "")
    return df


STUDY_COLS = ["studyId", "projectId", "studyType", "traitFromSource", "geneId", "biosampleId", "biosampleFromSourceId",
              "nSamples", "nCases", "nControls", "pubmedId"]
CS_COLS = ["id", "studyId", "studyType", "chromosome", "leadVariantId", "fineMappingMethod", "logBayesFactor",
           "locusStart", "locusEnd"]
targets = table("target", ["id", "approvedSymbol"], None).rename(columns={"id": "geneId", "approvedSymbol": "symbol"})

# ------------------------------------------------------------------ CTSH pQTL sets
cts = table("credible_set", CS_COLS, ds.field("studyId").isin([OLINK, SOMA]))
if cts.empty:
    raise SystemExit("no CTSH credible sets")
cts = cts.sort_values(["studyId", "logBayesFactor", "id"], ascending=[True, False, True]).reset_index(drop=True)
cts["rank"] = cts.groupby("studyId").cumcount() + 1
ctm = qc_join(table("credible_set_variant", None, ds.field("credibleSetId").isin(list(cts["id"]))))
print("CTSH sets:", len(cts), "members:", len(ctm), flush=True)

# ------------------------------------------------------------------ FinnGen CHD sets on chromosome 15
chd = table("credible_set", CS_COLS, (ds.field("studyId") == CHD) & (ds.field("chromosome") == CHR))
if chd.empty:
    raise SystemExit("no FinnGen CHD credible sets on chromosome 15")
chd = chd.sort_values(["leadVariantId", "id"]).reset_index(drop=True)
chm = qc_join(table("credible_set_variant", None, ds.field("credibleSetId").isin(list(chd["id"]))))
print("CHD chr15 sets:", len(chd), "members:", len(chm), flush=True)


def coloc_with(ids, tag):
    co = table("colocalisation", None, ds.field("leftLocusId").isin(ids) | ds.field("rightLocusId").isin(ids))
    co[f"{tag}LocusId"] = co["leftLocusId"].where(co["leftLocusId"].isin(ids), co["rightLocusId"])
    co["otherLocusId"] = co["rightLocusId"].where(co["leftLocusId"].isin(ids), co["leftLocusId"])
    oth = table("credible_set", ["id", "studyId", "leadVariantId", "studyType"],
                ds.field("id").isin(sorted(set(co["otherLocusId"]))))
    oth = oth.rename(columns={"id": "otherLocusId", "studyId": "otherStudyId", "leadVariantId": "otherLead",
                              "studyType": "otherStudyType"})
    co = co.merge(oth, on="otherLocusId", how="left")
    st = table("study", STUDY_COLS, ds.field("studyId").isin(sorted(set(co["otherStudyId"].dropna()))))
    st = st.merge(targets, on="geneId", how="left")
    co = co.merge(st.rename(columns={"studyId": "otherStudyId"}), on="otherStudyId", how="left")
    return co


chd_ids = list(chd["id"])
co_chd = coloc_with(chd_ids, "chd")
co_chd = co_chd.merge(chd[["id", "leadVariantId"]].rename(columns={"id": "chdLocusId", "leadVariantId": "chdLead"}),
                      on="chdLocusId", how="left")
co_chd = co_chd.sort_values(["chdLead", "h4", "otherStudyId", "colocalisationMethod"], ascending=[True, False, True, True])
print("coloc rows with CHD chr15 sets:", len(co_chd), flush=True)

ol_ids = list(cts.loc[cts["studyId"] == OLINK, "id"])
co_ct = coloc_with(ol_ids, "ctsh")
co_ct = co_ct.merge(cts[["id", "rank", "leadVariantId"]].rename(
    columns={"id": "ctshLocusId", "rank": "ctshRank", "leadVariantId": "ctshLead"}), on="ctshLocusId", how="left")
co_ct = co_ct[co_ct["otherStudyId"].astype(str).str.startswith("FINNGEN_R12_")]
co_ct = co_ct.sort_values(["ctshRank", "h4", "otherStudyId", "colocalisationMethod"], ascending=[True, False, True, True])
print("coloc rows CTSH sets x FinnGen:", len(co_ct), flush=True)

# members of partner QTL sets of the CHD sets (eQTL, pQTL, sQTL, tuQTL ...) that colocalize at H4 >= 0.8
qtl = co_chd[(co_chd["h4"] >= 0.8) & (co_chd["otherStudyType"].astype(str) != "gwas")]
pm = table("credible_set_variant", ["credibleSetId", "variantId", "posteriorProbability", "reportedBeta"],
           ds.field("credibleSetId").isin(sorted(set(qtl["otherLocusId"]))))
pm = pm.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True])
print("partner members:", len(pm), flush=True)

l2g = table("l2g_prediction", ["credibleSetId", "geneId", "score"], ds.field("credibleSetId").isin(chd_ids))
l2g = l2g.merge(targets, on="geneId", how="left").merge(
    chd[["id", "leadVariantId"]].rename(columns={"id": "credibleSetId"}), on="credibleSetId", how="left")
l2g = l2g.sort_values(["leadVariantId", "score", "symbol"], ascending=[True, False, True])

st = table("study", STUDY_COLS, ds.field("studyId").isin([OLINK, SOMA, CHD]))
write_tsv(cts.merge(st[["studyId", "nSamples"]], on="studyId", how="left"), RES / "ot_ctsh_sets.tsv")
write_tsv(ctm.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True]),
          RES / "ot_ctsh_members.tsv.gz")
write_tsv(chd.merge(st[["studyId", "nCases", "nControls"]], on="studyId", how="left"), RES / "ot_chd_sets.tsv")
write_tsv(chm.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True]),
          RES / "ot_chd_members.tsv.gz")
write_tsv(co_chd, RES / "ot_coloc_chd.tsv")
write_tsv(co_ct, RES / "ot_coloc_ctsh.tsv")
write_tsv(pm, RES / "ot_partner_members.tsv.gz")
write_tsv(l2g, RES / "ot_l2g_chd.tsv")
