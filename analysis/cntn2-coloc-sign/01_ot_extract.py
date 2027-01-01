"""Step 1 (SLURM): extract from the Open Targets Platform 26.12 bulk tables and recompute colocalization signs.

Part A, contactin-2 (CNTN2):
  - the credible sets and members (marginal and conditional betas, quality flags) of the UKB-PPP Olink CNTN2 study;
  - every colocalization row of those sets with a FinnGen R12 endpoint, with the partner study and trait;
  - the FinnGen R12 I9_CVD_HARD credible sets on chromosome 1 and their members;
  - for each CNTN2 x I9_CVD_HARD row with H4 >= 0.8, the shared credible-set variants and their betas.

Part B, all FinnGen R12 (left) x UKB-PPP (right) colocalization rows with H4 >= 0.8:
  - the sign that Open Targets stores (betaRatioSignAverage) is recomputed as the mean over shared credible-set
    variants of sign(left beta / right beta), once with beta = conditionalBeta when present and reportedBeta
    otherwise (the documented definition), and once with reportedBeta (marginal) only;
  - for every UKB-PPP credible-set lead, the signs of its marginal and conditional betas;
  - the quality flag "Reported and conditional effects have opposite signs" on every member of the pQTL credible
    sets in pairs whose marginal sign is reversed, and of the CNTN2 sets.

Outputs (results/): cntn2_sets.tsv, cntn2_members.tsv.gz, cntn2_coloc_finngen.tsv, cvd_chr1_sets.tsv,
cvd_chr1_members.tsv.gz, cntn2_cvd_shared.tsv, sign_pairs.tsv.gz, sign_leads.tsv.gz, sign_flags.tsv.gz.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.dataset as ds  # noqa: E402
from common import CHR, CNTN2, CVD, FLAG, OT, RES, write_tsv  # noqa: E402

H4 = 0.8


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


st = table("study", ["studyId", "projectId", "studyType", "traitFromSource", "geneId", "nSamples", "nCases",
                     "nControls"], None)
targets = table("target", ["id", "approvedSymbol"], None).rename(columns={"id": "geneId", "approvedSymbol": "symbol"})
st = st.merge(targets, on="geneId", how="left")
cs = table("credible_set", ["id", "studyId", "studyType", "chromosome", "leadVariantId", "fineMappingMethod",
                            "logBayesFactor", "locusStart", "locusEnd"], None)
cs = cs.merge(st[["studyId", "projectId"]], on="studyId", how="left")
fin = cs[cs["projectId"] == "FINNGEN_R12"]
ukb = cs[cs["projectId"] == "UKB_PPP_EUR"]
print(f"credible sets: {len(cs)}; FinnGen R12 {len(fin)}; UKB-PPP {len(ukb)}", flush=True)
if fin.empty or ukb.empty:
    raise SystemExit("no FinnGen R12 or UKB-PPP credible sets")

# ------------------------------------------------------------------ Part A: CNTN2
cn = cs[cs["studyId"] == CNTN2].sort_values(["logBayesFactor", "id"], ascending=[False, True]).reset_index(drop=True)
cn["rank_all"] = np.arange(1, len(cn) + 1)
cis = cn["chromosome"].astype(str) == CHR
cn.loc[cis, "rank_cis"] = np.arange(1, int(cis.sum()) + 1)
cnm = qc_join(table("credible_set_variant", None, ds.field("credibleSetId").isin(list(cn["id"]))))
print(f"CNTN2 sets: {len(cn)} ({int(cis.sum())} on chromosome {CHR}); members: {len(cnm)}", flush=True)

co_cn = table("colocalisation", None, ds.field("rightLocusId").isin(list(cn["id"])) |
              ds.field("leftLocusId").isin(list(cn["id"])))
co_cn["cntn2LocusId"] = co_cn["rightLocusId"].where(co_cn["rightLocusId"].isin(cn["id"]), co_cn["leftLocusId"])
co_cn["otherLocusId"] = co_cn["leftLocusId"].where(co_cn["rightLocusId"].isin(cn["id"]), co_cn["rightLocusId"])
co_cn = co_cn.merge(cs[["id", "studyId", "leadVariantId"]].rename(
    columns={"id": "otherLocusId", "studyId": "otherStudyId", "leadVariantId": "otherLead"}), on="otherLocusId",
    how="left")
co_cn = co_cn[co_cn["otherStudyId"].astype(str).str.startswith("FINNGEN_R12_")]
co_cn = co_cn.merge(st[["studyId", "traitFromSource", "nCases", "nControls"]].rename(
    columns={"studyId": "otherStudyId"}), on="otherStudyId", how="left")
co_cn = co_cn.merge(cn[["id", "rank_all", "rank_cis", "leadVariantId"]].rename(
    columns={"id": "cntn2LocusId", "leadVariantId": "cntn2Lead"}), on="cntn2LocusId", how="left")
co_cn = co_cn.sort_values(["h4", "otherStudyId", "cntn2Lead"], ascending=[False, True, True])
print("CNTN2 x FinnGen coloc rows:", len(co_cn), flush=True)

cvd = fin[(fin["studyId"] == CVD) & (fin["chromosome"].astype(str) == CHR)].sort_values("leadVariantId")
cvm = qc_join(table("credible_set_variant", None, ds.field("credibleSetId").isin(list(cvd["id"]))))
print(f"{CVD} chromosome {CHR} sets: {len(cvd)}; members: {len(cvm)}", flush=True)

shared = []
for _, r in co_cn[(co_cn["otherStudyId"] == CVD) & (co_cn["h4"] >= H4)].iterrows():
    L = cvm[cvm["credibleSetId"] == r["otherLocusId"]].set_index("variantId")
    R = cnm[cnm["credibleSetId"] == r["cntn2LocusId"]].set_index("variantId")
    for v in sorted(set(L.index) & set(R.index)):
        shared.append({"cntn2Lead": r["cntn2Lead"], "rank_cis": r["rank_cis"], "cvdLead": r["otherLead"],
                       "variantId": v, "h4": r["h4"], "betaRatioSignAverage": r["betaRatioSignAverage"],
                       "cvd_reportedBeta": L.loc[v, "reportedBeta"], "cvd_conditionalBeta": L.loc[v, "conditionalBeta"],
                       "pqtl_reportedBeta": R.loc[v, "reportedBeta"], "pqtl_conditionalBeta": R.loc[v, "conditionalBeta"],
                       "cvd_pip": L.loc[v, "posteriorProbability"], "pqtl_pip": R.loc[v, "posteriorProbability"],
                       "pqtl_eaf": R.loc[v, "effectAlleleFrequency"],
                       "pqtl_flag": FLAG in str(R.loc[v, "qualityControls"])})
shared = pd.DataFrame(shared)
if shared.empty:
    raise SystemExit("no shared variants for CNTN2 x CVD_HARD rows")

write_tsv(cn, RES / "cntn2_sets.tsv")
write_tsv(cnm.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True]),
          RES / "cntn2_members.tsv.gz")
write_tsv(co_cn, RES / "cntn2_coloc_finngen.tsv")
write_tsv(cvd, RES / "cvd_chr1_sets.tsv")
write_tsv(cvm.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True]),
          RES / "cvd_chr1_members.tsv.gz")
write_tsv(shared, RES / "cntn2_cvd_shared.tsv")

# ------------------------------------------------------------------ Part B: all FinnGen x UKB-PPP pairs, H4 >= 0.8
fin_ids, ukb_ids = list(fin["id"]), list(ukb["id"])
co = table("colocalisation", ["leftLocusId", "rightLocusId", "colocalisationMethod", "h4", "betaRatioSignAverage",
                              "numberColocalisingVariants"],
           (ds.field("h4") >= H4) & ds.field("leftLocusId").isin(fin_ids) & ds.field("rightLocusId").isin(ukb_ids))
print("FinnGen x UKB-PPP coloc rows with H4 >= 0.8:", len(co), flush=True)
need = sorted(set(co["leftLocusId"]) | set(ukb_ids))
v = table("credible_set_variant", ["credibleSetId", "variantId", "reportedBeta", "conditionalBeta"],
          ds.field("credibleSetId").isin(need))
print("credible-set variant rows read:", len(v), flush=True)
v["b_doc"] = v["conditionalBeta"].where(v["conditionalBeta"].notna(), v["reportedBeta"])

L = v[v["credibleSetId"].isin(set(co["leftLocusId"]))].rename(
    columns={"credibleSetId": "leftLocusId", "reportedBeta": "l_rep", "b_doc": "l_doc"})[
    ["leftLocusId", "variantId", "l_rep", "l_doc"]]
R = v[v["credibleSetId"].isin(set(co["rightLocusId"]))].rename(
    columns={"credibleSetId": "rightLocusId", "reportedBeta": "r_rep", "b_doc": "r_doc"})[
    ["rightLocusId", "variantId", "r_rep", "r_doc"]]
pairs = co[["leftLocusId", "rightLocusId"]].drop_duplicates()
m = pairs.merge(L, on="leftLocusId").merge(R, on=["rightLocusId", "variantId"])
m = m[(m["l_rep"] != 0) & (m["r_rep"] != 0) & (m["l_doc"] != 0) & (m["r_doc"] != 0)]
m["s_doc"] = np.sign(m["l_doc"] / m["r_doc"])
m["s_marg"] = np.sign(m["l_rep"] / m["r_rep"])
agg = m.groupby(["leftLocusId", "rightLocusId"]).agg(n_shared=("variantId", "size"), sign_doc=("s_doc", "mean"),
                                                     sign_marg=("s_marg", "mean")).reset_index()
aud = co.merge(agg, on=["leftLocusId", "rightLocusId"], how="left")
aud = aud.merge(fin[["id", "studyId", "leadVariantId"]].rename(
    columns={"id": "leftLocusId", "studyId": "leftStudyId", "leadVariantId": "leftLead"}), on="leftLocusId", how="left")
aud = aud.merge(ukb[["id", "studyId", "leadVariantId"]].rename(
    columns={"id": "rightLocusId", "studyId": "rightStudyId", "leadVariantId": "rightLead"}), on="rightLocusId",
    how="left")
aud = aud.merge(st[["studyId", "symbol"]].rename(columns={"studyId": "rightStudyId"}), on="rightStudyId", how="left")
aud = aud.merge(st[["studyId", "traitFromSource"]].rename(columns={"studyId": "leftStudyId"}), on="leftStudyId",
                how="left")
lead = ukb[["id", "leadVariantId"]].merge(v, left_on=["id", "leadVariantId"], right_on=["credibleSetId", "variantId"],
                                          how="left")
lead = lead[["id", "leadVariantId", "reportedBeta", "conditionalBeta"]].rename(columns={"id": "credibleSetId"})
lead = lead.merge(ukb[["id", "studyId"]].rename(columns={"id": "credibleSetId"}), on="credibleSetId", how="left")
aud = aud.merge(lead[["credibleSetId", "reportedBeta", "conditionalBeta"]].rename(
    columns={"credibleSetId": "rightLocusId", "reportedBeta": "rightLead_reportedBeta",
             "conditionalBeta": "rightLead_conditionalBeta"}), on="rightLocusId", how="left")
aud = aud.sort_values(["rightStudyId", "rightLocusId", "leftStudyId", "leftLocusId"]).reset_index(drop=True)

# quality flags on every member of the pQTL sets in reversed pairs, and of the CNTN2 sets
rev = aud[(aud["sign_doc"] * aud["sign_marg"]) < 0]
print("pairs whose marginal sign is opposite to the documented sign:", len(rev), flush=True)
want = sorted(set(rev["rightLocusId"]) | set(cn["id"]))
fl = table("credible_set_variant", ["credibleSetId", "variantId", "reportedBeta", "conditionalBeta",
                                    "posteriorProbability", "qualityControls"], ds.field("credibleSetId").isin(want))
fl["flag"] = fl["qualityControls"].apply(lambda q: q is not None and FLAG in list(q))
fl = fl.drop(columns=["qualityControls"])
fl["group"] = np.where(fl["credibleSetId"].isin(set(rev["rightLocusId"])), "reversed_pqtl_set", "")
fl.loc[fl["credibleSetId"].isin(set(cn["id"])), "group"] += "|CNTN2"
fl = fl.merge(cs[["id", "leadVariantId"]].rename(columns={"id": "credibleSetId"}), on="credibleSetId", how="left")
fl["is_lead"] = fl["variantId"] == fl["leadVariantId"]

write_tsv(aud, RES / "sign_pairs.tsv.gz")
write_tsv(lead.sort_values(["studyId", "credibleSetId"]), RES / "sign_leads.tsv.gz")
write_tsv(fl.sort_values(["credibleSetId", "posteriorProbability", "variantId"], ascending=[True, False, True]),
          RES / "sign_flags.tsv.gz")
