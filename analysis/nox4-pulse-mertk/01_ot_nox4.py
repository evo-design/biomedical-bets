#!/usr/bin/env python3
"""Step 1: the NOX4 locus in Open Targets Platform 26.12.

Finds every credible set within NOX4 +/- 500 kb that contains one of the two lead variants (signal 1: rs494144, with
rs564699 in near-complete linkage; signal 2: rs2289125), records the effect, standard error and P value of the lead
variant in each, lists the plasma proteins (UK Biobank Pharma Proteomics Project, UKB-PPP) whose credible sets contain
each lead, computes CLPP between the pulse-pressure sets and every other set in the window, lists every pulse-pressure set and every
UKB-PPP set of MERTK, SEMA3F, SEMA4C, CLEC4G, and VSNL1 in the window with the variants it shares with the four signal
sets (results/window_sets.tsv), and collects Open Targets' precomputed colocalisation (COLOC H4) for the pulse-pressure
sets. Writes small tables to results/.

Memory: about 15 GB at peak. Run through SLURM (compute.sbatch).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OT = DATA / "nox4-pulse-mertk" / "dl" / "opentargets_26.12"
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)

NOX4 = "ENSG00000086991"
FLANK = 500_000
LEADS = {"rs494144": "11_89465628_T_C", "rs564699": "11_89467705_C_T", "rs2289125": "11_89491285_A_C"}
SIGNAL = {"rs494144": 1, "rs564699": 1, "rs2289125": 2}
PP_STUDY = "GCST90310296"  # pulse pressure, Keaton et al. 2024 (1,028,980 Europeans)
MERTK_STUDY = "UKB_PPP_EUR_MERTK_Q12866_OID20657_v1"


def table(name, columns=None, filt=None):
    t = ds.dataset(str(OT / name), format="parquet").to_table(columns=columns, filter=filt)
    cols = [pc.cast(c, c.type.value_type) if pa.types.is_dictionary(c.type) else c for c in t.columns]
    return pa.table(cols, names=t.column_names).to_pandas()


def main():
    out = {}
    tg = table("target", ["id", "approvedSymbol", "biotype", "genomicLocation"])
    tg["chrom"] = tg.genomicLocation.map(lambda x: str(x["chromosome"]))
    tg["start"] = tg.genomicLocation.map(lambda x: int(x["start"]))
    tg["end"] = tg.genomicLocation.map(lambda x: int(x["end"]))
    tg["strand"] = tg.genomicLocation.map(lambda x: int(x["strand"]))
    sym = dict(zip(tg.id, tg.approvedSymbol))
    nx = tg[tg.id == NOX4].iloc[0]
    w0, w1 = nx.start - FLANK, nx.end + FLANK
    out["nox4_location"] = [nx.chrom, int(nx.start), int(nx.end), int(nx.strand)]
    genes = tg[(tg.chrom == "11") & (tg.end >= 89_100_000) & (tg.start <= 89_750_000)]
    genes[["id", "approvedSymbol", "biotype", "start", "end", "strand"]].sort_values(["start", "id"]).to_csv(
        RES / "locus_genes.tsv", sep="\t", index=False)

    cs = table("credible_set", ["id", "chromosome", "locusStart", "locusEnd", "studyId", "studyType", "leadVariantId",
                                "fineMappingMethod"], (pc.field("locusEnd") >= w0) & (pc.field("locusStart") <= w1))
    cs = cs[cs.chromosome.astype(str) == "11"].copy()
    st = table("study", ["studyId", "projectId", "studyType", "traitFromSource", "geneId", "biosampleId",
                         "publicationFirstAuthor", "pubmedId", "nSamples"]).rename(columns={"studyType": "stType"})
    cs = cs.merge(st, on="studyId", how="left")
    cs["gene"] = cs.geneId.map(sym)
    out["n_sets_window"] = int(len(cs))

    v = table("credible_set_variant", ["credibleSetId", "variantId", "posteriorProbability", "reportedBeta",
                                       "reportedStandardError", "pValueMantissa", "pValueExponent",
                                       "effectAlleleFrequency"],
              pc.field("credibleSetId").isin(pa.array(sorted(cs.id))))
    v["p"] = v.pValueMantissa * 10.0 ** v.pValueExponent
    v["log10p"] = np.log10(v.pValueMantissa) + v.pValueExponent

    # sets containing a lead variant
    q = v[v.variantId.isin(LEADS.values())].copy()
    q["rsid"] = q.variantId.map({b: a for a, b in LEADS.items()})
    q = q.merge(cs.rename(columns={"id": "credibleSetId"}), on="credibleSetId")
    lead = v.rename(columns={"variantId": "leadVariantId", "reportedBeta": "leadBeta", "p": "leadP",
                             "posteriorProbability": "leadPIP"})[["credibleSetId", "leadVariantId", "leadBeta", "leadP", "leadPIP"]]
    q = q.merge(lead, on=["credibleSetId", "leadVariantId"], how="left")
    q = q.sort_values(["rsid", "studyType", "studyId", "credibleSetId"]).reset_index(drop=True)
    q.to_csv(RES / "sets_with_leads.tsv", sep="\t", index=False, float_format="%.6g")

    # the two signals in the pulse-pressure GWAS and in plasma MERTK
    def pick(study, rsid):
        x = q[(q.studyId == study) & (q.rsid == rsid)].sort_values("posteriorProbability", ascending=False)
        return x.iloc[0] if len(x) else None
    sig = {}
    for s, rs in [(1, "rs494144"), (2, "rs2289125")]:
        for lab, study in [("pp", PP_STUDY), ("mertk", MERTK_STUDY)]:
            r = pick(study, rs)
            sig[f"s{s}_{lab}"] = None if r is None else {
                "credibleSetId": r.credibleSetId, "leadVariantId": r.leadVariantId, "beta": float(r.reportedBeta),
                "se": float(r.reportedStandardError), "p": float(r.p), "log10p": float(r.log10p),
                "pip": float(r.posteriorProbability), "n": float(r.nSamples) if pd.notna(r.nSamples) else None}
    out["signals"] = sig
    out["pp_sets_in_window"] = int((cs.studyId == PP_STUDY).sum())
    out["mertk_sets_in_window"] = int((cs.studyId == MERTK_STUDY).sum())
    # rs564699 rows in the signal-1 sets
    for lab, study in [("pp", PP_STUDY), ("mertk", MERTK_STUDY)]:
        r = pick(study, "rs564699")
        out[f"rs564699_{lab}"] = None if r is None else {"beta": float(r.reportedBeta), "p": float(r.p),
                                                          "pip": float(r.posteriorProbability)}

    # every UKB-PPP credible set of the five proteins and every pulse-pressure set in the window, with the variants and
    # CLPP each shares with the four signal sets (some protein sets are led elsewhere in the window)
    prots = ["MERTK", "SEMA3F", "SEMA4C", "CLEC4G", "VSNL1"]
    tp = cs.traitFromSource.fillna("").str.split(":").str[0]
    ws = cs[((cs.projectId == "UKB_PPP_EUR") & tp.isin(prots)) | (cs.studyId == PP_STUDY)].copy()
    ws["protein"] = np.where(ws.studyId == PP_STUDY, "pulse pressure", tp[ws.index])
    agg = v.groupby("credibleSetId").agg(n_variants=("variantId", "size"), top_log10p=("log10p", "min"))
    ws = ws.join(agg, on="id")
    ws["lead_position"] = ws.leadVariantId.str.split("_").str[1].astype(int)
    for key in ["s1_pp", "s2_pp", "s1_mertk", "s2_mertk"]:
        ref = v[v.credibleSetId == sig[key]["credibleSetId"]][["variantId", "posteriorProbability"]]
        mm = v[v.credibleSetId.isin(ws.id)].merge(ref, on="variantId", suffixes=("", "_ref"))
        mm["pp"] = mm.posteriorProbability * mm.posteriorProbability_ref
        g = mm.groupby("credibleSetId").agg(n=("variantId", "size"), clpp=("pp", "sum"))
        ws[f"shared_{key}"] = ws.id.map(g.n).fillna(0).astype(int)
        ws[f"clpp_{key}"] = ws.id.map(g.clpp).fillna(0.0)
    wv = v[v.credibleSetId.isin(ws.id)][["credibleSetId", "variantId"]]
    for lab, ids in [("pp", ws[ws.protein == "pulse pressure"].id), ("mertk", ws[ws.protein == "MERTK"].id)]:
        mm = wv.merge(wv[wv.credibleSetId.isin(ids)], on="variantId", suffixes=("", "_o"))
        mm = mm[mm.credibleSetId != mm.credibleSetId_o]
        ws[f"shared_any_{lab}"] = ws.id.map(mm.groupby("credibleSetId").size()).fillna(0).astype(int)
    ws = ws.sort_values(["protein", "lead_position", "id"]).reset_index(drop=True)
    ws[["protein", "id", "studyId", "leadVariantId", "lead_position", "n_variants", "top_log10p"] +
       [c for c in ws.columns if c.startswith(("shared_", "clpp_"))]].to_csv(
        RES / "window_sets.tsv", sep="\t", index=False, float_format="%.6g")

    # UKB-PPP plasma proteins whose credible sets contain each lead
    pq_ = q[(q.projectId == "UKB_PPP_EUR")].copy()
    pq_["protein"] = pq_.traitFromSource.str.split(":").str[0]
    pq_ = pq_.sort_values(["protein", "rsid"])
    pq_[["rsid", "protein", "credibleSetId", "studyId", "leadVariantId", "reportedBeta", "reportedStandardError", "p",
         "log10p", "posteriorProbability", "leadBeta", "leadP"]].to_csv(RES / "ukbppp_proteins.tsv", sep="\t", index=False,
                                                                       float_format="%.6g")
    for s in (1, 2):
        rs = [k for k, vv in SIGNAL.items() if vv == s]
        x = pq_[pq_.rsid.isin(rs)]
        out[f"s{s}_ukbppp_proteins"] = sorted(x.protein.unique())

    # pulse-pressure sets: CLPP with every other set in the window, and OT colocalisation
    ppsets = [sig["s1_pp"]["credibleSetId"], sig["s2_pp"]["credibleSetId"]]
    gv = v[v.credibleSetId.isin(ppsets)]
    ov = v[~v.credibleSetId.isin(ppsets)]
    m = gv.merge(ov, on="variantId", suffixes=("_g", "_o"))
    m["pp"] = m.posteriorProbability_g * m.posteriorProbability_o
    clpp = m.groupby(["credibleSetId_g", "credibleSetId_o"]).agg(clpp=("pp", "sum"), n_shared=("variantId", "size")).reset_index()
    clpp = clpp.merge(cs[["id", "studyId", "studyType", "projectId", "traitFromSource", "gene", "biosampleId", "leadVariantId"]]
                      .rename(columns={"id": "credibleSetId_o"}), on="credibleSetId_o")
    clpp["signal"] = clpp.credibleSetId_g.map({ppsets[0]: 1, ppsets[1]: 2})
    clpp = clpp.sort_values(["signal", "clpp", "credibleSetId_o"], ascending=[True, False, True]).reset_index(drop=True)
    clpp.to_csv(RES / "pp_clpp.tsv", sep="\t", index=False, float_format="%.6g")

    co = table("colocalisation", None, (pc.field("chromosome") == "11") &
               (pc.field("leftLocusId").isin(pa.array(ppsets)) | pc.field("rightLocusId").isin(pa.array(ppsets))))
    left = co.leftLocusId.isin(ppsets)
    co["ppset"] = co.leftLocusId.where(left, co.rightLocusId)
    co["other"] = co.rightLocusId.where(left, co.leftLocusId)
    co["signal"] = co.ppset.map({ppsets[0]: 1, ppsets[1]: 2})
    co = co.merge(cs[["id", "studyId", "studyType", "projectId", "traitFromSource", "gene", "biosampleId", "leadVariantId"]]
                  .rename(columns={"id": "other"}), on="other", how="left")
    co = co[["signal", "ppset", "other", "studyId", "studyType", "projectId", "traitFromSource", "gene", "biosampleId",
             "leadVariantId", "colocalisationMethod", "numberColocalisingVariants", "h3", "h4", "clpp", "betaRatioSignAverage"]]
    co = co.sort_values(["signal", "h4", "other"], ascending=[True, False, True]).reset_index(drop=True)
    co.to_csv(RES / "pp_coloc_ot.tsv", sep="\t", index=False, float_format="%.6g")
    for s in (1, 2):
        x = co[(co.signal == s) & (co.studyId == MERTK_STUDY)]
        out[f"s{s}_coloc_mertk"] = x[["h4", "clpp", "betaRatioSignAverage", "other"]].to_dict("records")
        y = co[(co.signal == s) & (co.projectId == "UKB_PPP_EUR")]
        out[f"s{s}_coloc_ukbppp"] = {str(t.split(":")[0]): float(h) for t, h in zip(y.traitFromSource, y.h4)}
        z = co[(co.signal == s) & (co.gene == "NOX4")]
        out[f"s{s}_coloc_nox4_h4_max"] = float(z.h4.max()) if len(z) else None

    # NOX4 molecular QTL sets in the window and the leads' effects in them
    nq = cs[(cs.geneId == NOX4) & cs.studyType.astype(str).str.contains("qtl")].copy()
    nq = nq.merge(q[q.rsid == "rs2289125"][["credibleSetId", "reportedBeta", "p", "posteriorProbability"]]
                  .rename(columns={"credibleSetId": "id", "reportedBeta": "beta_rs2289125", "p": "p_rs2289125",
                                   "posteriorProbability": "pip_rs2289125"}), on="id", how="left")
    for k, s in [("s1", ppsets[0]), ("s2", ppsets[1])]:
        nq[f"clpp_pp_{k}"] = nq.id.map(clpp[clpp.credibleSetId_g == s].set_index("credibleSetId_o").clpp).fillna(0.0)
    nq = nq.sort_values(["clpp_pp_s2", "id"], ascending=[False, True]).reset_index(drop=True)
    nq.to_csv(RES / "nox4_qtl_sets.tsv", sep="\t", index=False, float_format="%.6g")
    out["n_nox4_qtl_sets"] = int(len(nq))
    out["n_nox4_qtl_sets_with_rs2289125"] = int(nq.beta_rs2289125.notna().sum())
    out["n_nox4_qtl_sets_clpp_s1_ge001"] = int((nq.clpp_pp_s1 >= 0.01).sum())
    out["n_nox4_qtl_sets_clpp_s2_ge001"] = int((nq.clpp_pp_s2 >= 0.01).sum())
    best = nq.iloc[0]
    out["nox4_best_s2"] = {"studyId": best.studyId, "biosampleId": best.biosampleId, "leadVariantId": best.leadVariantId,
                           "beta_rs2289125": float(best.beta_rs2289125), "p_rs2289125": float(best.p_rs2289125),
                           "clpp": float(best.clpp_pp_s2)}

    # variant PIPs of the four signal sets for the locus panel
    rows = []
    for key in ["s1_pp", "s2_pp", "s1_mertk", "s2_mertk"]:
        x = v[v.credibleSetId == sig[key]["credibleSetId"]].copy()
        x["track"] = key
        rows.append(x)
    x = v[v.credibleSetId == nq.iloc[0].id].copy()
    x["track"] = "nox4_eqtl"
    rows.append(x)
    pips = pd.concat(rows)
    pips["position"] = pips.variantId.str.split("_").str[1].astype(int)
    pips = pips.sort_values(["track", "position", "variantId"]).reset_index(drop=True)
    pips[["track", "credibleSetId", "variantId", "position", "posteriorProbability", "reportedBeta"]].to_csv(
        RES / "locus_pips.tsv", sep="\t", index=False, float_format="%.6g")
    out["lead_positions"] = {k: int(vv.split("_")[1]) for k, vv in LEADS.items()}

    (RES / "ot_nox4.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=str) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True, default=str))


if __name__ == "__main__":
    main()
