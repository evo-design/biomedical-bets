"""Open Targets Platform 26.12 credible sets around PGAP6 (GRCh38 chr16:250,000-520,000).

Every pQTL credible set led from inside the window, and every molecular-QTL credible set (eQTL, sQTL, tuQTL, and
single-cell eQTL) of PGAP6 or MRPL28 whose lead lies in the window or whose locus overlaps it, is extracted with all its
variants. From these:
  results/ot_window_sets.tsv     one row per credible set: study, project, gene, trait, lead, method, top log10 p
  results/ot_window_variants.tsv.gz  their variants (PIP, beta, p)
  results/ot_pqtl_sets.tsv       UK Biobank (UKB-PPP) pQTL sets led from the window (every protein), with the PIP and log10 p of
                                 the named variants, classified as the common-haplotype signal (contains rs2071916 or
                                 I310V), the R567W signal (contains R567W and not the common variants), or other
  results/ot_clpp.tsv            colocalization posterior probability (CLPP, the sum over shared variants of the
                                 product of PIPs) between each common-haplotype or R567W pQTL set and the
                                 molecular-QTL sets of PGAP6 and MRPL28 (maximum per gene)
  results/ot_pgap6_qtl.tsv       PGAP6 and MRPL28 molecular-QTL sets that contain I310V, R567W, or rs3830160
  results/ot_genes.tsv           protein-coding genes overlapping the window (GRCh38 coordinates from the target table)
Reads the parquet files in row groups, so memory stays under about 2 GB (one core, a few minutes)."""
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pgap6-gpi-release"
OT = DATA / "pgap6-gpi-release/dl/opentargets_26.12"
RES = A / "results"
CHROM, LO, HI = "16", 250_000, 520_000
KEY = {"rs2071916": "16_376476_T_C", "I310V_rs2071915": "16_376432_T_C", "R567W_rs3743887": "16_374277_G_A",
       "rs3830160": "16_369092_A_G", "rs28365941": "16_283138_T_C"}
QTL_TYPES = ["eqtl", "sqtl", "tuqtl", "sceqtl", "scsqtl", "sctuqtl"]


def plain(t):
    cols = [pc.cast(c, pa.string()) if pa.types.is_dictionary(c.type) else c for c in t.columns]
    return pa.table(cols, names=t.schema.names).to_pandas()


def files(ds):
    fs = sorted((OT / ds).glob("*.parquet"))
    if not fs:
        raise SystemExit(f"no parquet files in {OT / ds}")
    return fs


def main():
    parts = []
    for f in files("credible_set"):
        pf = pq.ParquetFile(f)
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=["id", "chromosome", "locusStart", "locusEnd", "studyId", "studyType",
                                              "leadVariantId", "fineMappingMethod"])
            t = t.filter(pc.equal(pc.cast(t["chromosome"], pa.string()), CHROM))
            if t.num_rows:
                parts.append(plain(t))
    cs = pd.concat(parts, ignore_index=True)
    lead_pos = cs.leadVariantId.str.split("_").str[1].astype(int)
    cs = cs[lead_pos.between(LO, HI) | ((cs.locusStart <= HI) & (cs.locusEnd >= LO))].copy()
    st = pd.concat([plain(pq.read_table(f, columns=["studyId", "projectId", "traitFromSource", "geneId",
                                                       "biosampleId", "condition"])) for f in files("study")])
    tg = pd.concat([pq.read_table(f, columns=["id", "approvedSymbol", "biotype", "genomicLocation"]).to_pandas()
                    for f in files("target")])
    loc = pd.json_normalize(tg.genomicLocation.tolist())
    tg = pd.concat([tg.drop(columns=["genomicLocation"]).reset_index(drop=True), loc], axis=1)
    win = tg[(tg.chromosome == CHROM) & (tg.biotype == "protein_coding") & (tg.end >= LO) & (tg.start <= HI)]
    win[["approvedSymbol", "id", "chromosome", "start", "end", "strand"]].sort_values("start").to_csv(
        RES / "ot_genes.tsv", sep="\t", index=False)
    st["gene"] = st.geneId.map(dict(zip(tg.id, tg.approvedSymbol)))
    cs = cs.merge(st, on="studyId", how="left")
    # keep the pQTL sets led from inside the window and every molecular-QTL set of PGAP6 or MRPL28
    lead_pos = cs.leadVariantId.str.split("_").str[1].astype(int)
    cs = cs[((cs.studyType == "pqtl") & lead_pos.between(LO, HI)) |
            (cs.studyType.isin(QTL_TYPES) & cs.gene.isin(["PGAP6", "MRPL28"]))].copy()
    print(f"credible sets kept: {len(cs)}", cs.studyType.value_counts().to_dict(), flush=True)

    ids = pa.array(sorted(cs.id))
    parts = []
    cols = ["credibleSetId", "variantId", "pValueMantissa", "pValueExponent", "effectAlleleFrequency",
            "reportedBeta", "reportedStandardError", "posteriorProbability"]
    for f in files("credible_set_variant"):
        pf = pq.ParquetFile(f)
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=cols)
            t = t.filter(pc.is_in(t["credibleSetId"], value_set=ids))
            if t.num_rows:
                parts.append(t.to_pandas())
    v = pd.concat(parts, ignore_index=True)
    v["log10p"] = -(v.pValueExponent.astype(float) + np.log10(v.pValueMantissa.astype(float).clip(lower=1e-300)))
    v = v.sort_values(["credibleSetId", "variantId"]).reset_index(drop=True)
    print(f"variants: {len(v)} in {v.credibleSetId.nunique()} sets", flush=True)
    top = v.groupby("credibleSetId").log10p.max()
    cs["top_log10p"] = cs.id.map(top)
    cs = cs.sort_values(["studyType", "gene", "id"]).reset_index(drop=True)
    cs.to_csv(RES / "ot_window_sets.tsv", sep="\t", index=False)
    v.to_csv(RES / "ot_window_variants.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})

    # pQTL sets of the proteins near PGAP6 in UKB-PPP
    pq_sets = cs[(cs.studyType == "pqtl") & (cs.projectId == "UKB_PPP_EUR")]
    rows = []
    for _, s in pq_sets.iterrows():
        vv = v[v.credibleSetId == s.id].set_index("variantId")
        r = dict(protein=s.gene, credibleSetId=s.id, lead=s.leadVariantId, method=s.fineMappingMethod,
                 n_variants=len(vv), top_log10p=s.top_log10p)
        for k, vid in KEY.items():
            r[f"pip_{k}"] = float(vv.posteriorProbability.get(vid, 0.0))
            r[f"log10p_{k}"] = float(vv.log10p[vid]) if vid in vv.index else np.nan
            r[f"beta_{k}"] = float(vv.reportedBeta[vid]) if vid in vv.index else np.nan
        common = (r["pip_rs2071916"] > 0) or (r["pip_I310V_rs2071915"] > 0)
        r["signal"] = "common" if common else ("R567W" if r["pip_R567W_rs3743887"] > 0 else "other")
        rows.append(r)
    kp = pd.DataFrame(rows).sort_values(["protein", "top_log10p"], ascending=[True, False])
    kp.to_csv(RES / "ot_pqtl_sets.tsv", sep="\t", index=False)

    # CLPP between the common-haplotype pQTL sets and PGAP6 / MRPL28 molecular-QTL sets
    q = cs[cs.studyType.isin(QTL_TYPES) & cs.gene.isin(["PGAP6", "MRPL28"])]
    vq = v[v.credibleSetId.isin(set(q.id))][["credibleSetId", "variantId", "posteriorProbability"]]
    out = []
    for _, s in kp[kp.signal != "other"].iterrows():
        vp = v[v.credibleSetId == s.credibleSetId][["variantId", "posteriorProbability"]]
        mm = vp.merge(vq, on="variantId", suffixes=("_p", "_q"))
        mm["pp"] = mm.posteriorProbability_p * mm.posteriorProbability_q
        cl = mm.groupby("credibleSetId").pp.sum().rename("clpp").reset_index()
        cl = cl.merge(q[["id", "gene", "studyType", "studyId", "biosampleId"]], left_on="credibleSetId", right_on="id")
        for g in ["PGAP6", "MRPL28"]:
            sub = cl[cl.gene == g]
            best = sub.sort_values(["clpp", "credibleSetId"], ascending=[False, True]).head(1)
            out.append(dict(protein=s.protein, signal=s.signal, pqtl_set=s.credibleSetId, qtl_gene=g,
                            max_clpp=float(best.clpp.iloc[0]) if len(best) else 0.0,
                            best_qtl_type=best.studyType.iloc[0] if len(best) else "",
                            best_qtl_study=best.studyId.iloc[0] if len(best) else "",
                            n_qtl_sets_shared=int((sub.clpp > 0).sum())))
    pd.DataFrame(out).to_csv(RES / "ot_clpp.tsv", sep="\t", index=False)

    # PGAP6 / MRPL28 molecular-QTL sets that contain I310V, R567W, or rs3830160
    rows = []
    for _, s in q.iterrows():
        vv = v[v.credibleSetId == s.id].set_index("variantId")
        for k in ["I310V_rs2071915", "R567W_rs3743887", "rs3830160"]:
            if KEY[k] in vv.index:
                rows.append(dict(gene=s.gene, qtl_type=s.studyType, studyId=s.studyId, project=s.projectId,
                                 biosample=s.biosampleId, condition=s.condition, credibleSetId=s.id, variant=k,
                                 pip=float(vv.posteriorProbability[KEY[k]]), beta=float(vv.reportedBeta[KEY[k]]),
                                 log10p=float(vv.log10p[KEY[k]]), lead=s.leadVariantId))
    pd.DataFrame(rows).sort_values(["variant", "gene", "pip"], ascending=[True, True, False]).to_csv(
        RES / "ot_pgap6_qtl.tsv", sep="\t", index=False)
    print(kp[["protein", "signal", "lead", "top_log10p", "pip_rs2071916", "pip_I310V_rs2071915",
              "pip_R567W_rs3743887", "pip_rs3830160"]].to_string(index=False))


if __name__ == "__main__":
    main()
