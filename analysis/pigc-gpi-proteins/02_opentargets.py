"""Open Targets Platform 26.12 credible sets around PIGC (GRCh38 chr1:172,191,827-172,691,827, 250 kb either side of
rs1063412, PIGC Pro266Ser).

Every pQTL credible set led from inside the window, and every molecular-QTL credible set (eQTL, sQTL, tuQTL, and
single-cell eQTL) of a protein-coding gene that overlaps the window, is extracted with all its variants. From these:
  results/ot_genes.tsv            protein-coding genes overlapping the window (GRCh38 coordinates from the target table)
  results/ot_window_sets.tsv      one row per credible set: study, project, gene, trait, lead, method, top log10 p
  results/ot_window_variants.tsv.gz  their variants (PIP, beta, p)
  results/ot_pqtl_sets.tsv        pQTL sets led from the window (every project), with the PIP, log10 p, and beta of
                                  rs1063412-A (beta of the alternative allele A, Ser266) where the set contains it
  results/ot_clpp.tsv             colocalization posterior probability (CLPP, the sum over shared variants of the
                                  product of PIPs) between each UK Biobank pQTL set that contains rs1063412 and the
                                  molecular-QTL sets of each window gene (maximum per gene)
  results/ot_qtl_rs1063412.tsv    molecular-QTL sets that contain rs1063412, with its PIP and beta
Reads the parquet files in row groups, so memory stays under a few GB (one core, a few minutes)."""
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pigc-gpi-proteins"
OT = DATA / "pigc-gpi-proteins/dl/opentargets_26.12"
RES = A / "results"
CHROM, POS = "1", 172_441_827
LO, HI = POS - 250_000, POS + 250_000
VID = "1_172441827_G_A"   # rs1063412, alternative allele A = Ser266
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
    RES.mkdir(exist_ok=True)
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
    win = win[["approvedSymbol", "id", "chromosome", "start", "end", "strand"]].sort_values("start")
    win.to_csv(RES / "ot_genes.tsv", sep="\t", index=False)
    genes = set(win.approvedSymbol)
    print("window genes:", sorted(genes), flush=True)
    st["gene"] = st.geneId.map(dict(zip(tg.id, tg.approvedSymbol)))
    cs = cs.merge(st, on="studyId", how="left")
    lead_pos = cs.leadVariantId.str.split("_").str[1].astype(int)
    cs = cs[((cs.studyType == "pqtl") & lead_pos.between(LO, HI)) |
            (cs.studyType.isin(QTL_TYPES) & cs.gene.isin(genes))].copy()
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
    cs["top_log10p"] = cs.id.map(v.groupby("credibleSetId").log10p.max())
    cs = cs.sort_values(["studyType", "gene", "id"]).reset_index(drop=True)
    cs.to_csv(RES / "ot_window_sets.tsv", sep="\t", index=False)
    v.to_csv(RES / "ot_window_variants.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})

    at = v[v.variantId == VID].set_index("credibleSetId")
    # pQTL sets led from the window, every project
    pqs = cs[cs.studyType == "pqtl"].copy()
    pqs["contains_rs1063412"] = pqs.id.isin(at.index)
    for c, src in [("pip_rs1063412", "posteriorProbability"), ("log10p_rs1063412", "log10p"),
                   ("beta_rs1063412_A", "reportedBeta")]:
        pqs[c] = pqs.id.map(at[src])
    pqs["n_variants"] = pqs.id.map(v.groupby("credibleSetId").size())
    pqs = pqs.rename(columns={"gene": "protein", "id": "credibleSetId"})
    pqs = pqs[["protein", "projectId", "studyId", "traitFromSource", "credibleSetId", "leadVariantId",
               "fineMappingMethod", "n_variants", "top_log10p", "contains_rs1063412", "pip_rs1063412",
               "log10p_rs1063412", "beta_rs1063412_A"]].sort_values(["projectId", "protein", "top_log10p"],
                                                                     ascending=[True, True, False])
    pqs.to_csv(RES / "ot_pqtl_sets.tsv", sep="\t", index=False)

    # CLPP between the UK Biobank pQTL sets that contain rs1063412 and the molecular-QTL sets of each window gene
    q = cs[cs.studyType.isin(QTL_TYPES)]
    vq = v[v.credibleSetId.isin(set(q.id))][["credibleSetId", "variantId", "posteriorProbability"]]
    out = []
    for _, s in pqs[(pqs.projectId == "UKB_PPP_EUR") & pqs.contains_rs1063412].iterrows():
        vp = v[v.credibleSetId == s.credibleSetId][["variantId", "posteriorProbability"]]
        mm = vp.merge(vq, on="variantId", suffixes=("_p", "_q"))
        mm["pp"] = mm.posteriorProbability_p * mm.posteriorProbability_q
        cl = mm.groupby("credibleSetId").pp.sum().rename("clpp").reset_index()
        cl = cl.merge(q[["id", "gene", "studyType", "studyId"]], left_on="credibleSetId", right_on="id")
        for g in sorted(genes):
            sub = cl[cl.gene == g]
            best = sub.sort_values(["clpp", "credibleSetId"], ascending=[False, True]).head(1)
            out.append(dict(protein=s.protein, pqtl_set=s.credibleSetId, qtl_gene=g,
                            max_clpp=float(best.clpp.iloc[0]) if len(best) else 0.0,
                            best_qtl_type=best.studyType.iloc[0] if len(best) else "",
                            best_qtl_study=best.studyId.iloc[0] if len(best) else "",
                            n_qtl_sets_shared=int((sub.clpp > 0).sum())))
    pd.DataFrame(out).to_csv(RES / "ot_clpp.tsv", sep="\t", index=False)

    # molecular-QTL sets that contain rs1063412
    qa = q[q.id.isin(at.index)].copy()
    qa["pip_rs1063412"] = qa.id.map(at.posteriorProbability)
    qa["beta_rs1063412_A"] = qa.id.map(at.reportedBeta)
    qa["log10p_rs1063412"] = qa.id.map(at.log10p)
    qa = qa[["gene", "studyType", "projectId", "studyId", "biosampleId", "condition", "id", "leadVariantId",
             "pip_rs1063412", "beta_rs1063412_A", "log10p_rs1063412"]].sort_values(["gene", "studyType", "studyId"])
    qa.to_csv(RES / "ot_qtl_rs1063412.tsv", sep="\t", index=False)
    u = pqs[(pqs.projectId == "UKB_PPP_EUR") & pqs.contains_rs1063412]
    print(u[["protein", "leadVariantId", "top_log10p", "pip_rs1063412", "beta_rs1063412_A"]].to_string(index=False))
    print(qa.groupby(["gene", "studyType"]).size().to_string())


if __name__ == "__main__":
    main()
