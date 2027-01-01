#!/usr/bin/env python3
"""Step 1: the 3q13 HDL cholesterol / apoA-I locus in Open Targets Platform 26.12.

Selects the GWAS credible sets that overlap C3orf85 +/- 500 kb, have C3orf85 as their top locus-to-gene (L2G) gene and
an HDL or apolipoprotein A-I trait; computes colocalisation with every molecular-QTL credible set in the same window as
the sum over shared variants of the product of posterior inclusion probabilities (CLPP, as in eCAVIAR); reads the
direction of effect at the shared variant with the largest PIP product; and collects Open Targets' own colocalisation
results (COLOC H4) for the same sets. Writes small tables to results/.

Memory: about 10 GB at peak (L2G and colocalisation tables are filtered on read). Run through SLURM (compute.sbatch).
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OT = DATA / "c3orf85-hdl" / "dl" / "opentargets_26.12"
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)

GENES = {"C3orf85": "ENSG00000241224", "MORC1": "ENSG00000114487", "LINC00488": "ENSG00000214381"}
SYM_OF = {v: k for k, v in GENES.items()}
FLANK = 500_000
# HDL and apolipoprotein A-I traits (UK Biobank "Apolipoprotein A" is apoA-I); apoB, LDL and triglyceride traits excluded
TRAIT = re.compile(r"HDL|high[- ]density lipoprotein|apolipoprotein a(?![- ]?(iv|4|b))|apoa-?1|apoa-?i\b", re.I)
TRAIT_EXCL = re.compile(r"apolipoprotein b|ldl|triglycer", re.I)
LEAD = "3_109146351_G_A"  # rs73216700, the lead variant named in the apoA-IV GWAS (hg38 3:109,146,351)


def table(name, columns=None, filt=None):
    t = ds.dataset(str(OT / name), format="parquet").to_table(columns=columns, filter=filt)
    cols = []
    for c in t.columns:  # dictionary-encoded columns (unsigned indices) cannot go to pandas directly
        cols.append(pc.cast(c, c.type.value_type) if pa.types.is_dictionary(c.type) else c)
    return pa.table(cols, names=t.column_names).to_pandas()


def pos(v):
    return int(v.split("_")[1])


def main():
    out = {}
    tg = table("target", ["id", "approvedSymbol", "biotype", "genomicLocation"])
    tg["chrom"] = tg.genomicLocation.map(lambda x: str(x["chromosome"]))
    tg["start"] = tg.genomicLocation.map(lambda x: int(x["start"]))
    tg["end"] = tg.genomicLocation.map(lambda x: int(x["end"]))
    tg["strand"] = tg.genomicLocation.map(lambda x: int(x["strand"]))
    sym = dict(zip(tg.id, tg.approvedSymbol))
    c3 = tg[tg.id == GENES["C3orf85"]].iloc[0]
    w0, w1 = c3.start - FLANK, c3.end + FLANK
    out["c3orf85_start"], out["c3orf85_end"] = int(c3.start), int(c3.end)
    for g, e in GENES.items():
        r = tg[tg.id == e].iloc[0]
        out[f"{g}_location"] = [r.chrom, int(r.start), int(r.end), int(r.strand)]
    genes = tg[(tg.chrom == "3") & (tg.end >= 108_850_000) & (tg.start <= 109_450_000)]
    genes = genes[["id", "approvedSymbol", "biotype", "start", "end", "strand"]].sort_values(["start", "id"])
    genes.to_csv(RES / "locus_genes.tsv", sep="\t", index=False)

    cs = table("credible_set", ["id", "chromosome", "locusStart", "locusEnd", "studyId", "studyType", "leadVariantId"],
               (pc.field("locusEnd") >= w0) & (pc.field("locusStart") <= w1))
    cs["chromosome"] = cs.chromosome.astype(str)
    cs["studyType"] = cs.studyType.astype(str)
    cs = cs[(cs.chromosome == "3") & (cs.locusEnd >= w0) & (cs.locusStart <= w1)].copy()
    st = table("study", ["studyId", "projectId", "traitFromSource", "geneId", "biosampleId", "publicationFirstAuthor",
                         "pubmedId", "nSamples"])
    cs = cs.merge(st, on="studyId", how="left")
    out["n_sets_window"] = int(len(cs))
    out["n_sets_window_by_type"] = {k: int(v) for k, v in sorted(cs.studyType.value_counts().items())}

    gw_all = cs[cs.studyType == "gwas"].copy()
    l2g = table("l2g_prediction", ["credibleSetId", "geneId", "score"],
                pc.field("credibleSetId").isin(pa.array(sorted(gw_all.id))))
    l2g = l2g.sort_values(["credibleSetId", "score", "geneId"], ascending=[True, False, True])
    l2g["rank"] = l2g.groupby("credibleSetId").cumcount() + 1
    top = l2g[l2g["rank"] == 1].set_index("credibleSetId")
    second = l2g[l2g["rank"] == 2].set_index("credibleSetId")
    gw_all["topL2G"] = gw_all.id.map(top.geneId).map(sym)
    gw_all["topL2Gscore"] = gw_all.id.map(top.score)
    # every HDL or apoA-I GWAS set whose lead variant lies within 50 kb of C3orf85, whatever its top L2G gene
    hdl_all = gw_all[gw_all.traitFromSource.fillna("").map(lambda s: bool(TRAIT.search(s)) and not TRAIT_EXCL.search(s))]
    lp = hdl_all.leadVariantId.map(pos)
    near = hdl_all[(lp >= c3.start - 50_000) & (lp <= c3.end + 50_000)].copy()
    vl = table("credible_set_variant", ["credibleSetId", "variantId"], pc.field("credibleSetId").isin(pa.array(sorted(near.id))))
    near["has_lead"] = near.id.isin(set(vl.loc[vl.variantId == LEAD, "credibleSetId"]))
    out["n_hdl_sets_window"] = int(len(hdl_all))
    out["n_hdl_sets_near"] = int(len(near))
    out["n_hdl_sets_near_c3orf85_top"] = int((near.topL2G == "C3orf85").sum())
    out["hdl_sets_near_other_top"] = [
        {"id": r.id, "trait": r.traitFromSource, "lead": r.leadVariantId, "topL2G": r.topL2G, "has_lead": bool(r.has_lead)}
        for r in near[near.topL2G != "C3orf85"].sort_values("id").itertuples()]
    # gene biotypes scored by the L2G model in the window's GWAS sets (LINC00488 is a lncRNA)
    bt = dict(zip(tg.id, tg.biotype))
    out["l2g_biotypes_window"] = {str(k): int(v) for k, v in l2g.geneId.map(bt).fillna("NA").value_counts().items()}
    c3top = gw_all[gw_all.topL2G == "C3orf85"].copy()
    out["n_gwas_sets_c3orf85_top_any_trait"] = int(len(c3top))
    keep = c3top.traitFromSource.fillna("").map(lambda s: bool(TRAIT.search(s)) and not TRAIT_EXCL.search(s))
    out["traits_dropped"] = sorted(c3top.loc[~keep, "traitFromSource"].fillna("NA").unique())
    gk = c3top[keep].copy()
    for g, e in GENES.items():
        gk[f"L2G_{g}"] = gk.id.map(l2g[l2g.geneId == e].set_index("credibleSetId").score)
    gk["secondL2G"] = gk.id.map(second.geneId).map(sym)
    gk["secondL2Gscore"] = gk.id.map(second.score)
    gk = gk.sort_values("id").reset_index(drop=True)
    out["n_sets"] = int(len(gk))
    out["n_traits"] = int(gk.traitFromSource.nunique())
    out["n_studies"] = int(gk.studyId.nunique())
    out["n_projects"] = int(gk.projectId.nunique())

    qtl = cs[cs.studyType.str.contains("qtl")].copy()
    qtl["qtlGene"] = qtl.geneId.map(sym).fillna(qtl.geneId)
    out["n_qtl_sets_window"] = int(len(qtl))
    out["n_qtl_genes_window"] = int(qtl.qtlGene.nunique())
    ids = sorted(set(gk.id) | set(qtl.id))
    v = table("credible_set_variant", ["credibleSetId", "variantId", "posteriorProbability", "reportedBeta"],
              pc.field("credibleSetId").isin(pa.array(ids)))
    gv = v[v.credibleSetId.isin(set(gk.id))]
    qv = v[v.credibleSetId.isin(set(qtl.id))]
    m = gv.merge(qv, on="variantId", suffixes=("_g", "_q"))
    m["pp"] = m.posteriorProbability_g * m.posteriorProbability_q
    pairs = m.groupby(["credibleSetId_g", "credibleSetId_q"]).agg(clpp=("pp", "sum"), n_shared=("variantId", "size")).reset_index()
    topv = m.sort_values(["pp", "variantId"], ascending=[False, True]).groupby(["credibleSetId_g", "credibleSetId_q"]).head(1)
    topv = topv.rename(columns={"variantId": "topVariant", "reportedBeta_g": "beta_gwas", "reportedBeta_q": "beta_qtl"})
    topv["direction"] = np.sign(topv.beta_gwas * topv.beta_qtl)
    pairs = pairs.merge(topv[["credibleSetId_g", "credibleSetId_q", "topVariant", "beta_gwas", "beta_qtl", "direction"]],
                        on=["credibleSetId_g", "credibleSetId_q"])
    pairs = pairs.merge(qtl[["id", "qtlGene", "studyType", "studyId", "biosampleId", "projectId"]]
                        .rename(columns={"id": "credibleSetId_q"}), on="credibleSetId_q")
    pairs = pairs.merge(gk[["id", "traitFromSource"]].rename(columns={"id": "credibleSetId_g"}), on="credibleSetId_g")
    pairs = pairs.sort_values(["clpp", "credibleSetId_g", "credibleSetId_q"], ascending=[False, True, True]).reset_index(drop=True)
    pairs.to_csv(RES / "clpp_pairs.tsv", sep="\t", index=False, float_format="%.6g")

    gene = pairs.groupby("qtlGene").agg(max_clpp=("clpp", "max"), n_pairs=("clpp", "size"),
                                        n_gwas_sets=("credibleSetId_g", "nunique"),
                                        n_pairs_ge001=("clpp", lambda x: int((x >= 0.01).sum()))).reset_index()
    gene = gene.sort_values(["max_clpp", "qtlGene"], ascending=[False, True]).reset_index(drop=True)
    gene.to_csv(RES / "clpp_gene_max.tsv", sep="\t", index=False, float_format="%.6g")
    out["n_qtl_genes_sharing_variants"] = int(len(gene))
    for g in GENES:
        r = gene[gene.qtlGene == g]
        out[f"max_clpp_{g}"] = float(r.max_clpp.iloc[0]) if len(r) else 0.0
        b = pairs[pairs.qtlGene == g].head(1)
        out[f"best_pair_{g}"] = b[["credibleSetId_g", "credibleSetId_q", "studyId", "studyType", "biosampleId", "projectId",
                                    "traitFromSource", "topVariant", "n_shared"]].iloc[0].astype(str).to_dict() if len(b) else None
    others = gene[~gene.qtlGene.isin(GENES)]
    out["max_clpp_other_gene"] = float(others.max_clpp.max()) if len(others) else 0.0
    out["max_clpp_other_gene_name"] = str(others.qtlGene.iloc[0]) if len(others) else ""

    # direction: for each GWAS set, the C3orf85 QTL partner with the highest CLPP
    best = pairs[pairs.qtlGene == "C3orf85"].sort_values(["clpp", "credibleSetId_q"], ascending=[False, True])
    best = best.groupby("credibleSetId_g").head(1).sort_values("credibleSetId_g").reset_index(drop=True)
    best.to_csv(RES / "direction_c3orf85.tsv", sep="\t", index=False, float_format="%.6g")
    out["direction_n"] = int(len(best))
    out["direction_opposite"] = int((best.direction < 0).sum())
    out["direction_same"] = int((best.direction > 0).sum())
    out["direction_best_qtl_studies"] = {k: int(v) for k, v in sorted(best.studyId.value_counts().items())}
    bl = pairs[pairs.qtlGene == "LINC00488"].sort_values(["clpp", "credibleSetId_q"], ascending=[False, True])
    bl = bl.groupby("credibleSetId_g").head(1)
    out["direction_linc_n"] = int(len(bl))
    out["direction_linc_opposite"] = int((bl.direction < 0).sum())

    # C3orf85 QTL sets in the window and their best CLPP with the HDL/apoA-I sets
    c3q = qtl[qtl.qtlGene == "C3orf85"][["id", "studyId", "studyType", "biosampleId", "projectId", "leadVariantId"]].copy()
    c3q["max_clpp"] = c3q.id.map(pairs.groupby("credibleSetId_q").clpp.max()).fillna(0.0)
    c3q = c3q.sort_values(["max_clpp", "id"], ascending=[False, True])
    c3q.to_csv(RES / "c3orf85_qtl_sets.tsv", sep="\t", index=False, float_format="%.6g")
    out["n_c3orf85_qtl_sets"] = int(len(c3q))
    out["n_c3orf85_qtl_sets_clpp_ge001"] = int((c3q.max_clpp >= 0.01).sum())

    # Open Targets precomputed colocalisation for the selected GWAS sets
    gwids = pa.array(sorted(gk.id))
    co = table("colocalisation", None, (pc.field("chromosome") == "3") &
               (pc.field("leftLocusId").isin(gwids) | pc.field("rightLocusId").isin(gwids)))
    left = co.leftLocusId.isin(set(gk.id))
    co["gwas"] = co.leftLocusId.where(left, co.rightLocusId)
    co["other"] = co.rightLocusId.where(left, co.leftLocusId)
    allcs = cs[["id", "studyId", "studyType", "geneId"]].copy()
    allcs["gene"] = allcs.geneId.map(sym).fillna(allcs.geneId)
    co = co.merge(allcs[["id", "studyId", "studyType", "gene"]].rename(columns={"id": "other"}), on="other", how="left")
    co = co.merge(st[["studyId", "projectId", "biosampleId"]], on="studyId", how="left")
    coq = co[co.studyType.fillna("").str.contains("qtl") & co.colocalisationMethod.str.upper().str.contains("COLOC")].copy()
    coq = coq[["gwas", "other", "gene", "studyId", "studyType", "projectId", "biosampleId", "colocalisationMethod",
               "numberColocalisingVariants", "h3", "h4", "clpp"]]
    coq = coq.sort_values(["gene", "gwas", "h4", "other"], ascending=[True, True, False, True]).reset_index(drop=True)
    coq.to_csv(RES / "ot_coloc_qtl.tsv", sep="\t", index=False, float_format="%.6g")
    per = coq.groupby(["gene", "gwas"]).h4.max().reset_index()
    per.to_csv(RES / "ot_coloc_gene_by_set.tsv", sep="\t", index=False, float_format="%.6g")
    out["n_coloc_rows_qtl"] = int(len(coq))
    out["n_coloc_genes"] = int(per.gene.nunique())
    for g in GENES:
        x = per[per.gene == g]
        out[f"h4_max_{g}"] = float(x.h4.max()) if len(x) else float("nan")
        out[f"h4_median_{g}"] = float(x.h4.median()) if len(x) else float("nan")
        out[f"h4_min_{g}"] = float(x.h4.min()) if len(x) else float("nan")
        out[f"h4_n_sets_{g}"] = int(len(x))
        out[f"h4_n_sets_ge08_{g}"] = int((x.h4 >= 0.8).sum())
    genes08 = per[per.h4 >= 0.8].groupby("gene").gwas.nunique()
    out["genes_h4_ge08"] = {k: int(v) for k, v in sorted(genes08.items())}
    oth = per[~per.gene.isin(GENES)]
    out["h4_max_other_gene"] = float(oth.h4.max()) if len(oth) else float("nan")
    out["h4_max_other_gene_name"] = str(oth.sort_values(["h4", "gene"], ascending=[False, True]).gene.iloc[0]) if len(oth) else ""

    # L2G ranges over the selected sets
    for g in ["C3orf85", "MORC1"]:
        s = gk[f"L2G_{g}"]
        out[f"l2g_{g}_min"], out[f"l2g_{g}_max"], out[f"l2g_{g}_median"] = float(s.min()), float(s.max()), float(s.median())
        out[f"l2g_{g}_n"] = int(s.notna().sum())
    out["l2g_LINC00488_n"] = int(gk.L2G_LINC00488.notna().sum())
    out["second_l2g_counts"] = {k: int(v) for k, v in sorted(gk.secondL2G.value_counts().items())}
    gk["nSamples"] = gk["nSamples"].astype("Int64")  # keep sample sizes exact (float_format would round them)
    gk.drop(columns=["chromosome"]).to_csv(RES / "gwas_sets.tsv", sep="\t", index=False, float_format="%.6g")

    # lead variant rs73216700: allele effects in the GWAS sets and in the best QTL sets
    lv = v[v.variantId == LEAD].merge(cs[["id", "studyId", "studyType", "traitFromSource", "geneId"]]
                                      .rename(columns={"id": "credibleSetId"}), on="credibleSetId")
    lv["gene"] = lv.geneId.map(sym)
    lv = lv[lv.credibleSetId.isin(set(gk.id)) | lv.gene.isin(list(GENES))]
    lv = lv.sort_values(["studyType", "credibleSetId"]).reset_index(drop=True)
    lv.to_csv(RES / "lead_variant_effects.tsv", sep="\t", index=False, float_format="%.6g")
    lg = lv[lv.credibleSetId.isin(set(gk.id))]
    out["lead_in_n_gwas_sets"] = int(len(lg))
    out["lead_gwas_beta_positive"] = int((lg.reportedBeta > 0).sum())
    for g in GENES:
        b = out[f"best_pair_{g}"]
        if b is None:
            continue
        r = lv[lv.credibleSetId == b["credibleSetId_q"]]
        out[f"lead_beta_in_best_{g}_qtl"] = float(r.reportedBeta.iloc[0]) if len(r) else None

    # variant PIPs for the locus panel: the GWAS set and QTL sets of the best pairs
    pick = {"gwas": out["best_pair_C3orf85"]["credibleSetId_g"]}
    for g in GENES:
        if out[f"best_pair_{g}"] is not None:
            pick[g] = out[f"best_pair_{g}"]["credibleSetId_q"]
    rows = []
    for lab, cid in pick.items():
        x = v[v.credibleSetId == cid].copy()
        x["track"] = lab
        rows.append(x)
    pips = pd.concat(rows)
    pips["position"] = pips.variantId.map(pos)
    pips = pips.sort_values(["track", "position", "variantId"]).reset_index(drop=True)
    pips.to_csv(RES / "locus_pips.tsv", sep="\t", index=False, float_format="%.6g")
    out["locus_tracks"] = pick

    (RES / "ot_locus.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=str) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True, default=str))


if __name__ == "__main__":
    main()
