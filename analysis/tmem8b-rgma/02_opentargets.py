"""Open Targets Platform 26.12 credible sets for the TMEM8B locus at 9p13 and the RGMA and hemojuvelin assays.

Extracted with all their variants:
  (a) every credible set, of any study type, that contains rs1885372 (9_35838033_A_G) or rs10738948 (9_35833451_T_C),
      the two lead variants of the plasma RGMA signal;
  (b) every UK Biobank (UKB-PPP) pQTL credible set led from chr9:35,588,033-36,088,033 (rs1885372 +/- 250 kb);
  (c) every credible set, genome-wide, of the RGMA, RGMB, and hemojuvelin (HJV) studies in UKB-PPP and in the Fenland
      SomaScan study (Pietzner et al. 2021), and of RGMA in the Olink meta-analysis of Koprulu et al. 2026;
  (d) every credible set tested for colocalisation with a set of (a).
Outputs
  results/ot_sets.tsv              one row per credible set (study, project, gene, trait, author, lead, top log10 P,
                                   PIP and beta of the two lead variants; betas are for the alternative alleles G and C;
                                   contains_lead marks sets that contain a lead, the others are (b), (c), or (d))
  results/ot_variants.tsv.gz       their variants
  results/ot_ukbppp_count.tsv      number of UKB-PPP pQTL studies (proteins) in the release
  results/ot_genes.tsv             protein-coding genes overlapping the window (GRCh38 coordinates from the target table)
  results/ot_coloc.tsv             every colocalisation test (COLOC and eCAVIAR) between two credible sets of which at
                                   least one contains a lead variant, with study, gene, and trait of both sides
Runs on SLURM (02_opentargets.sbatch); reads the parquet files in row groups."""
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/tmem8b-rgma"
OT = DATA / "tmem8b-rgma/dl/opentargets_26.12"
RES = A / "results"
LEADS = {"rs1885372": "9_35838033_A_G", "rs10738948": "9_35833451_T_C"}
CHROM, LO, HI = "9", 35_588_033, 36_088_033
ASSAY_GENES = ["RGMA", "RGMB", "HJV"]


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
    st = pd.concat([plain(pq.read_table(f, columns=["studyId", "projectId", "studyType", "traitFromSource", "geneId",
                                                       "biosampleId", "publicationFirstAuthor", "pubmedId",
                                                       "nSamples"])) for f in files("study")])
    tg = pd.concat([pq.read_table(f, columns=["id", "approvedSymbol", "biotype", "genomicLocation"]).to_pandas()
                    for f in files("target")])
    loc = pd.json_normalize(tg.genomicLocation.tolist())
    tg = pd.concat([tg.drop(columns=["genomicLocation"]).reset_index(drop=True), loc], axis=1)
    win = tg[(tg.chromosome == CHROM) & (tg.biotype == "protein_coding") & (tg.end >= LO) & (tg.start <= HI)]
    win[["approvedSymbol", "id", "chromosome", "start", "end", "strand"]].sort_values("start").to_csv(
        RES / "ot_genes.tsv", sep="\t", index=False)
    st["gene"] = st.geneId.map(dict(zip(tg.id, tg.approvedSymbol)))
    ukb = st[(st.projectId == "UKB_PPP_EUR") & (st.studyType == "pqtl")]
    pd.DataFrame([dict(ukbppp_pqtl_studies=len(ukb), ukbppp_proteins=ukb.gene.nunique())]).to_csv(
        RES / "ot_ukbppp_count.tsv", sep="\t", index=False)
    trait = st.traitFromSource.fillna("").str.lower()
    author = st.publicationFirstAuthor.fillna("")
    assay = st[((st.projectId == "UKB_PPP_EUR") & st.gene.isin(ASSAY_GENES)) |
               (author.str.startswith("Pietzner") & trait.str.contains("repulsive guidance|hemojuvelin")) |
               (author.str.startswith("Koprulu") & (trait == "circulating rgma levels"))]
    assay_ids = set(assay.studyId)

    # (a) sets that contain either lead variant
    lead_ids = pa.array(sorted(LEADS.values()))
    s_a = set()
    for f in files("credible_set_variant"):
        pf = pq.ParquetFile(f)
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=["credibleSetId", "variantId"])
            t = t.filter(pc.is_in(t["variantId"], value_set=lead_ids))
            s_a |= set(t["credibleSetId"].to_pylist())
    # colocalisation tests touching a set that contains a lead (their partner sets are extracted too)
    parts = []
    lead_sets = pa.array(sorted(s_a))
    for f in files("colocalisation"):
        t = pq.read_table(f, filters=[("chromosome", "=", CHROM)])
        t = t.filter(pc.or_(pc.is_in(t["leftLocusId"], value_set=lead_sets),
                            pc.is_in(t["rightLocusId"], value_set=lead_sets)))
        if t.num_rows:
            parts.append(plain(t))
    co = pd.concat(parts, ignore_index=True)
    partners = set(co.leftLocusId) | set(co.rightLocusId)
    print(f"colocalisation tests touching a lead set: {len(co)}", flush=True)

    # (b) and (c) from the credible-set table
    parts = []
    for f in files("credible_set"):
        pf = pq.ParquetFile(f)
        for i in range(pf.num_row_groups):
            t = plain(pf.read_row_group(i, columns=["id", "chromosome", "studyId", "studyType", "leadVariantId",
                                                    "fineMappingMethod"]))
            pos = pd.to_numeric(t.leadVariantId.str.split("_").str[1], errors="coerce")
            keep = t.id.isin(s_a | partners) | t.studyId.isin(assay_ids) | (
                (t.studyType == "pqtl") & (t.chromosome == CHROM) & pos.between(LO, HI))
            parts.append(t[keep])
    cs = pd.concat(parts, ignore_index=True)
    cs = cs.merge(st.drop(columns=["studyType"]), on="studyId", how="left")
    cs = cs[cs.id.isin(s_a | partners) | cs.studyId.isin(assay_ids) | (cs.projectId == "UKB_PPP_EUR")].copy()
    cs["contains_lead"] = cs.id.isin(s_a)
    print(f"credible sets: {len(cs)} ({len(s_a)} contain a lead)", cs.studyType.value_counts().to_dict(), flush=True)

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
    v.to_csv(RES / "ot_variants.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})

    cs["top_log10p"] = cs.id.map(v.groupby("credibleSetId").log10p.max())
    lead_rows = v.merge(cs[["id", "leadVariantId"]], left_on=["credibleSetId", "variantId"],
                        right_on=["id", "leadVariantId"])
    cs["lead_beta"] = cs.id.map(dict(zip(lead_rows.credibleSetId, lead_rows.reportedBeta)))
    for k, vid in LEADS.items():
        sub = v[v.variantId == vid]
        cs[f"pip_{k}"] = cs.id.map(dict(zip(sub.credibleSetId, sub.posteriorProbability)))
        cs[f"beta_{k}"] = cs.id.map(dict(zip(sub.credibleSetId, sub.reportedBeta)))
        cs[f"log10p_{k}"] = cs.id.map(dict(zip(sub.credibleSetId, sub.log10p)))
    cs = cs.sort_values(["studyType", "projectId", "gene", "studyId", "id"]).reset_index(drop=True)
    cs.to_csv(RES / "ot_sets.tsv", sep="\t", index=False)
    info = cs.set_index("id")[["studyId", "studyType", "projectId", "gene", "traitFromSource", "publicationFirstAuthor",
                               "leadVariantId", "biosampleId", "contains_lead"]]
    for side in ["left", "right"]:
        sub = info.reindex(co[f"{side}LocusId"]).reset_index(drop=True)
        sub.columns = [f"{side}_{c}" for c in sub.columns]
        co = pd.concat([co, sub], axis=1)
    co = co.sort_values(["leftLocusId", "rightLocusId", "colocalisationMethod"]).reset_index(drop=True)
    co.to_csv(RES / "ot_coloc.tsv", sep="\t", index=False)

    print(cs[cs.id.isin(s_a) & cs.studyType.isin(["pqtl"])][["gene", "projectId", "leadVariantId", "top_log10p",
                                                                "pip_rs1885372", "pip_rs10738948"]].to_string())


if __name__ == "__main__":
    main()
