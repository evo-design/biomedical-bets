"""Which gene at the locus the target signals share variants with, and which diseases colocalize (Open Targets 26.12).

1. UKB-PPP (European) credible sets of the 25 target proteins whose lead variant lies within 250 kb of the peak.
2. Molecular-QTL credible sets (eQTL, pQTL, sQTL, tuQTL, and single-cell versions) of genes within 1 Mb of the peak
   that share variants with them: CLPP = sum over shared variants of PIP(target) x PIP(QTL), best per target credible
   set and gene (clpp_by_set.tsv). For targets with several credible sets, one set is kept (clpp_best.tsv): the one
   that colocalizes best with the diseases, or else the one with the highest CLPP for any gene.
3. Open Targets colocalisation rows between those target credible sets and GWAS credible sets of Alzheimer's disease,
   Crohn's disease, or inflammatory bowel disease (traits matched by name).

Outputs: results/target_sets.tsv, results/clpp_by_set.tsv, results/clpp_best.tsv, results/disease_coloc.tsv
Memory: about 10 GB; run through SLURM.
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CHROM, MANE, OT, PEAK, TARGETS, WINDOW, write_tsv  # noqa: E402

PAD = 1_000_000
DISEASE = r"(?i)alzheimer|crohn|inflammatory bowel"


def to_pd(tbl):
    """Arrow table to pandas, decoding dictionary columns (unsigned dictionary indices do not convert directly)."""
    cols = [c.cast(c.type.value_type) if pa.types.is_dictionary(c.type) else c for c in tbl.columns]
    return pa.table(cols, names=tbl.column_names).to_pandas()


study = to_pd(pq.read_table(sorted(glob.glob(str(OT / "study" / "*.parquet"))),
                            columns=["studyId", "projectId", "studyType", "traitFromSource", "geneId", "biosampleId",
                                     "nSamples", "publicationFirstAuthor"]))
target = to_pd(pq.read_table(str(OT / "target" / "00000000.parquet"), columns=["id", "approvedSymbol"]))
sym = dict(zip(target.id, target.approvedSymbol))
study["gene"] = study.geneId.map(sym)

# genes within 1 Mb of the peak (MANE Select v1.5)
M = pd.read_csv(MANE, sep="\t", dtype=str)
M = M[(M["MANE_status"] == "MANE Select") & M["GRCh38_chr"].str.startswith(f"NC_0000{int(CHROM):02d}.")]
M["a"], M["b"] = M.chr_start.astype(int), M.chr_end.astype(int)
local = set(M[(M.b >= PEAK - PAD) & (M.a <= PEAK + PAD)].symbol)
print(f"genes within 1 Mb of the peak: {len(local)}")

cs = to_pd(pq.read_table(str(OT / "credible_set" / "00000000.parquet"),
                         columns=["id", "chromosome", "locusStart", "locusEnd", "studyId", "studyType",
                                  "leadVariantId", "fineMappingMethod"],
                         filters=[("chromosome", "=", CHROM)]))
for c in ("chromosome", "studyType", "fineMappingMethod"):
    cs[c] = cs[c].astype(str)
cs["lead_pos"] = cs.leadVariantId.str.split("_").str[1].astype(int)
near = cs[((cs.locusStart <= PEAK + PAD) & (cs.locusEnd >= PEAK - PAD)) | cs.lead_pos.between(PEAK - PAD, PEAK + PAD)]
near = near.merge(study, on="studyId", how="left", suffixes=("", "_study"))
print(f"credible sets near the peak: {len(near)}")

tsets = near[(near.projectId == "UKB_PPP_EUR") & near.gene.isin(TARGETS) &
             near.lead_pos.between(PEAK - WINDOW, PEAK + WINDOW)].copy()
write_tsv(tsets[["gene", "id", "studyId", "leadVariantId", "lead_pos", "fineMappingMethod"]].sort_values(["gene", "id"]),
          "target_sets.tsv")
print(f"UKB-PPP target credible sets in the window: {len(tsets)} for {tsets.gene.nunique()} targets")

qtl_types = {"eqtl", "pqtl", "sqtl", "tuqtl", "sceqtl", "scpqtl", "scsqtl", "sctuqtl"}
qsets = near[near.studyType.isin(qtl_types) & near.gene.isin(local)]
ids = set(tsets.id) | set(qsets.id)
dset = ds.dataset(sorted(glob.glob(str(OT / "credible_set_variant" / "*.parquet"))), format="parquet")
V = to_pd(dset.to_table(columns=["credibleSetId", "variantId", "posteriorProbability"],
                        filter=pc.field("credibleSetId").isin(list(ids))))
print(f"variants read: {len(V)}")
TV = V[V.credibleSetId.isin(set(tsets.id))].merge(tsets[["id", "gene"]].rename(columns={"id": "credibleSetId"}))
QV = V[V.credibleSetId.isin(set(qsets.id))].merge(
    qsets[["id", "gene", "studyType", "projectId", "biosampleId", "traitFromSource"]].rename(
        columns={"id": "credibleSetId", "gene": "qtl_gene"}))
m = TV.merge(QV, on="variantId", suffixes=("_t", "_q"))
m["prod"] = m.posteriorProbability_t * m.posteriorProbability_q
cl = m.groupby(["gene", "credibleSetId_t", "qtl_gene", "credibleSetId_q", "studyType", "projectId", "biosampleId",
                "traitFromSource"]).agg(clpp=("prod", "sum"), n_shared=("variantId", "size")).reset_index()
# best QTL credible set per gene, separately for each target credible set
byset = cl.sort_values(["gene", "credibleSetId_t", "qtl_gene", "clpp", "credibleSetId_q"],
                       ascending=[True, True, True, False, True]).drop_duplicates(["gene", "credibleSetId_t", "qtl_gene"])
byset = byset.rename(columns={"gene": "target"})
write_tsv(byset, "clpp_by_set.tsv")

cds = ds.dataset(sorted(glob.glob(str(OT / "colocalisation" / "*.parquet"))), format="parquet")
C = to_pd(cds.to_table(filter=(pc.field("chromosome") == CHROM)))
tid = set(tsets.id)
C = C[C.leftLocusId.isin(tid) | C.rightLocusId.isin(tid)].copy()
C["t_side"] = np.where(C.leftLocusId.isin(tid), "left", "right")
C["t_id"] = np.where(C.t_side == "left", C.leftLocusId, C.rightLocusId)
C["o_id"] = np.where(C.t_side == "left", C.rightLocusId, C.leftLocusId)
lab = near.set_index("id")[["studyType", "projectId", "traitFromSource", "studyId", "leadVariantId",
                            "publicationFirstAuthor"]]
C = C.join(lab.add_prefix("o_"), on="o_id").merge(tsets[["id", "gene"]].rename(columns={"id": "t_id"}), on="t_id")
D = C[(C.o_studyType == "gwas") & C.o_traitFromSource.fillna("").str.contains(DISEASE)].copy()
D = D.sort_values(["gene", "h4", "o_id"], ascending=[True, False, True])
write_tsv(D[["gene", "colocalisationMethod", "h3", "h4", "clpp", "betaRatioSignAverage", "numberColocalisingVariants",
             "o_traitFromSource", "o_studyId", "o_publicationFirstAuthor", "o_leadVariantId", "t_id", "o_id"]],
          "disease_coloc.tsv")
print(f"disease colocalisation rows: {len(D)}; targets with h4 >= 0.8: "
      f"{D[D.h4 >= 0.8].gene.nunique()}")

# one target credible set per target, so that every gene is compared on the same signal: the set that colocalizes
# best with the diseases (highest H4), or, for targets without such a set, the set with the highest CLPP for any gene
h4 = D.groupby("t_id").h4.max()
pick = {}
for tg, g in byset.groupby("target"):
    sets = g.credibleSetId_t.unique()
    withd = [s for s in sets if s in h4.index]
    if withd:
        pick[tg] = (max(withd, key=lambda s: (h4[s], s)), "disease H4")
    else:
        top = g.sort_values(["clpp", "credibleSetId_t"], ascending=[False, True]).iloc[0]
        pick[tg] = (top.credibleSetId_t, "highest CLPP")
best = byset[[pick[t][0] == s for t, s in zip(byset.target, byset.credibleSetId_t)]].copy()
best["set_choice"] = best.target.map(lambda t: pick[t][1])
write_tsv(best, "clpp_best.tsv")
piv = best.pivot_table(index="target", columns="qtl_gene", values="clpp", aggfunc="max")
print(piv.round(3).to_string())
