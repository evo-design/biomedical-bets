"""Fine-mapped SOD3 signals at the CPZ locus and the molecular QTLs and traits that share them (Open Targets 26.12).

1. UKB-PPP (European) plasma SOD3 credible sets whose lead variant lies in chr4:8,400,000-8,700,000.
2. Every Open Targets credible set on chromosome 4 near the locus, with its variants and posterior probabilities.
3. For each SOD3 signal, the molecular-QTL credible sets (eQTL, pQTL, sQTL, tuQTL, and single-cell versions) that
   share at least one variant with it, by gene: the summed SOD3 posterior probability of the shared variants and the
   colocalization posterior CLPP = sum over shared variants of PIP(SOD3) x PIP(QTL).
4. Colocalization rows of the Open Targets release that involve a SOD3 signal (GWAS traits).

Outputs: results/sod3_signals.tsv, results/sod3_signal_variants.tsv, results/qtl_overlap.tsv,
results/qtl_overlap_by_gene.tsv, results/sod3_coloc.tsv.
Memory: about 10 GB (the variant table of all chromosome-4 credible sets near the locus); run through SLURM.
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
from common import CHROM, END, OT, START, write_tsv  # noqa: E402

SOD3_GENE = "ENSG00000109610"


def to_pd(tbl):
    """Arrow table to pandas, decoding dictionary columns (unsigned dictionary indices do not convert directly)."""
    cols = [c.cast(c.type.value_type) if pa.types.is_dictionary(c.type) else c for c in tbl.columns]
    return pa.table(cols, names=tbl.column_names).to_pandas()

PAD = 1_000_000

study = pq.read_table(sorted(glob.glob(str(OT / "study" / "*.parquet"))),
                      columns=["studyId", "projectId", "studyType", "traitFromSource", "geneId", "biosampleId",
                               "nSamples", "publicationFirstAuthor"])
study = to_pd(study)
target = pq.read_table(str(OT / "target" / "00000000.parquet"), columns=["id", "approvedSymbol"])
target = to_pd(target)
sym = dict(zip(target.id, target.approvedSymbol))
study["gene"] = study.geneId.map(sym)

cs = pq.read_table(str(OT / "credible_set" / "00000000.parquet"),
                   columns=["id", "chromosome", "locusStart", "locusEnd", "studyId", "studyType", "leadVariantId",
                            "fineMappingMethod", "confidence"],
                   filters=[("chromosome", "=", CHROM)])
cs = to_pd(cs)
cs["chromosome"] = cs.chromosome.astype(str)
cs["studyType"] = cs.studyType.astype(str)
cs["fineMappingMethod"] = cs.fineMappingMethod.astype(str)
cs["lead_pos"] = cs.leadVariantId.str.split("_").str[1].astype(int)
near = cs[((cs.locusStart <= END + PAD) & (cs.locusEnd >= START - PAD)) |
          cs.lead_pos.between(START - PAD, END + PAD)].copy()
near = near.merge(study, on="studyId", how="left", suffixes=("", "_study"))
print(f"chromosome-4 credible sets near the locus: {len(near)}")

sod3_studies = set(study[(study.geneId == SOD3_GENE) & (study.projectId == "UKB_PPP_EUR")].studyId)
sig = near[near.studyId.isin(sod3_studies) & near.lead_pos.between(START, END)].sort_values("lead_pos").copy()
if len(sig) != 3:
    raise RuntimeError(f"expected 3 UKB-PPP SOD3 credible sets at the locus, found {len(sig)}")
# S1: the set led by rs3796735 (8,597,705); S2: the set upstream of CPZ (lead near 8.48 Mb); S3: the remaining set
if list(sig.lead_pos)[1] != 8597705:
    raise RuntimeError(f"unexpected SOD3 lead positions {list(sig.lead_pos)}")
sig["signal"] = ["S2", "S1", "S3"]

ids = set(near.id)
dset = ds.dataset(sorted(glob.glob(str(OT / "credible_set_variant" / "*.parquet"))), format="parquet")
V = dset.to_table(columns=["credibleSetId", "variantId", "posteriorProbability", "reportedBeta",
                           "reportedStandardError", "pValueMantissa", "pValueExponent", "effectAlleleFrequency",
                           "sampleSize"],
                  filter=pc.field("credibleSetId").isin(list(ids)))
V = to_pd(V)
print(f"variants of nearby credible sets: {len(V)}")
V = V.merge(near[["id", "studyId", "studyType", "projectId", "gene", "traitFromSource", "biosampleId",
                  "leadVariantId", "fineMappingMethod"]].rename(columns={"id": "credibleSetId"}), on="credibleSetId")

sv = V[V.credibleSetId.isin(set(sig.id))].merge(sig[["id", "signal"]].rename(columns={"id": "credibleSetId"}))
sv["pos"] = sv.variantId.str.split("_").str[1].astype(int)
sv["p"] = sv.pValueMantissa.astype(float) * 10.0 ** sv.pValueExponent.astype(float)
sv = sv.sort_values(["signal", "posteriorProbability", "variantId"], ascending=[True, False, True])
write_tsv(sv[["signal", "variantId", "pos", "posteriorProbability", "reportedBeta", "reportedStandardError", "p",
              "effectAlleleFrequency", "sampleSize"]], "sod3_signal_variants.tsv")
summ = sv.groupby("signal").agg(lead=("variantId", "first"), n_variants=("variantId", "size"),
                                lead_pip=("posteriorProbability", "first"), min_p=("p", "min"),
                                lead_eaf=("effectAlleleFrequency", "first"), n=("sampleSize", "max")).reset_index()
summ = summ.merge(sig[["signal", "id", "leadVariantId", "fineMappingMethod", "nSamples"]], on="signal")
write_tsv(summ, "sod3_signals.tsv")
print(summ.to_string())

qtl_types = {"eqtl", "pqtl", "sqtl", "tuqtl", "sceqtl", "scpqtl", "scsqtl", "sctuqtl"}
Q = V[V.studyType.isin(qtl_types) & ~V.credibleSetId.isin(set(sig.id))]
rows = []
for s, g in sv.groupby("signal"):
    pip = dict(zip(g.variantId, g.posteriorProbability))
    hit = Q[Q.variantId.isin(pip)]
    for cid, h in hit.groupby("credibleSetId"):
        r = h.iloc[0]
        rows.append({"signal": s, "credibleSetId": cid, "studyType": r.studyType, "projectId": r.projectId,
                     "gene": r.gene if isinstance(r.gene, str) else "", "trait": r.traitFromSource,
                     "biosample": r.biosampleId, "qtl_lead": r.leadVariantId, "n_shared": len(h),
                     "sod3_pip_shared": float(sum(pip[v] for v in h.variantId)),
                     "clpp": float(sum(pip[v] * q for v, q in zip(h.variantId, h.posteriorProbability)))})
O = pd.DataFrame(rows).sort_values(["signal", "gene", "studyType", "clpp", "credibleSetId"],
                                   ascending=[True, True, True, False, True])
write_tsv(O, "qtl_overlap.tsv")
G = O.assign(gene=O.gene.replace("", "unnamed")).groupby(["signal", "gene"]).agg(
    n_sets=("credibleSetId", "size"), types=("studyType", lambda x: ";".join(sorted(set(x)))),
    max_clpp=("clpp", "max"), max_sod3_pip_shared=("sod3_pip_shared", "max")).reset_index()
G = G.sort_values(["signal", "n_sets", "gene"], ascending=[True, False, True])
write_tsv(G, "qtl_overlap_by_gene.tsv")
print(G.to_string())

cds = ds.dataset(sorted(glob.glob(str(OT / "colocalisation" / "*.parquet"))), format="parquet")
C = to_pd(cds.to_table(filter=(pc.field("chromosome") == CHROM)))
sid = set(sig.id)
C = C[C.leftLocusId.isin(sid) | C.rightLocusId.isin(sid)].copy()
lab = near.set_index("id")[["studyType", "projectId", "gene", "traitFromSource", "leadVariantId", "studyId"]]
C["sod3_side"] = np.where(C.leftLocusId.isin(sid), "left", "right")
C["sod3_id"] = np.where(C.sod3_side == "left", C.leftLocusId, C.rightLocusId)
C["other_id"] = np.where(C.sod3_side == "left", C.rightLocusId, C.leftLocusId)
C = C.join(lab.add_prefix("other_"), on="other_id").merge(
    sig[["id", "signal"]].rename(columns={"id": "sod3_id"}), on="sod3_id")
C = C.sort_values(["signal", "other_studyType", "h4", "other_id"], ascending=[True, True, False, True])
write_tsv(C[["signal", "colocalisationMethod", "h3", "h4", "clpp", "betaRatioSignAverage",
             "numberColocalisingVariants", "sod3_side", "other_studyType", "other_projectId", "other_gene",
             "other_traitFromSource", "other_studyId", "other_leadVariantId"]], "sod3_coloc.tsv")
print(f"colocalisation rows involving SOD3 signals: {len(C)}")
