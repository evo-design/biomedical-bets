"""GTEx v8 heart and skeletal muscle through recount3: per-sample TPM from gene coverage sums and GENCODE v26 union-exon
lengths, then per-gene median TPM per tissue (zeros included).

Outputs
  results/tables/GTEx_recount3.tsv      gene, heart (left ventricle median TPM), skm (skeletal muscle), aa (atrial appendage)
  results/gtex_recount3_itgb6.tsv       ITGB6 summary: sample counts, medians, random-pair and donor-matched comparisons
"""
import gzip

import numpy as np
import pandas as pd

from common import IN, ITGB6, RES, TAB, log

R3 = IN / "recount3"
TISSUES = {"Heart - Left Ventricle": "heart", "Muscle - Skeletal": "skm", "Heart - Atrial Appendage": "aa"}

# union-exon length per gene (column 6 of the gene lines of the recount3 G026 annotation)
glen = {}
with gzip.open(R3 / "human.gene_sums.G026.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] == "gene":
            glen[p[8].split('gene_id "', 1)[1].split('"', 1)[0]] = int(p[5])
glen = pd.Series(glen)
log("GENCODE v26 genes with length:", len(glen))

meta, tpm = [], []
for proj in ["HEART", "MUSCLE"]:
    md = pd.read_csv(R3 / f"gtex.gtex.{proj}.MD.gz", sep="\t", usecols=["external_id", "SUBJID", "SMTSD", "SMAFRZE"],
                     low_memory=False)
    md = md[(md.SMAFRZE == "RNASEQ") & md.SMTSD.isin(TISSUES)]
    with gzip.open(R3 / f"gtex.gene_sums.{proj}.G026.gz", "rt") as f:
        skip = 0
        for line in f:
            if not line.startswith("##"):
                break
            skip += 1
    g = pd.read_csv(R3 / f"gtex.gene_sums.{proj}.G026.gz", sep="\t", skiprows=skip, index_col=0)
    missing = set(md.external_id) - set(g.columns)
    if missing:
        raise SystemExit(f"{proj}: {len(missing)} samples of the metadata are absent from the gene sums")
    nolen = set(g.index) - set(glen.index)
    if nolen:
        raise SystemExit(f"{proj}: {len(nolen)} genes without a length, e.g. {sorted(nolen)[:3]}")
    rpk = g.div(glen.reindex(g.index).values, axis=0)
    t = rpk / rpk.sum(axis=0) * 1e6                      # TPM over all genes of the sample
    t = t[md.external_id.tolist()]
    t.index = t.index.str.split(".").str[0]
    t = t.groupby(level=0).sum()                          # PAR_Y copies share the base identifier
    tpm.append(t)
    meta.append(md)
    log(proj, "genes", g.shape[0], "samples used", t.shape[1])
T = pd.concat(tpm, axis=1).fillna(0.0)
M = pd.concat(meta).set_index("external_id")
n = M.SMTSD.value_counts()
log("samples per tissue:", n.to_dict())

med = pd.DataFrame({lab: T[M.index[M.SMTSD == t]].median(axis=1) for t, lab in TISSUES.items()})
med.index.name = "gene"
med.sort_index().to_csv(TAB / "GTEx_recount3.tsv", sep="\t")

# ITGB6 per sample: random heart/muscle pairs and donor-matched pairs
it = pd.DataFrame({"tpm": T.loc[ITGB6], "SMTSD": M.SMTSD.reindex(T.columns), "SUBJID": M.SUBJID.reindex(T.columns)})
lv = it.tpm[it.SMTSD == "Heart - Left Ventricle"].values
sk = it.tpm[it.SMTSD == "Muscle - Skeletal"].values
rng = np.random.default_rng(0)
p_lv_lt = float(np.mean(rng.choice(lv, 200000) < rng.choice(sk, 200000)))
dm = it.pivot_table(index="SUBJID", columns="SMTSD", values="tpm", aggfunc="mean").dropna(
    subset=["Heart - Left Ventricle", "Muscle - Skeletal"])
dm_ratio = (dm["Heart - Left Ventricle"] + 0.01) / (dm["Muscle - Skeletal"] + 0.01)
out = pd.DataFrame([dict(n_lv=len(lv), n_aa=int(n["Heart - Atrial Appendage"]), n_skm=len(sk),
                         lv_median=float(np.median(lv)), aa_median=float(med.loc[ITGB6, "aa"]), skm_median=float(np.median(sk)),
                         ratio_lv_skm=float((np.median(lv) + 0.01) / (np.median(sk) + 0.01)),
                         p_lv_below_skm_random_pairs=p_lv_lt, n_donor_pairs=len(dm),
                         donor_matched_median_ratio=float(np.median(dm_ratio)))])
out.to_csv(RES / "gtex_recount3_itgb6.tsv", sep="\t", index=False)
log(out.T.to_string())
