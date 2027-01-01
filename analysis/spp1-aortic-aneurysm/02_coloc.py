"""Step 2: allele-aligned eQTL effects at rs1471401 and single-variant colocalization (approximate Bayes factors,
Wakefield) between each SPP1, MEPE, IBSP, and DMP1 expression trait in the eQTL Catalogue window and FinnGen R12
abdominal aortic aneurysm (I9_ABAORTANEUR).

Coloc priors are the coloc defaults (p1 = p2 = 1e-4, p12 = 1e-5); prior effect SD 0.15 for the QTL (normalized
expression) and 0.2 for the case-control log odds ratio. Variants are matched on GRCh38 chr:pos:ref:alt, with swapped
alleles matched and the GWAS beta flipped. A trait with fewer than 50 shared variants is skipped with a warning.
Direction at the variant with the highest shared posterior: sign(QTL beta x GWAS beta); -1 means the allele that
raises expression lowers aneurysm risk.

Outputs (results/): eqtl_rs1471401.tsv, coloc_finngen_aaa.tsv, regional_tibial_artery.tsv.gz (FinnGen and the GTEx
tibial artery SPP1 gene-level eQTL on shared variants, both betas for the eQTL Catalogue ALT allele), genes_window.tsv
(Ensembl GRCh38 spans of the genes drawn in the regional panel)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import DL, GENES, KEY38, SPP1, write_tsv  # noqa: E402

W_QTL, W_GWAS = 0.15, 0.2


def labf(beta, se, w):
    v = se ** 2
    r = w ** 2 / (w ** 2 + v)
    return 0.5 * (np.log(1 - r) + r * (beta / se) ** 2)


def logsum(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def logdiff(a, b):
    m = max(a, b)
    return m + np.log(np.exp(a - m) - np.exp(b - m))


def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    ls1, ls2, ls12 = logsum(l1), logsum(l2), logsum(l1 + l2)
    lh = np.array([0.0, np.log(p1) + ls1, np.log(p2) + ls2,
                   np.log(p1) + np.log(p2) + logdiff(ls1 + ls2, ls12), np.log(p12) + ls12])
    return np.exp(lh - logsum(lh)), np.exp((l1 + l2) - ls12)


g = pd.read_csv(DL / "finngen" / "I9_ABAORTANEUR_spp1_region.tsv.gz", sep="\t").rename(columns={"#chrom": "chrom"})
g["key"] = g.chrom.astype(str) + ":" + g.pos.astype(str) + ":" + g.ref + ":" + g.alt
g["key_sw"] = g.chrom.astype(str) + ":" + g.pos.astype(str) + ":" + g.alt + ":" + g.ref
if not (g.key == KEY38).any():
    raise SystemExit(f"{KEY38} missing from the FinnGen window")
print("FinnGen variants", len(g), flush=True)

q = pd.read_csv(DL / "eqtlcat" / "eqtlcat_r8_spp1_region.tsv.gz", sep="\t", low_memory=False)
q = q[q.gene_id.isin(GENES)].dropna(subset=["beta", "se"])
q = q[q.se > 0].copy()
q["key"] = q.chromosome.astype(str) + ":" + q.position.astype(str) + ":" + q.ref + ":" + q.alt
print("QTL rows", len(q), "datasets", q.dataset_id.nunique(), "traits", q.molecular_trait_id.nunique(), flush=True)

rows, leads = [], []
for (dsid, trait), s in q.groupby(["dataset_id", "molecular_trait_id"]):
    s = s.drop_duplicates("key")
    m0 = s.iloc[0]
    meta = dict(dataset_id=dsid, study=m0.study_label, group=m0.sample_group, tissue=m0.tissue_label,
                quant=m0.quant_method, n=m0.sample_size, trait=trait, gene=GENES[m0.gene_id])
    h = s[s.key == KEY38]
    if len(h):
        leads.append({**meta, "beta_G": h.beta.iloc[0], "se": h.se.iloc[0], "p": h.pvalue.iloc[0]})
    mm = s.merge(g[["key", "beta", "sebeta", "pval", "rsids"]], on="key", suffixes=("_q", "_g"))
    sw = s.merge(g[["key_sw", "beta", "sebeta", "pval", "rsids"]], left_on="key", right_on="key_sw",
                 suffixes=("_q", "_g"))
    if len(sw):
        sw["beta_g"] = -sw["beta_g"]
        mm = pd.concat([mm, sw.drop(columns=["key_sw"])], ignore_index=True)
    if len(mm) < 50:
        print(f"WARNING: {len(mm)} shared variants for {dsid} {trait}; skipped", flush=True)
        continue
    pp, snp = coloc(labf(mm.beta_q.values, mm.se.values, W_QTL), labf(mm.beta_g.values, mm.sebeta.values, W_GWAS))
    top = int(np.argmax(snp))
    if m0.study_label == "GTEx_v10" and m0.sample_group == "artery_tibial" and trait == SPP1:
        reg = mm.rename(columns={"beta_q": "beta_eqtl", "se": "se_eqtl", "pvalue": "p_eqtl", "beta_g": "beta_aaa",
                                 "sebeta": "se_aaa", "pval": "p_aaa"})
        reg = reg[["position", "key", "rsids", "beta_eqtl", "se_eqtl", "p_eqtl", "beta_aaa", "se_aaa", "p_aaa"]]
        regional = reg.sort_values("position")
    rows.append({**meta, "nsnp": len(mm), "PP3": pp[3], "PP4": pp[4], "top_snp": mm.rsids.iloc[top],
                 "top_snp_pp": snp[top], "direction": int(np.sign(mm.beta_q.iloc[top] * mm.beta_g.iloc[top]))})

C = pd.DataFrame(rows).sort_values("PP4", ascending=False)
L = pd.DataFrame(leads).sort_values("p")
write_tsv(L, "eqtl_rs1471401.tsv")
write_tsv(C, "coloc_finngen_aaa.tsv")
write_tsv(regional, "regional_tibial_artery.tsv.gz")
genes = []
for sym in ["DMP1", "IBSP", "MEPE", "SPP1", "PKD2"]:
    j = json.load(open(DL / "ensembl" / f"gene_{sym}.json"))
    genes.append(dict(symbol=sym, chrom=j["seq_region_name"], start=j["start"], end=j["end"], strand=j["strand"]))
write_tsv(pd.DataFrame(genes), "genes_window.tsv")
