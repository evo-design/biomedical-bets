#!/usr/bin/env python3
"""How many genes does a mouse-to-human mapping through legacy Compara 116 silently drop? The test list is every
mouse gene with a single-gene mutant genotype (any allele type: targeted, endonuclease-mediated, gene-trap,
chemically induced, spontaneous, or insertional) annotated in MGI to a Mammalian Phenotype term whose name contains
"lethality". Genes mappable by the strict one-to-one rule are dropped if their human partner is a gap gene, or, with
a one-to-one filter, if BioMart 116 lists no one-to-one ortholog between the two. Dropped genes are flagged if GenCC
lists a definitive, strong, or moderate disease link or OncoKB lists them as cancer genes.

Writes results/reach.tsv and results/reach_dropped.tsv.
"""
import collections
import pandas as pd
from common import DATA, RES

tab = pd.read_csv(RES / "gene_table.tsv", sep="\t", dtype=str)
base = tab[tab.group.isin(["gap", "pool", "base_other"])]
mgi2h = dict(zip(base.mgi_id, base.ensg)); mgi_gap = set(base.mgi_id[base.group == "gap"])
h2sym = dict(zip(base.ensg, base.symbol)); mgi2mens = dict(zip(base.mgi_id, base.mouse_ensg))
bm = pd.read_csv(DATA / "biomart/bm_human_mouse_ens116.tsv", sep="\t", dtype=str)
bm.columns = ["hg", "hsym", "mg", "msym", "otype", "pid"]
bm = bm.dropna(subset=["mg"])
m_o2o = collections.defaultdict(set)
for h, m, t in zip(bm.hg, bm.mg, bm.otype):
    if t == "ortholog_one2one":
        m_o2o[m].add(h)
voc = pd.read_csv(DATA / "mgi/VOC_MammalianPhenotype.rpt.gz", sep="\t", header=None, dtype=str)
leth_terms = set(voc[0][voc[1].str.contains("lethality", case=False, na=False)])
gp = pd.read_csv(DATA / "mgi/MGI_GenePheno.rpt.gz", sep="\t", header=None, dtype=str)
gp = gp[gp[4].isin(leth_terms) & ~gp[6].str.contains(",|\\|", na=True)]
leth = set(gp[6])
gencc = pd.read_csv(DATA / "gencc/gencc_submissions.tsv", sep="\t", dtype=str, usecols=["gene_symbol", "classification_title"])
gencc_dsm = set(gencc.gene_symbol[gencc.classification_title.isin(["Definitive", "Strong", "Moderate"])])
onco = set(pd.read_csv(DATA / "oncokb/cancerGeneList.tsv", sep="\t", dtype=str)["Hugo Symbol"])

mappable = {m for m in leth if m in mgi2h}
dropped = {m for m in mappable if m in mgi_gap}
dropped_o2o = {m for m in mappable if mgi2h[m] not in m_o2o.get(mgi2mens.get(m), set())}
named = sorted(h2sym[mgi2h[m]] for m in dropped if h2sym[mgi2h[m]] in gencc_dsm or h2sym[mgi2h[m]] in onco)
out = dict(n_lethality_terms=len(leth_terms), n_list=len(leth), n_mappable=len(mappable), n_dropped=len(dropped),
           n_dropped_one2one_filter=len(dropped_o2o), n_dropped_disease_or_cancer=len(named))
pd.DataFrame([out]).to_csv(RES / "reach.tsv", sep="\t", index=False)
pd.DataFrame({"symbol": sorted(h2sym[mgi2h[m]] for m in dropped)}).assign(
    gencc_dsm=lambda x: x.symbol.isin(gencc_dsm), oncokb=lambda x: x.symbol.isin(onco)).to_csv(RES / "reach_dropped.tsv", sep="\t", index=False)
print(out); print("named:", named)
