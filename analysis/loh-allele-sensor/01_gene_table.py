"""Per-mouse-gene annotation: human expression (H1) and allelic balance (H2) filters, one-to-one orthology, flags,
mRNA half-lives and burst kinetics. Writes WORK/gene_table.tsv.gz and results/gene_filters.json.
"""
import glob
import json
import os
import zipfile

import numpy as np
import pandas as pd
import pyreadr

from common import DL, RES, WORK, H1_TPM, H1_NTIS, H2_AFC

WORK.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)
info = {}

ann = pd.read_csv(DL / "lncRNAs_bursting/GRCm38.p6.csv", usecols=["GeneStableID", "GeneName", "GeneType", "Chromosome"])
g = ann.drop_duplicates("GeneStableID").set_index("GeneStableID").sort_index()
info["mouse_genes_annotated"] = len(g)

# imprinted genes used as positive controls (well-established mouse imprinted genes; expressed allele in brackets)
IMPRINT_MAT = ["H19", "Meg3", "Cdkn1c", "Grb10", "Igf2r"]
IMPRINT_PAT = ["Igf2", "Peg3", "Mest", "Snrpn", "Plagl1", "Dlk1", "Peg10", "Sgce", "Nnat", "Ndn"]
g["imprinted"] = np.where(g.GeneName.isin(IMPRINT_MAT), "maternal", np.where(g.GeneName.isin(IMPRINT_PAT), "paternal", ""))
g["autosomal"] = g.Chromosome.astype(str).isin([str(i) for i in range(1, 20)])
g["rp_gene"] = g.GeneName.str.match(r"^(Rpl\d|Rps\d|Rplp\d|Rpsa$)", na=False) & (g.GeneType == "protein_coding")

# MGI one-to-one mouse-human orthologs
mgi = pd.read_csv(DL / "mgi/HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
mgi = mgi.rename(columns={"DB Class Key": "cls", "Common Organism Name": "org", "HGNC ID": "hgnc_id"})
mm = mgi[mgi.org.str.startswith("mouse")]
hs = mgi[mgi.org == "human"]
nm_ = mm.groupby("cls").size()
nh_ = hs.groupby("cls").size()
one = set(nm_[nm_ == 1].index) & set(nh_[nh_ == 1].index)
o2o = mm[mm.cls.isin(one)][["cls", "Symbol"]].rename(columns={"Symbol": "mouse_symbol"}).merge(
    hs[hs.cls.isin(one)][["cls", "Symbol", "hgnc_id"]].rename(columns={"Symbol": "human_symbol"}), on="cls")
hgnc = pd.read_csv(DL / "hgnc/hgnc_complete_set.txt.gz", sep="\t", usecols=["hgnc_id", "ensembl_gene_id", "location"],
                   dtype=str)
o2o = o2o.merge(hgnc, on="hgnc_id", how="left")
o2o = o2o[~o2o.mouse_symbol.duplicated(keep=False)]
info["mgi_one_to_one_pairs"] = len(o2o)
g = g.reset_index().merge(o2o[["mouse_symbol", "human_symbol", "ensembl_gene_id", "location"]], left_on="GeneName",
                          right_on="mouse_symbol", how="left").set_index("GeneStableID")

# H1: GTEx v8 tissue TPM as redistributed by the Human Protein Atlas (release 26)
with zipfile.ZipFile(DL / "hpa_v26/rna_tissue_gtex.tsv.zip") as z:
    name = [n for n in z.namelist() if n.endswith(".tsv")][0]
    hpa = pd.read_csv(z.open(name), sep="\t")
info["hpa_gtex_tissues"] = int(hpa.Tissue.nunique())
hpa_g = hpa.groupby("Gene").agg(n_tis_ge50=("TPM", lambda x: int((x >= H1_TPM).sum())),
                                tpm_10th=("TPM", lambda x: float(np.sort(x.values)[::-1][9]) if len(x) >= 10 else np.nan))
info["human_genes_H1"] = int((hpa_g.n_tis_ge50 >= H1_NTIS).sum())

# H2: GTEx v8 eGenes, allelic fold change of the lead eQTL
rows = []
for f in sorted(glob.glob(str(DL / "gtex_v8_egenes/*.v8.egenes.txt.gz"))):
    e = pd.read_csv(f, sep="\t", usecols=["gene_id", "qval", "log2_aFC"])
    e["tissue"] = os.path.basename(f).split(".v8.")[0]
    rows.append(e)
eg = pd.concat(rows)
eg["ensg"] = eg.gene_id.str.split(".").str[0]
info["gtex_eqtl_tissues"] = int(eg.tissue.nunique())
sig = eg[eg.qval <= 0.05]
h2 = sig.groupby("ensg").agg(n_egene_tis=("tissue", "size"),
                             max_abs_log2afc=("log2_aFC", lambda x: float(np.nanmax(np.abs(x))) if x.notna().any() else np.nan))
hpa_g = hpa_g.join(h2, how="left")
hpa_g["H1"] = hpa_g.n_tis_ge50 >= H1_NTIS
hpa_g["H2"] = hpa_g.max_abs_log2afc.isna() | (hpa_g.max_abs_log2afc <= np.log2(H2_AFC))
info["human_genes_H1_and_H2"] = int((hpa_g.H1 & hpa_g.H2).sum())
g = g.merge(hpa_g[["n_tis_ge50", "tpm_10th", "n_egene_tis", "max_abs_log2afc"]], left_on="ensembl_gene_id",
            right_index=True, how="left")
g["H1"] = g.n_tis_ge50.fillna(0) >= H1_NTIS
g["H2"] = g.ensembl_gene_id.notna() & (g.max_abs_log2afc.isna() | (g.max_abs_log2afc <= np.log2(H2_AFC)))

# mRNA half-lives: actinomycin D time course in the same fibroblasts (D1, D2, D4), SLAM-seq in mESCs (D3)
act = pyreadr.read_r(str(DL / "lncRNAs_bursting/ActD_fibroblasts_decayRates.rds"))[None]
info["actd_cell_lines"] = sorted(act.cellLine.astype(str).unique().tolist())
g["halflife_fib_h"] = act.groupby("GeneStableID").HalfLife_h.median().reindex(g.index).values
slam = pd.read_csv(DL / "txburst/slam_seq.csv", sep=";")
g["halflife_mesc_h"] = g.GeneName.map(slam.groupby("Name")["Half-life (h)"].median())

# burst kinetics (maximum likelihood, F1 fibroblasts), in units of the mRNA decay rate
for allele in ("c57", "cast"):
    k = pd.read_csv(DL / f"aRME_and_bursting/umiSplit_{allele}.qc.maxl.ci.wfilt1.csv", header=None, index_col=0)
    g[f"kappa_{allele}"] = (k.iloc[:, 0] + k.iloc[:, 1]).reindex(g.index).values

g = g.drop(columns=["mouse_symbol"])
g.index.name = "GeneStableID"
g.to_csv(WORK / "gene_table.tsv.gz", sep="\t", compression="gzip")
pre = g[g.H1 & g.H2 & g.autosomal & (g.imprinted == "") & g.ensembl_gene_id.notna()]
info["mouse_genes_prefilter"] = len(pre)
info["mouse_genes_H1"] = int(g.H1.sum())
info["mouse_genes_H1_H2"] = int((g.H1 & g.H2).sum())
json.dump(info, open(RES / "gene_filters.json", "w"), indent=1, sort_keys=True)
print(json.dumps(info, indent=1, sort_keys=True))
