"""Shared settings for the mouse-heart-itgb6 analysis: paths, dataset lists, ortholog maps and the ratio-of-ratios."""
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "mouse-heart-itgb6"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
TAB = RES / "tables"
RES.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)

ITGB6 = "ENSG00000115221"
GENES = {"ITGB6": "ENSG00000115221", "MYH7": "ENSG00000092054", "MYH6": "ENSG00000197616", "ITGAV": "ENSG00000138448",
         "ITGB8": "ENSG00000105855", "ITGB1": "ENSG00000150093", "ITGB5": "ENSG00000082781", "DES": "ENSG00000175084",
         "ACTA1": "ENSG00000143632", "TNNT2": "ENSG00000118194"}

# Bgee 16.0 experiments with postnatal heart and skeletal muscle libraries (species, experiment)
BGEE_EXPS = [("Mus_musculus", e) for e in ["ERP104395", "GSE41338", "GSE41637", "SRP020526", "SRP410543", "SRP266207"]]
BGEE_EXPS += [("Rattus_norvegicus", e) for e in ["ERP104395", "GSE41637", "SRP410543"]]
BGEE_EXPS += [("Macaca_mulatta", e) for e in ["GSE41637", "SRP266207", "SRP006913"]]
BGEE_EXPS += [("Macaca_fascicularis", e) for e in ["SRP051959", "SRP410543"]]
BGEE_EXPS += [("Homo_sapiens", "GSE30611")]
COMPARA_NAME = {"Mus_musculus": "mus_musculus", "Rattus_norvegicus": "rattus_norvegicus",
                "Macaca_mulatta": "macaca_mulatta", "Macaca_fascicularis": "macaca_fascicularis"}
SPECIES_LABEL = {"Homo_sapiens": "Human", "Mus_musculus": "Mouse", "Rattus_norvegicus": "Rat",
                 "Macaca_mulatta": "Rhesus macaque", "Macaca_fascicularis": "Cynomolgus macaque"}

# Human references for the heart-to-skeletal-muscle ratio (all built from GTEx v8 except HPA_own)
HUMAN_REFS = {"Bgee_GTEx": "GTEx v8, Bgee processing", "GTEx_recount3": "GTEx v8, recount3 counts",
              "HPA_GTEx_nTPM": "GTEx v8, HPA nTPM", "HPA_own_nTPM": "HPA tissue RNA-seq"}


def log(*a):
    print(*a, flush=True)


def bgee_libraries(sp):
    """Bgee library annotation table for a species, read from the experiments/libraries archive."""
    with tarfile.open(IN / "bgee" / f"{sp}_RNA-Seq_experiments_libraries.tar.gz") as t:
        return pd.read_csv(t.extractfile(f"{sp}_RNA-Seq_libraries.tsv"), sep="\t", low_memory=False)


def orthologs():
    """One-to-one human orthologs (Ensembl 116): {compara species name: Series indexed by animal gene -> human gene}."""
    orth = {}
    want = [v for v in COMPARA_NAME.values() if v != "mus_musculus"]
    cols = ["gene_stable_id", "species", "homology_type", "homology_gene_stable_id", "homology_species"]
    for ch in pd.read_csv(IN / "ensembl" / "Compara.116.protein_default.homologies.tsv.gz", sep="\t", usecols=cols,
                          chunksize=2_000_000):
        ch = ch[(ch.species == "homo_sapiens") & (ch.homology_type == "ortholog_one2one") & ch.homology_species.isin(want)]
        for sp, d in ch.groupby("homology_species"):
            orth.setdefault(sp, []).append(d[["gene_stable_id", "homology_gene_stable_id"]])
    # mouse is not in the human Compara dump of release 116; the BioMart human-mouse table (same release) is used
    hm = pd.read_csv(IN / "ensembl" / "human_mouse_orthologs_ens116.tsv", sep="\t")
    hm = hm[hm["Mouse homology type"] == "ortholog_one2one"][["Gene stable ID", "Mouse gene stable ID"]].dropna()
    orth["mus_musculus"] = [hm.rename(columns={"Gene stable ID": "gene_stable_id",
                                               "Mouse gene stable ID": "homology_gene_stable_id"})]
    out = {}
    for sp in COMPARA_NAME.values():
        if sp not in orth:
            raise SystemExit(f"no one-to-one orthologs for {sp}")
        s = pd.concat(orth[sp]).drop_duplicates().set_index("homology_gene_stable_id")["gene_stable_id"]
        if (s == ITGB6).sum() != 1:
            raise SystemExit(f"ITGB6 one-to-one ortholog missing or ambiguous for {sp}")
        out[sp] = s
        log(sp, "one-to-one orthologs:", len(s))
    return out


def mouse_symbol_map():
    """Mouse gene symbol -> human Ensembl gene (one-to-one), for count tables keyed by symbol."""
    hm = pd.read_csv(IN / "ensembl" / "human_mouse_orthologs_ens116.tsv", sep="\t")
    hm = hm[hm["Mouse homology type"] == "ortholog_one2one"]
    return hm.drop_duplicates("Mouse gene name").set_index("Mouse gene name")["Gene stable ID"]


def read_table(key):
    t = pd.read_csv(TAB / f"{key}.tsv", sep="\t", index_col=0)
    t.index = t.index.astype(object)
    return t


def ratio_of_ratios(x, ref, thr=1.0, pc=0.1):
    """log2[(heart/skm in x) / (heart/skm in ref)] per gene, for genes with >= thr in heart or skm on both sides."""
    j = x[["heart", "skm"]].join(ref[["heart", "skm"]], lsuffix="_x", rsuffix="_h", how="inner")
    ok = ((j.heart_x >= thr) | (j.skm_x >= thr)) & ((j.heart_h >= thr) | (j.skm_h >= thr))
    j = j[ok]
    return np.log2((j.heart_x + pc) / (j.skm_x + pc)) - np.log2((j.heart_h + pc) / (j.skm_h + pc))
