"""Shared paths, gene panels, and helpers for the sasp-myeloid-aging analysis."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "sasp-myeloid-aging"
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"          # intermediates that are not published
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

GTEX_TPM = DL / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
GTEX_SAMPLES = DL / "gtex" / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
GTEX_SUBJECTS = DL / "gtex" / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
GTEX_SELECTED = WORK / "gtex_selected_genes_tpm.parquet"
# Tabula Sapiens, all cells (CELLxGENE dataset 53d208b0-2cfd-4366-9866-c3c6114081bc, version aad23e04, 483,152 cells)
TS_H5AD = DL / "ts" / "tabula_sapiens_all_cells_aad23e04.h5ad"

# SenMayo senescence gene set (Saul et al. 2022, Nature Communications 13:4827, Supplementary Data 1): 125 published
# human symbols. MSigDB SAUL_SEN_MAYO (M45803) maps 124 of them and leaves CCL3L1 unmapped; it is kept here. PIGF and
# PGF are both kept as published.
SENMAYO = ["ACVR1B", "ANG", "ANGPT1", "ANGPTL4", "AREG", "AXL", "BEX3", "BMP2", "BMP6", "C3", "CCL1", "CCL13",
           "CCL16", "CCL2", "CCL20", "CCL24", "CCL26", "CCL3", "CCL3L1", "CCL4", "CCL5", "CCL7", "CCL8", "CD55", "CD9",
           "CSF1", "CSF2", "CSF2RB", "CST4", "CTNNB1", "CTSB", "CXCL1", "CXCL10", "CXCL12", "CXCL16", "CXCL2", "CXCL3",
           "CXCL8", "CXCR2", "DKK1", "EDN1", "EGF", "EGFR", "EREG", "ESM1", "ETS2", "FAS", "FGF1", "FGF2", "FGF7",
           "GDF15", "GEM", "GMFG", "HGF", "HMGB1", "ICAM1", "ICAM3", "IGF1", "IGFBP1", "IGFBP2", "IGFBP3", "IGFBP4",
           "IGFBP5", "IGFBP6", "IGFBP7", "IL10", "IL13", "IL15", "IL18", "IL1A", "IL1B", "IL2", "IL32", "IL6",
           "IL6ST", "IL7", "INHA", "IQGAP2", "ITGA2", "ITPKA", "JUN", "KITLG", "LCP1", "MIF", "MMP1", "MMP10",
           "MMP12", "MMP13", "MMP14", "MMP2", "MMP3", "MMP9", "NAP1L4", "NRG1", "PAPPA", "PECAM1", "PGF", "PIGF",
           "PLAT", "PLAU", "PLAUR", "PTBP1", "PTGER2", "PTGES", "RPS6KA5", "SCAMP4", "SELPLG", "SEMA3F", "SERPINB4",
           "SERPINE1", "SERPINE2", "SPP1", "SPX", "TIMP2", "TNF", "TNFRSF10C", "TNFRSF11B", "TNFRSF1A", "TNFRSF1B",
           "TUBGCP2", "VEGFA", "VEGFC", "VGF", "WNT16", "WNT2"]
# SenMayo symbols that carry another name in GTEx v8 (GENCODE v26): symbol -> (GTEx v8 symbol, Ensembl gene). CCL3L1
# is the current name of the gene that GENCODE v26 calls CCL3L3 (the same Ensembl gene; Tabula Sapiens uses CCL3L1).
GTEX_ALIASES = {"CCL3L1": ("CCL3L3", "ENSG00000276085")}
MYELOID = ["CD68", "CD163", "C1QA", "C1QB", "C1QC", "TYROBP", "AIF1", "CSF1R", "FCER1G", "ITGAM", "CD14", "ADGRE1"]
LYMPHOID = ["CD3D", "CD3E", "CD2", "NKG7", "GZMA", "CD79A", "MS4A1", "MZB1", "JCHAIN", "PTPRC"]
SINGLE = ["CDKN2A", "CDKN1A", "GLB1"]
MACROPHAGE_CONTROLS = ["LYZ", "MRC1", "MS4A7"]   # macrophage genes outside SenMayo (positive controls)
NEGATIVE_CONTROL = ["ALB"]
# The senescence score uses every SenMayo gene that is not in the myeloid or lymphoid score and is not CDKN2A or CDKN1A,
# so that the score and the covariates or comparison genes share no genes (no SenMayo gene is excluded by this rule).
SENESCENCE = [g for g in SENMAYO if g not in set(MYELOID) | set(LYMPHOID) | {"CDKN2A", "CDKN1A"}]
SENESCENCE_EXCLUDED = sorted(set(SENMAYO) - set(SENESCENCE))
NEEDED = sorted(set(SENESCENCE + MYELOID + LYMPHOID + SINGLE + MACROPHAGE_CONTROLS + NEGATIVE_CONTROL))

MIN_SAMPLES = 40       # GTEx tissues (detailed site) with at least this many samples and 3 age brackets
T_RISE = 1.5           # a metric "rises with age" in a tissue when its base age t exceeds this
PSEUDO = 0.1           # log2(TPM + 0.1); log2(TPM + 1) as a sensitivity analysis
PSEUDO_ALT = 1.0
TS_MIN_CELLS = 1500    # Tabula Sapiens tissues with at least this many cells
TS_NONSOLID = "blood|marrow|lymph|spleen|thymus"
TS_MAX_UNRESOLVED_IMMUNE = 0.5   # organs where more than half of immune cells carry only the label "leukocyte" are left out
# a senescence-score gene counts as myeloid-expressed when myeloid cells hold at least this share of its Tabula Sapiens
# transcripts (median over the summarized solid organs; step 02)
MYELOID_SHARE_MIN = 0.5
TS_GENE_SHARE = RESULTS / "ts_senmayo_gene_myeloid_share.tsv"


def dump(obj, name):
    with open(RESULTS / name, "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True)
        fh.write("\n")


def pct(x, nd=1):
    return round(100 * float(x), nd)


def r(x, nd=2):
    return round(float(x), nd)


def nanmed(x):
    x = np.asarray(x, float)
    if len(x) == 0:
        raise ValueError("median of an empty set")
    return float(np.median(x))
