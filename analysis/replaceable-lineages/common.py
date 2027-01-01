"""Shared paths, lineage definitions and helpers for the replaceable-lineages analysis.

The census asks, for each cancer arising in a lineage that could be destroyed and its function replaced, whether a
cell-surface gene is expressed in that lineage, absent from vital tissues, and present in most tumours of that cancer,
and weights the answer by the number of US cancer deaths (American Cancer Society, Cancer statistics 2026, Table 1).
"""
import hashlib
import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "replaceable-lineages"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
DL = DATA / SLUG / "dl"
INTER = DATA / SLUG / "intermediate"

ACS_XML = {2026: DL / "acs" / "cancer_statistics_2026_PMC12798275.xml",
           2025: DL / "acs" / "cancer_statistics_2025_PMC11745215.xml"}
HPA_SC = PUBLIC / "data" / "hpa" / "rna_single_cell_type.tsv.zip"
HPA_TISSUE = PUBLIC / "data" / "hpa" / "rna_tissue_consensus.tsv.zip"
HGNC = PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv"
SURFY = DL / "surfy" / "table_S3_surfaceome.xlsx"
EBPP = DL / "tcga" / "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv"
CDR = DL / "tcga" / "TCGA-CDR-SupplementalTableS1.xlsx"
ABSOLUTE = DL / "tcga" / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
TCGA_EXPR = INTER / "tcga_expr_subset.parquet"     # written by 03_tcga_extract.py
TCGA_SAMPLES = INTER / "tcga_samples.parquet"       # written by 03_tcga_extract.py


def md5(path, chunk=1 << 24):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def check_md5(path):
    """Raise unless the file's MD5 matches md5sums.txt (keyed by file name)."""
    want = {}
    for line in open(HERE / "md5sums.txt"):
        if line.strip() and not line.startswith("#"):
            s, name = line.split()
            want[name] = s
    got = md5(path)
    if want[Path(path).name] != got:
        raise ValueError(f"MD5 mismatch for {path}: {got} != {want[Path(path).name]}")


def read_hpa(path):
    z = zipfile.ZipFile(path)
    return pd.read_csv(z.open(z.namelist()[0]), sep="\t")


# ---------------------------------------------------------------------------------------------- deaths by site
# The card's list of ablatable or replaceable lineages, as ACS 2026 Table 1 rows (fraction of the row counted).
CARD_ROWS = {"Non-Hodgkin lymphoma": 1.0, "Chronic lymphocytic leukemia": 1.0, "Acute lymphocytic leukemia": 0.75,
             "Myeloma": 1.0, "Prostate": 1.0, "Breast": 1.0, "Ovary": 1.0, "Uterine corpus": 1.0, "Uterine cervix": 1.0,
             "Vulva": 1.0, "Vagina & other genital, female": 1.0, "Penis & other genital, male": 1.0, "Testis": 1.0,
             "Thyroid": 1.0, "Melanoma of the skin": 1.0, "Pancreas": 1.0, "Stomach": 1.0}
B_SHARE = 0.85            # B-cell share of non-Hodgkin lymphoma deaths (sensitivity 0.80 and 0.90)
B_SHARES = (0.80, 0.85, 0.90)
BALL_SHARE = 0.75         # B-lineage share of acute lymphocytic leukemia deaths

# Census sites: (label, ACS Table 1 row, lineage of the antigen, TCGA cohort key or literature retention)
SITES = [
    ("Breast", "Breast", "breast", "breast"),
    ("Prostate", "Prostate", "prostate", "prostate"),
    ("Ovary", "Ovary", "ovary", "ovary"),
    ("Uterine corpus", "Uterine corpus", "uterus", "uterus_corpus"),
    ("Uterine cervix", "Uterine cervix", "cervix", "cervix"),
    ("Testis", "Testis", "testis", "testis"),
    ("Thyroid", "Thyroid", "thyroid", "thyroid"),
    ("Melanoma of the skin", "Melanoma of the skin", "melanocyte", "melanoma"),
    ("Uveal melanoma", "Eye & orbit", "melanocyte", "uveal"),
    ("Pancreas", "Pancreas", "pancreas", "pancreas"),
    ("B-cell non-Hodgkin lymphoma", "Non-Hodgkin lymphoma", "B", "BNHL"),
    ("Chronic lymphocytic leukemia", "Chronic lymphocytic leukemia", "B", "lit:1.0"),
    ("B-cell acute lymphocytic leukemia", "Acute lymphocytic leukemia", "B", "lit:1.0"),
    ("Myeloma", "Myeloma", "plasma", "lit:0.95"),
    ("Hodgkin lymphoma", "Hodgkin lymphoma", "B", "lit:0.0"),
    ("Stomach", "Stomach", "stomach", "stomach"),
]
# lineage groups used in the figures
GROUP = {"B-cell non-Hodgkin lymphoma": "B and plasma cells", "Chronic lymphocytic leukemia": "B and plasma cells",
         "B-cell acute lymphocytic leukemia": "B and plasma cells", "Myeloma": "B and plasma cells",
         "Hodgkin lymphoma": "B and plasma cells", "Prostate": "Prostate", "Breast": "Breast", "Pancreas": "Pancreas",
         "Ovary": "Ovary", "Uterine corpus": "Uterus and cervix", "Uterine cervix": "Uterus and cervix",
         "Melanoma of the skin": "Melanocytes", "Uveal melanoma": "Melanocytes", "Thyroid": "Thyroid",
         "Testis": "Testis", "Stomach": "Stomach"}


def site_deaths(table, row, bshare=B_SHARE):
    """Deaths attributed to a census site from an ACS Table 1 dict {row: deaths}."""
    d = table[row]
    if row == "Non-Hodgkin lymphoma":
        return d * bshare
    if row == "Acute lymphocytic leukemia":
        return d * BALL_SHARE
    return d


def load_deaths(year):
    t = pd.read_csv(RES / f"acs{year}_table1_deaths.tsv", sep="\t")
    return dict(zip(t["site"], t["deaths"]))


# ---------------------------------------------------------------------------------------------- HPA labels
LINEAGE_CT = {
    "B": ["b-cells"], "plasma": ["plasma cells"],
    "prostate": ["basal prostatic cells", "prostatic club cells", "prostatic glandular cells", "prostatic hillock cells"],
    "breast": ["breast hormone-responsive cells", "breast lactating cells", "breast myoepithelial cells",
               "breast secretory cells"],
    "ovary": ["granulosa cells", "ovarian stromal cells", "oocytes", "fallopian secretory cells",
              "fallopian tube ciliated cells"],
    "uterus": ["endometrial ciliated cells", "endometrial glandular cells", "endometrial luminal cells",
               "endometrial secretory cells", "endometrial stromal cells", "decidual stromal cells"],
    "testis": ["differentiating spermatogonia", "early primary spermatocytes", "early spermatids",
               "late primary spermatocytes", "late spermatids", "undifferentiated spermatogonia", "sertoli cells",
               "leydig cells", "peritubular myoid cells"],
    "maletract": ["epididymal basal cells", "epididymal clear cells", "epididymal efferent duct absorptive cells",
                  "epididymal efferent duct ciliated cells", "epididymal principal cells"],
    "melanocyte": ["melanocytes"],
    "pancreas": ["pancreatic acinar cells", "pancreatic duct cells", "pancreatic islet cells"],
}
GASTRIC = ["foveolar cells", "gastric chief cells", "gastric progenitor cells", "mucous neck cells", "parietal cells"]
EXCLUDED = ["cytotrophoblasts", "extravillous trophoblasts", "migrating cytotrophoblasts", "syncytiotrophoblasts",
            "hofbauer cells"]
CORE = ["alveolar cells type 1", "alveolar cells type 2", "transitional alveolar cells", "respiratory basal cells",
        "respiratory ciliated cells", "respiratory deuterosomal cells", "respiratory ionocytes",
        "respiratory secretory cells", "cardiomyocytes", "hepatocytes", "cholangiocytes", "hepatic stellate cells",
        "kupffer cells", "podocytes", "proximal tubule cells", "loop of henle epithelial cells",
        "distal convoluted tubule cells", "renal connecting tubule cells", "renal collecting duct principal cells",
        "renal collecting duct intercalated cells", "papillary tip epithelial cells", "astrocytes", "bergmann glia",
        "brain excitatory neurons", "brain inhibitory neurons", "other brain neurons", "oligodendrocytes",
        "oligodendrocyte progenitor cells", "microglia", "ependymal cells", "choroid plexus epithelial cells",
        "schwann cells", "enterocytes", "colonocytes", "goblet cells", "paneth cells", "enteric stem cells",
        "enteric transient amplifying cells", "enteroendocrine cells", "tuft cells"] + GASTRIC + [
        "esophageal apical cells", "esophageal basal cells", "esophageal suprabasal cells", "hematopoietic stem cells",
        "erythrocyte progenitors", "megakaryocyte progenitors", "megakaryocyte-erythroid progenitors",
        "monocyte progenitors", "neutrophil progenitors", "vascular endothelial cells", "lymphatic endothelial cells",
        "vascular smooth muscle cells", "pericytes", "smooth muscle cells", "mesothelial cells"]
BULK_DISP = ["breast", "prostate", "ovary", "fallopian tube", "endometrium", "cervix", "vagina", "testis", "epididymis",
             "seminal vesicle", "thyroid gland", "pancreas"]
BULK_EXCL = ["placenta", "lymph node", "spleen", "tonsil", "thymus", "appendix", "bone marrow"]
BRAIN = ["amygdala", "basal ganglia", "cerebellum", "cerebral cortex", "hippocampal formation", "hypothalamus",
         "midbrain"]
BULK_CORE = ["lung", "heart muscle", "liver", "kidney"] + BRAIN + [
    "spinal cord", "choroid plexus", "duodenum", "small intestine", "colon", "rectum", "stomach", "esophagus",
    "blood vessel", "smooth muscle", "gallbladder"]
LIN_BULK = {"thyroid": "thyroid gland", "cervix": "cervix"}   # HPA v26 has no thyroid follicular or cervical cell type

# ---------------------------------------------------------------------------------------------- thresholds and controls
TGRID = [1, 2, 5, 10, 20]       # vital-tissue ceiling (nCPM single cell, nTPM bulk)
LIN_MIN = 10                    # lineage expression floor
LIN_RATIO = 5                   # lineage maximum at least 5 x the vital maximum (vital floored at 1)
TUMOUR_THR = 8                  # tumour positive when log2(EB++ + 1) >= 8 (sensitivity 7, 9)
TUMOUR_THRS = [7, 8, 9]
CONTROLS_POS = {"CD19": "B", "MS4A1": "B", "TNFRSF17": "plasma", "GPRC5D": "plasma", "KLK2": "prostate"}
CONTROLS_NEG = ["ERBB2", "MSLN", "FOLR1", "FOLH1", "CA9", "GUCY2C", "EPCAM"]
CALIB_MIN_POS = 4               # calibration passes when at least 4 of 5 positive controls qualify

# TCGA cohorts (cancer type, sample type codes): 01 primary tumour, 06 metastasis
COHORT = {"breast": (["BRCA"], ["01"]), "prostate": (["PRAD"], ["01"]), "ovary": (["OV"], ["01"]),
          "uterus_corpus": (["UCEC", "UCS"], ["01"]), "cervix": (["CESC"], ["01"]), "testis": (["TGCT"], ["01"]),
          "thyroid": (["THCA"], ["01"]), "melanoma": (["SKCM"], ["01"]), "melanoma_met": (["SKCM"], ["06"]),
          "uveal": (["UVM"], ["01"]), "pancreas": (["PAAD"], ["01"]), "BNHL": (["DLBC"], ["01"]),
          "stomach": (["STAD"], ["01"])}

# genes read for the tumor-intrinsic diagnostics (05_diagnostics.py); EB++ uses old symbols for two of them
DIAG_GENES = ["KLK2", "CUZD1", "KISS1R", "PRSS1", "CPA1", "CELA3A", "CLDN18", "TYR", "PMEL", "MLANA", "CXCR5", "MS4A1",
              "CD19", "BTN1A1", "P2RX2", "DPEP3", "AMHR2", "TNFRSF18", "CLDN22", "SLC38A8", "S1PR2", "MUCL3", "ATP4B",
              "VSIG1", "FOLH1", "STEAP1", "TSHR", "TPO", "SLC5A5", "ESR1", "ERBB2", "FCRL5", "TNFRSF17", "GPRC5D",
              "CHRM1", "CHRNA2", "HTR2B", "CCKAR", "PTPRC"]
EBPP_ALIAS = {"PMEL": "SILV", "MUCL3": "DPCR1"}

# inputs of the adjusted versions of the census (labeled as adjusted versions on the page)
NEPC_FACTOR = 0.83              # prostate x (1 - 0.17): treatment-emergent small-cell neuroendocrine prostate cancer
CLDN18_IHC = {"low_IHC": 0.267, "high_IHC": 0.404}   # CLDN18.2 eligibility in pancreatic cancer cohorts
