"""Shared constants and helpers for the stress-gate-margin analysis."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "stress-gate-margin"
OWN = DATA / SLUG                      # downloads and large intermediates (not in git)
R3 = OWN / "recount3"                  # recount3 gene sums and metadata, laid out as on the recount3 server
DERIVED = OWN / "derived"              # per-sample expression of the genes used here
RESULTS = HERE / "results"             # small result tables (in git)
FIGS = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# 22 TCGA carcinoma projects
CARC = ["ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "ESCA", "HNSC", "KICH", "KIRC", "KIRP", "LIHC", "LUAD", "LUSC",
        "OV", "PAAD", "PRAD", "READ", "STAD", "THCA", "UCEC", "UCS"]
# ATF4-target score: ten genes, each counted once
ISR10 = ["ASNS", "CHAC1", "DDIT3", "TRIB3", "SESN2", "PSAT1", "PHGDH", "ATF3", "VEGFA", "SLC7A11"]
# positive control: proliferation score
PROLIF = ["MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "AURKA", "UBE2C", "BIRC5", "TPX2", "CENPF"]
# published gene sets (MSigDB JSON files fetched by fetch_data.sh), with short labels
GENESETS = {
    "HALLMARK_UNFOLDED_PROTEIN_RESPONSE": "Hallmark UPR",
    "REACTOME_ATF4_ACTIVATES_GENES_IN_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS": "Reactome ATF4 (ER stress)",
    "REACTOME_PERK_REGULATES_GENE_EXPRESSION": "Reactome PERK",
    "IGARASHI_ATF4_TARGETS_DN": "ATF4 knockdown (Igarashi)",
}
# current HGNC symbols missing from GENCODE v26 under their old names
ALIAS = {"IARS1": "IARS", "TARS1": "TARS", "H2AX": "H2AFX", "MTREX": "SKIV2L2", "SKIC3": "TTC37", "ERO1A": "ERO1L",
         "SRPRA": "SRPR", "CCN3": "NOV", "RETREG1": "FAM134B", "NECTIN2": "PVRL2", "IFT25": "HSPB11", "AP5M1": "MUDENG",
         "CARS1": "CARS", "WARS1": "WARS", "SARS1": "SARS", "GARS1": "GARS", "AARS1": "AARS", "YARS1": "YARS"}
MIN_PAIRS = 10        # tumour types need at least this many tumour / adjacent-normal pairs
MIN_GTEX_STATE = 5    # GTEx tissues need at least this many samples to count as a normal state
MIN_SRA_STATE = 3     # SRA panel classes need at least this many samples
MIN_READS = 2e6       # runs with fewer input reads are dropped from the normal panel
MIN_ISCH_N = 50       # GTEx tissue groups need this many samples for the ischaemic-time correlation

# reference tissue maps for unpaired comparisons (fixed before any output was seen)
HPA_MAP = {"adrenal": ["ACC"], "urinarybladder": ["BLCA"], "colon": ["COAD", "READ"], "esophagus": ["ESCA"],
           "kidney": ["KICH", "KIRC", "KIRP"], "liver": ["LIHC"], "lung": ["LUAD", "LUSC"], "ovary": ["OV"],
           "pancreas": ["PAAD"], "prostate": ["PRAD"], "stomach": ["STAD"], "thyroid": ["THCA"],
           "endometrium": ["UCEC", "UCS"], "gallbladder": ["CHOL"]}
GTEX_MAP = {"Adrenal Gland": ["ACC"], "Bladder": ["BLCA"], "Breast - Mammary Tissue": ["BRCA"],
            "Cervix - Ectocervix": ["CESC"], "Colon - Transverse": ["COAD", "READ"], "Esophagus - Mucosa": ["ESCA"],
            "Minor Salivary Gland": ["HNSC"], "Kidney - Cortex": ["KICH", "KIRC", "KIRP"], "Liver": ["LIHC", "CHOL"],
            "Lung": ["LUAD", "LUSC"], "Ovary": ["OV"], "Pancreas": ["PAAD"], "Prostate": ["PRAD"], "Stomach": ["STAD"],
            "Thyroid": ["THCA"], "Uterus": ["UCEC", "UCS"]}

TYPE_NAMES = {"ACC": "adrenocortical", "BLCA": "bladder", "BRCA": "breast", "CESC": "cervical", "CHOL": "bile duct",
              "COAD": "colon", "ESCA": "oesophageal", "HNSC": "head and neck", "KICH": "chromophobe renal",
              "KIRC": "clear cell renal", "KIRP": "papillary renal", "LIHC": "liver", "LUAD": "lung adeno.",
              "LUSC": "lung squamous", "OV": "ovarian", "PAAD": "pancreatic", "PRAD": "prostate", "READ": "rectal",
              "STAD": "stomach", "THCA": "thyroid", "UCEC": "endometrial", "UCS": "uterine carcinosarcoma"}
