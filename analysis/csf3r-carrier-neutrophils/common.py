"""Shared paths and constants for analysis/csf3r-carrier-neutrophils."""
import sys
from pathlib import Path

AN = Path(__file__).resolve().parent
REPO = AN.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from paths import DATA  # noqa: E402

SLUG = "csf3r-carrier-neutrophils"
DL = DATA / SLUG / "dl"
RES = AN / "results"
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# Backman et al. 2021 gene-burden traits (GWAS Catalog accession -> short name); all rank-inverse-normal transformed
BACKMAN = {"GCST90082964": "WBC", "GCST90082965": "RBC", "GCST90082973": "Platelets", "GCST90082977": "Lymphocytes",
           "GCST90082978": "Monocytes", "GCST90082979": "Neutrophils", "GCST90082980": "Eosinophils"}
GENES = ["CSF3R", "CSF1R", "MPL", "EPOR", "FLT3", "CSF2RB", "IL5RA", "CSF3", "CSF1"]
# Receptor -> (ligand Olink assay, Backman trait for the lineage the receptor drives)
PAIRS = {"CSF3R": ("CSF3", "Neutrophils"), "CSF1R": ("CSF1", "Monocytes"), "FLT3": ("FLT3LG", "Monocytes"),
         "EPOR": ("EPO", "RBC"), "MPL": ("THPO", "Platelets")}
# AstraZeneca PheWAS (UK Biobank 500K WGS v2) phenotype names for blood counts
AZ_COUNTS = {"30140#Neutrophill count": "Neutrophils", "30130#Monocyte count": "Monocytes",
             "30190#Monocyte percentage": "Monocyte %", "30150#Eosinophill count": "Eosinophils",
             "30080#Platelet count": "Platelets", "30010#Red blood cell (erythrocyte) count": "RBC"}
# All of Us lab measurement concept IDs
AOU_LABS = {"3013650": "Neutrophils", "3008342": "Neutrophil %", "3033575": "Monocytes", "3011948": "Monocyte %",
            "3028615": "Eosinophils", "3004327": "Lymphocytes", "3024929": "Platelets", "3000905": "WBC"}
# The two commonest CSF3R stop-gain alleles (GRCh38) and their protein changes (checked against Ensembl VEP)
CSF3R_STOPS = {"1-36468158-C-T": "Trp547Ter", "1-36475398-G-A": "Gln114Ter"}
