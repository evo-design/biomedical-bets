"""Shared paths and constants for analysis/agtr2-hernia-gestation."""
import sys
from pathlib import Path

AN = Path(__file__).resolve().parent
REPO = AN.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from paths import DATA  # noqa: E402

SLUG = "agtr2-hernia-gestation"
DL = DATA / SLUG / "dl"
RES = AN / "results"
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# Lead variant of the published inguinal hernia signal (Choquet et al. 2022 rs140000208, a synonym of rs6608476);
# GRCh38 chrX:116,050,678 A>G. G is the allele that raises AGTR2 expression in GTEx uterus and adrenal gland.
LEAD_POS, LEAD_REF, LEAD_ALT, LEAD_RS = 116050678, "A", "G", "rs6608476"
# Colocalization window (GRCh38), about 150 kb on either side of the lead marker.
WIN = (115900000, 116200000)
AGTR2 = "ENSG00000180772"
GENE_SYMBOL = {"ENSG00000180772": "AGTR2", "ENSG00000102024": "PLS3", "ENSG00000235244": "DANT2",
               "ENSG00000123496": "IL13RA2", "ENSG00000130224": "LRCH2"}
# FinnGen R12 endpoints: code -> label
FINNGEN = {"K11_HERING": "Inguinal hernia", "K11_HERNIA": "Any hernia", "K11_UMBHER": "Umbilical hernia",
           "K11_VENTHER": "Ventral hernia", "K11_FEMHER": "Femoral hernia",
           "O15_PREG_PROLONGED": "Prolonged pregnancy", "O15_PRETERM": "Preterm labor and delivery"}
COLOC_TRAITS = ["K11_HERING", "K11_HERNIA", "O15_PREG_PROLONGED", "O15_PRETERM"]
# eQTL Catalogue column names (headerless region extracts of *.all.tsv.gz)
EQ_COLS = ["molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples", "maf", "pvalue",
           "beta", "se", "type", "ac", "an", "r2", "molecular_trait_object_id", "gene_id", "median_tpm", "rsid"]
EQ_STUDIES = {"uterus": "QTD000346", "adrenal": "QTD000126"}
