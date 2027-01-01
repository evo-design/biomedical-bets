"""Shared paths and constants for analysis/csf-aptamer-hubs."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402,F401

DL = DATA / "csf-aptamer-hubs" / "dl"
ROWS = DL / "rows"                     # remote-tabix rows of GWAS Catalog harmonised files
GWASCAT = DL / "gwascat" / "gwas-catalog-associations_ontology-annotated-full.zip"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
STUDIES = HERE / "studies.tsv"         # every summary-statistics file read, with target, assay, fluid, and cohort

# Hub variants (GRCh38 chromosome, position, other allele, effect allele); effects are per effect allele (A)
HUB = {
    "rs17679445": ("17", 47944699, "G", "A"),   # PNPO p.Arg116Gln (R116Q)
    "rs4762": ("1", 230710231, "G", "A"),       # AGT missense (Thr174Met in the traditional numbering)
    "rs35837081": ("1", 230733279, "G", "A"),   # AGT region, r2 0.99 with rs4762 in Europeans
}
# Plasma Olink KRT18 pQTL leads used to check whether the spinal-fluid KRT18 assays detect known KRT18 variants
KRT18_CONTROLS = {
    "rs11601507": ("11", 5679844), "rs1976339": ("11", 5663172), "rs28929474": ("14", 94378610),
    "rs3747207": ("22", 43928975), "rs10883451": ("10", 100164661), "rs132642": ("22", 36149089),
    "rs55645518": ("11", 5693134), "rs7678352": ("4", 145893165),
}
WESTERN2024_PMID = "39528825"          # spinal-fluid SomaScan pQTL study (curated associations for the null)
