"""Shared constants and helpers for analysis/tada1-platelets."""
import sys
from pathlib import Path

AN = Path(__file__).resolve().parent
sys.path.insert(0, str(AN.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "tada1-platelets"
DL = DATA / SLUG / "dl"
RES = AN / "results"
FIG = AN / "figures"

GENE = "ENSG00000152382"          # TADA1
TRANSCRIPT = "ENST00000367874"    # canonical transcript (TADA1-201, 335 amino acids)
CHROM, START, END = "1", 166856375, 166876360   # TADA1 gene span plus about 100 bp (GRCh38)
TOP = "1-166860280-G-A"           # p.Arg200Ter (rs151215751)
SECOND = "1-166876172-T-TC"       # p.Asp21GlyfsTer9 (rs750271065)
GNOMAD_VARIANTS = (TOP, SECOND)

# UK Biobank haematology fields in Genebass (inverse-normal transformed, both sexes)
BLOOD = {
    "30000": "White blood cell count", "30010": "Red blood cell count", "30020": "Haemoglobin concentration",
    "30030": "Haematocrit", "30040": "Mean corpuscular volume", "30050": "Mean corpuscular haemoglobin",
    "30060": "Mean corpuscular haemoglobin concentration", "30070": "Red blood cell distribution width",
    "30080": "Platelet count", "30090": "Plateletcrit", "30100": "Mean platelet volume",
    "30110": "Platelet distribution width", "30120": "Lymphocyte count", "30130": "Monocyte count",
    "30140": "Neutrophil count", "30150": "Eosinophil count", "30160": "Basophil count",
    "30180": "Lymphocyte percentage", "30190": "Monocyte percentage", "30200": "Neutrophil percentage",
    "30210": "Eosinophil percentage", "30220": "Basophil percentage", "30240": "Reticulocyte percentage",
    "30250": "Reticulocyte count", "30260": "Mean reticulocyte volume", "30270": "Mean sphered cell volume",
    "30280": "Immature reticulocyte fraction", "30290": "High light scatter reticulocyte percentage",
    "30300": "High light scatter reticulocyte count",
}
PLATELET = {"30080": "plt", "30090": "pct", "30100": "mpv", "30110": "pdw"}
# per-variant results are fetched for these (the Genebass variant endpoint returns an error for plateletcrit, 30090)
VARIANT_FIELDS = ("30080", "30100", "30110")
# All of Us "All by All" analyses: mean platelet volume and platelet count (ancestry meta-analysis)
AOU_ANALYSES = {"3043111": "mpv", "3024929": "plt"}
AOU_MASK = ("pLoF", 0.001)   # annotation and maximum minor allele frequency of the burden mask used
