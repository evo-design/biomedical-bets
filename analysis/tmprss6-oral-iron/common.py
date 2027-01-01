"""Shared constants and paths for analysis/tmprss6-oral-iron."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "tmprss6-oral-iron"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# rs855791 (TMPRSS6 p.Val736Ala). GRCh38 chr22:37066896 A>G; GRCh37 chr22:37462936 A>G. The G allele encodes Ala736,
# the allele that raises serum iron, haemoglobin and red-cell volume. Every estimate below is per G allele.
AOU_VARIANT = "chr22-37066896-A-G"
B37 = ("22", 37462936, "A", "G")
B38 = ("22", 37066896, "A", "G")

# All of Us "All by All" phenotypes (genome results, meta-analysis across ancestry groups)
AOU_OUTCOMES = [("BI_164", "Anaemia"), ("BI_164.1", "Microcytic anaemia"), ("EM_247.88", "Iron deficiency"),
                ("B03AA", "Oral iron (bivalent)")]
AOU_IRON_DRUGS = [("B03AA", "Oral bivalent iron"), ("B03AB", "Oral trivalent iron"),
                  ("B03AD", "Iron with folic acid"), ("B03AE", "Iron in other combinations"),
                  ("B03A", "Any iron preparation")]
AOU_TRAITS = [("3002400", "Serum iron"), ("3000963", "Haemoglobin"), ("3023599", "MCV"), ("3001122", "Ferritin")]

# Pan-UK Biobank flat files (European-ancestry columns). The two prescription files hold the same 15,592 cases.
PANUKB_BASE = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/"
PANUKB_FILES = [("icd10-D50-both_sexes", "Iron-deficiency anaemia (D50)"),
                ("prescriptions-ferrous_fumarate-both_sexes", "Iron supplement prescriptions"),
                ("prescriptions-iron_supplement-both_sexes", "Iron supplement prescriptions"),
                ("continuous-30020-both_sexes-irnt", "Haemoglobin"),
                ("continuous-30040-both_sexes-irnt", "MCV")]
PANUKB_MANIFEST = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz"

# FinnGen release 12
FINNGEN_BASE = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/"
FINNGEN_ENDPOINTS = [("D3_ANAEMIA_IRONDEF", "Iron-deficiency anaemia"), ("D3_ANAEMIA", "Anaemia")]

# The 2025 meta-analysis (Muruganantham and Veerabathiran 2025, Hematol Transfus Cell Ther; Results): 13 case-control
# studies, 2,082 cases and 2,684 controls; allelic model OR 0.81 (95% CI 0.64 to 1.02), P = 0.08, I2 = 79%; the
# allele the odds ratio refers to is not stated. Literature values, not computed here.
META2025 = dict(cases=2082, controls=2684, or_=0.81, lo=0.64, hi=1.02)
ALPHA = 0.05
POWER_TARGET = 0.8
