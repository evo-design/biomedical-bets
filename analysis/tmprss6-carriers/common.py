"""Shared constants and paths for analysis/tmprss6-carriers."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "tmprss6-carriers"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

GENE = "ENSG00000187045"          # TMPRSS6
SYMBOL = "TMPRSS6"
# Genebass analysis ids (UK Biobank 394,841 exomes). D50 is the headline outcome. The Genebass API serves per-variant
# results only for some gene-phenotype pairs (for TMPRSS6, D50 and D64 among the anaemias; the other anaemia codes
# return HTTP 500), so carrier odds ratios are computed for these two and every other phenotype enters through the
# gene-burden PheWAS.
D50 = "icd_first_occurrence-130622-both_sexes--"
ANAEMIAS = [
    (D50, "Iron-deficiency anaemia (D50)"),
    ("icd_first_occurrence-130648-both_sexes--", "Other anaemias (D64)"),
]
# Anaemia and iron phenotypes compared in the gene-burden PheWAS (Fig. 1E)
PANEL = [
    ("icd_first_occurrence-130622-both_sexes--", "Iron-deficiency anaemia (D50)"),
    ("categorical-20002-both_sexes-1330-", "Iron-deficiency anaemia, self-reported"),
    ("icd_first_occurrence-130648-both_sexes--", "Other anaemias (D64)"),
    ("icd_first_occurrence-130646-both_sexes--", "Anaemia in chronic disease (D63)"),
    ("icd_first_occurrence-130624-both_sexes--", "Vitamin B12 deficiency anaemia (D51)"),
    ("icd_first_occurrence-130626-both_sexes--", "Folate deficiency anaemia (D52)"),
    ("categorical-20002-both_sexes-1331-", "Pernicious anaemia, self-reported"),
]
MASKS = ["pLoF", "missense|LC", "pLoF|missense|LC", "synonymous"]
RED_CELL = [("30050", "MCH"), ("30040", "MCV"), ("30020", "Haemoglobin"), ("30030", "Haematocrit"),
            ("30060", "MCHC"), ("30070", "RDW")]

# FinnGen R12 public summary statistics (GRCh38) for the iron-deficiency anaemia endpoint
FINNGEN_URL = ("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
               "finngen_R12_D3_ANAEMIA_IRONDEF.gz")
LOF_TERMS = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant", "start_lost"}
SEED = 1
# Published comparison drawn in Fig. 1C (not computed here): the Icelandic TMPRSS6 frameshift p.Asn473ThrfsTer63
# (rs773570300) and iron-deficiency anaemia, OR 3.0 (95% CI 2.1 to 4.4), Bell et al. 2021, Commun Biol 4:156, Results.
BELL_2021_OR = (3.0, 2.1, 4.4)
