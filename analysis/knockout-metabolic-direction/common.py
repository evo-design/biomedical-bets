"""Shared paths and definitions for analysis/knockout-metabolic-direction."""
import sys
from pathlib import Path

AN = Path(__file__).resolve().parent
REPO = AN.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from paths import DATA  # noqa: E402

SLUG = "knockout-metabolic-direction"
DL = DATA / SLUG / "dl"
RES = AN / "results"
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# Backman et al. 2021 gene-burden files (GWAS Catalog accession -> short trait name; UK Biobank field in comments)
BACKMAN = {
    "GCST90082670": "bmi",      # 21001 body mass index
    "GCST90082889": "fat",      # 23099 body fat percentage
    "GCST90082671": "weight",   # 21002 weight
    "GCST90083015": "glucose",  # 30740
    "GCST90083016": "hba1c",    # 30750
    "GCST90083000": "alt",      # 30620 alanine aminotransferase
    "GCST90083010": "tc",       # 30690 total cholesterol
    "GCST90083019": "ldl",      # 30780
    "GCST90083017": "hdl",      # 30760
    "GCST90083030": "tg",       # 30870
    "GCST90082966": "hgb",      # 30020 hemoglobin
    "GCST90082973": "plt",      # 30080 platelets
    "GCST90082964": "wbc",      # 30000
    "GCST90082968": "mcv",      # 30040
    "GCST90082979": "neut",     # 30140
    "GCST90082977": "lymph",    # 30120
    "GCST90082978": "mono",     # 30130
    "GCST90082980": "eos",      # 30150
    "GCST90082965": "rbc",      # 30010
    "GCST90082967": "hct",      # 30030
    "GCST90082975": "mpv",      # 30100
    "GCST90082969": "mch",      # 30050
}

# Metabolic domains: (MP terms meaning the knockout is protected, MP terms meaning it is harmed, human traits)
DOM = {
    "adiposity": ({"MP:0005659", "MP:0010182", "MP:0004889"}, {"MP:0005658", "MP:0005455", "MP:0001261", "MP:0004890"},
                  ["bmi", "fat", "weight"]),
    "glycemia": ({"MP:0005292", "MP:0002891"}, {"MP:0005293", "MP:0005331"}, ["glucose", "hba1c"]),
    "liver": ({"MP:0002310", "MP:0031268", "MP:0009356"}, {"MP:0002628", "MP:0031265", "MP:0031269", "MP:0009355"},
              ["alt"]),
}
# Strict challenge terms only (diet-induced obesity or weight-gain resistance/susceptibility, glucose tolerance, steatosis)
DOM_STRICT = {
    "adiposity": ({"MP:0005659", "MP:0010182"}, {"MP:0005658", "MP:0005455"}, ["bmi", "fat", "weight"]),
    "glycemia": ({"MP:0005292"}, {"MP:0005293"}, ["glucose", "hba1c"]),
    "liver": ({"MP:0002310", "MP:0031268"}, {"MP:0031265", "MP:0031269"}, ["alt"]),
}
# Measured (unchallenged) metabolic terms, by MP term name
DOM_MEASURED = {
    "adiposity": (["decreased body weight", "decreased total body fat amount", "decreased body mass index",
                   "decreased white adipose tissue amount"],
                  ["increased body weight", "increased total body fat amount", "increased body mass index",
                   "increased white adipose tissue amount"], ["bmi", "fat", "weight"]),
    "glycemia": (["decreased circulating glucose level", "hypoglycemia"],
                  ["increased circulating glucose level", "hyperglycemia"], ["glucose", "hba1c"]),
    "liver": (["decreased circulating alanine transaminase level"], ["increased circulating alanine transaminase level"],
              ["alt"]),
}
# Lipid and blood-count comparator: human trait -> MP base name ("increased/decreased <base>")
LB = {"tc": "circulating cholesterol level", "ldl": "circulating LDL cholesterol level",
      "hdl": "circulating HDL cholesterol level", "tg": "circulating triglyceride level", "hgb": "hemoglobin content",
      "plt": "platelet cell number", "wbc": "leukocyte cell number", "mcv": "mean corpuscular volume",
      "neut": "neutrophil cell number", "lymph": "lymphocyte cell number", "mono": "monocyte cell number",
      "eos": "eosinophil cell number", "rbc": "erythrocyte cell number", "hct": "hematocrit",
      "mpv": "mean platelet volume", "mch": "mean corpuscular hemoglobin"}
LIPIDS = ["tc", "ldl", "hdl", "tg"]
# Backman et al. 2021 burden masks: M1 = pLoF; M3 = pLoF plus missense variants predicted deleterious by all five
# algorithms. The suffix is the alternate-allele frequency limit in percent without its decimal point: .1 = up to 1%,
# .01 = up to 0.1%, .001 = up to 0.01%, .0001 = up to 0.001%, and .singleton = singletons.
MASKS = ["M1.01", "M1.001", "M1.0001", "M1.singleton", "M1.1", "M3.01", "M3.001", "M3.0001", "M3.singleton", "M3.1"]
PRIMARY = "M1.1"   # main mask: pLoF variants with frequency up to 1%
STRICT_AF = "M1.01"   # stricter-frequency check: pLoF variants with frequency up to 0.1%
SEED = 263
