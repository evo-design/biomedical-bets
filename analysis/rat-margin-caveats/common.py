"""Shared paths and constants for analysis/rat-margin-caveats."""
import sys
from pathlib import Path

AN = Path(__file__).resolve().parent
REPO = AN.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from paths import DATA  # noqa: E402

SLUG = "rat-margin-caveats"
DL = DATA / SLUG / "dl"
TXT = DATA / SLUG / "text"
RES = AN / "results"
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
CHEMBL = DL / "chembl" / "chembl_37.db"

# Documents read by 02_documents.py: key -> (file under DL, drug, region, kind)
DOCS = {
    "us_vibegron_label": ("labels/gemtesa.xml", "vibegron", "US", "label"),
    "eu_vibegron_smpc": ("ema/obgemsa_smpc.pdf", "vibegron", "EU", "label"),
    "eu_vibegron_epar": ("ema/obgemsa_epar.pdf", "vibegron", "EU", "review"),
    "eu_vibegron_rmp": ("ema/obgemsa_rmp.pdf", "vibegron", "EU", "review"),
    "us_vibegron_review": ("fda/213006_PharmR.pdf", "vibegron", "US", "review"),
    "us_osilodrostat_label": ("labels/isturisa.xml", "osilodrostat", "US", "label"),
    "eu_osilodrostat_smpc": ("ema/isturisa_smpc.pdf", "osilodrostat", "EU", "label"),
    "eu_osilodrostat_epar": ("ema/isturisa_epar.pdf", "osilodrostat", "EU", "review"),
    "us_osilodrostat_review": ("fda/212801_PharmR.pdf", "osilodrostat", "US", "review"),
    "us_elagolix_label": ("labels/orilissa.xml", "elagolix", "US", "label"),
    "us_mirabegron_label": ("labels/myrbetriq.xml", "mirabegron", "US", "label"),
    "us_relugolix_label": ("labels/orgovyx.xml", "relugolix", "US", "label"),
}

# Statements that the rat (or rodent) target is less sensitive to the drug than the human target. Matched
# case-insensitively on whitespace-normalized text; every hit is written out with its context for checking.
POTENCY_PATTERNS = [
    r"lower in vitro \S+ potency for rabbits and rats",
    r"activity at the rat receptor was \d+-fold less potent",
    r"more potent at inhibiting human CYP11B1 than that of other species",
    r"considerably more potent at the human CYP11B1 compared with the rat",
    r"binds poorly to the rat gonadotropin-releasing hormone",
    r"\d+-times lower than for non-",
    r"may be \d+-times lower",
    r"main target for osilodrostat in animals \(rats and monkeys\) is aldosterone synthase",
]
# Statements that the potency difference lowers the safety margin for on-target effects, or that the rat studies
# could not test on-target effects.
CONSEQUENCE_PATTERNS = [
    r"safety margins for potential \S+-mediated effects on development or reproduction are accordingly lower",
    r"corrected safety margins? considering",
    r"no or low safety margins in rat studies",
    r"toxicity associated with cortisol inhibition cannot be studied",
    r"toxicity associated with low cortisol/corticosterone levels could therefore not be assessed",
    r"rat study is unlikely to identify pharmacologically mediated effects",
    r"safety margin .{0,80}may be \d+-times lower",
]

# Rat (and rabbit) AUC multiples stated in the current US labels, each with a phrase that must occur in the same
# label section within 400 characters before the number (checked in 02_documents.py).
US_MULTIPLES = {
    "vibegron": [
        # study, section, multiple, anchor phrase, effect at that exposure
        ("Carcinogenicity, male rats", "13.1", 18, "Sprague Dawley rats were treated", "no tumors"),
        ("Carcinogenicity, female rats", "13.1", 117, "Sprague Dawley rats were treated", "no tumors"),
        ("Fertility, rats", "13.1", 274, "No effects on fertility were observed", "no effect"),
        ("Embryo-fetal development, rats", "8.1", 275, "no effects on embryo-fetal development were observed", "no effect"),
        ("Pre- and postnatal development, offspring", "8.1", 89, "no effects on offspring were observed", "no effect"),
        ("Pre- and postnatal development, dams", "8.1", 9, "pregnant or lactating rats were treated", "no effect"),
        # doses with adverse findings (both with maternal or general toxicity); EMA's Table 3 does not list them
        ("Pre- and postnatal development, offspring", "8.1", 458, "Developmental toxicity was observed in offspring",
         "adverse"),
        ("Female fertility, rats", "13.1", 1867, "decreased fecundity, and decreased fertility were observed in female rats",
         "adverse"),
    ],
    "osilodrostat": [
        ("Embryo-fetal development, rats", "8.1", 8, "did not adversely affect embryo-fetal development up to 5 mg/kg", "no effect"),
        ("Pre- and postnatal development, rats", "8.1", 8, "did not adversely impact behavioral, developmental, or reproductive", "no effect"),
        ("Female fertility, rats", "13.1", 8, "No effect on reproductive performance in females", "no effect"),
        ("Pre- and postnatal development, rats", "8.1", 43, "Delayed parturition and dystocia", "adverse"),
        ("Male fertility, rats", "13.1", 77, "Fertility and reproductive performance were not affected in male rats", "no effect"),
        ("Embryo-fetal development, rats", "8.1", 118, "Maternal toxicity, increased embryonic and fetal deaths", "adverse"),
        ("Female fertility, rats", "13.1", 118, "In a fertility and early embryonic-development study in Wistar Han rats", "adverse"),
        ("Carcinogenicity, male rats", "13.1", 18, "Hepatocellular adenomas and carcinomas occurred in male rats", "liver tumors"),
        ("Carcinogenicity, female rats", "13.1", 65, "Hepatocellular adenomas and carcinomas occurred in male rats", "liver tumors"),
    ],
}

# EMA assessment report EMA/653461/2019 (osilodrostat), p. 18: human CYP11B1 IC50 2.5 nM (RD-2007-51927) and 3.2 nM
# (RD-2014-00299), and recombinant rat CYP11B1 IC50 410 nM (quoting Menard et al. 2014). The sentences are checked
# against the report text in 02_documents.py (QUOTES).
EPAR_OSILO_RAT_NM = 410.0
EPAR_OSILO_HUMAN_NM = 2.5
EPAR_OSILO_HUMAN_ALT_NM = 3.2

# EMA assessment report EMA/226759/2024 (vibegron), Table 3: study row label in the extracted text, uncorrected ratio
# and the potency-corrected safety margin. Checked against the text in 02_documents.py.
EMA_TABLE3 = [
    ("Rat, Carcinogenicity", "Carcinogenicity, male rats", 18, 0.23),
    ("180 (F)", "Carcinogenicity, female rats", 117, 1.5),
    ("Rat – Male, Fertility", "Fertility, rats", 274, 3.5),
    ("Rat, EFD", "Embryo-fetal development, rats", 275, 3.5),
    ("Rat, PPND", "Pre- and postnatal development, dams", 9, 0.12),
    ("100 (F1 pups)", "Pre- and postnatal development, offspring", 89, 1.1),
    ("Rabbit, EFD", "Embryo-fetal development, rabbits", 285, 33),
    ("Monkey, 9 months", "Chronic toxicity, monkeys", 17, 11),
]
