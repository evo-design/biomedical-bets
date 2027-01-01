"""Shared settings for analysis/zoo-necropsy-names."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "zoo-necropsy-names"
COMPTON = DATA / "compton"
GBIF_DIR = DATA / "gbif"
RES = HERE / "results"
FIG = HERE / "figures"

RECORDS = COMPTON / "cleanPath.species-cancer-prevalence-data.csv"   # public record-level file
TABLE = COMPTON / "species-cancer-prevalence-data.csv"               # species table used in the paper's models
TREE = COMPTON / "min20Fixed516.nwk"                                  # the paper's tree

# Words removed from zoo source names before comparison (sex, age, and life-stage modifiers).
MODIFIERS = r"\b(MALE|FEMALE|JUVENILE|JUV|ADULT|NEONATE|NEONATAL|INFANT|FETUS|FETAL|EGG|EMBRYO|IMMATURE|SUBADULT|HATCHLING|CHICK|YOUNG)\b"

# Clear misfilings: the normalized zoo source name is the established English common name of a different species
# than the one the record is filed under. Labels were assigned by a large language model (Claude Opus 5.5, Anthropic)
# reading each (species, name) pair; every pair listed must exist.
CLEAR = {
    "Athene cunicularia": ["BURROWING PARROT"],
    "Boa constrictor": ["BRAZILIAN RAINBOW BOA", "COLUMBIAN RAINBOW BOA", "SOLOMON ISLANDS BOA", "TURKMENIAN SAND BOA",
                        "HORNLESS DWARF BOA"],
    "Carollia perspicillata": ["TIMOR ZEBRA FINCH", "FER DE LANCE"],
    "Ceratophrys ornata": ["ASIATIC HORNED FROG"],
    "Cygnus melancoryphus": ["BLACK SWAN"],
    "Dasyprocta punctata": ["BRAZILIAN AGOUTI"],
    "Dendrocygna autumnalis": ["WHITE FACED WHISTLING DUCK", "WHITE FACED WHISTLING", "FULVOUS WHISTLING DUCK",
                               "PLUMED WHISTLING DUCK", "SPOTTED WHISTLING DUCK", "BLACK BILLED WHISTLING DUCK",
                               "INDIAN WHISTLING DUCK", "WANDERING WHISTLING DUCK", "WHITE FACED TREE DUCK"],
    "Dendrolagus goodfellowi": ["MATSCHIES TREE KANGAROO"],
    "Didelphis marsupialis": ["VIRGINIA OPOSSUM", "NORTH AMERICAN OPOSSUM"],
    "Eos bornea": ["BLUE STREAKED LORY", "VIOLET NECKED LORY", "OBI VIOLET NECKED LORY"],
    "Gallus gallus": ["GUAM RAIL", "GREEN JUNGLEFOWL", "BANDED RAIL", "BUFF BANDED RAIL", "COMMON GALLINULE",
                      "COMMON MOORHEN"],
    "Gonocephalus chamaeleontinus": ["IGUANA"],
    "Lama glama": ["GUANACO"],
    "Lampropeltis getula": ["FLORIDA PINESNAKE"],
    "Lampropeltis triangulum": ["ST HELENS MOUNTAIN KINGSNAKE"],
    "Megascops asio": ["SPOTTED OWL"],
    "Meleagris gallopavo": ["OCELLATED TURKEY", "OSCELLATED TURKEY"],
    "Mus musculus": ["FLYING MOUSE"],
    "Oryctolagus cuniculus": ["DESERT COTTONTAIL RABBIT"],
    "Oxyura jamaicensis": ["ARGENTINE RUDDY DUCK", "ARGENTINA RUDDY DUCK", "MACCOA DUCK", "WHITE HEADED DUCK"],
    "Pipa pipa": ["DWARF SURINAM TOAD", "SABANA SURINAM TOAD"],
    "Rattus norvegicus": ["ROOF RAT", "MADAGASCAR JUMPING RAT"],
    "Rhinella marina": ["ROCOCO TOAD"],
    "Saguinus imperator": ["COTTON HEADED TAMARIN", "MUSTACHED TAMARIN", "MOUSTACHED TAMARIN", "MUSTACHE TAMARIN"],
    "Varanus prasinus": ["GRAYS MONITOR", "GRAY MONITOR"],
    "Leontopithecus chrysomelas": ["GOLDEN LION TAMARIN"],
    "Ascaphus truei": ["AMERICAN TOAD"],
    "Pusa hispida": ["RINGED TEAL"],
}
# Debatable: subspecies, recent splits, color forms, wild versus domestic forms, or older taxonomy. Not counted.
DEBATABLE = {
    "Panthera onca": ["BLACK LEOPARD"],   # usually a melanistic leopard, but the name is also used loosely for black jaguars
    "Dasyprocta punctata": ["ST VINCENT AGOUTI", "SAINT VINCENT AGOUTI"],
    "Bitis gabonica": ["WEST AFRICAN GABOON VIPER"],
    "Canis lupus": ["RED WOLF"],
    "Crotalus durissus": ["YUCATAN NEOTROPICAL RATTLESNAKE"],
    "Crotalus lepidus": ["TAMAULIPAN ROCK RATTLESNAKE"],
    "Heloderma horridum": ["RIO FUERTE BEADED LIZARD"],
    "Trichoglossus haematodus": ["RAINBOW LORIKEET", "RAINBOW LORY"],
    "Trichoglossus moluccanus": ["GREEN NAPED LORY", "GREEN NAPED LORIKEET", "GREEN NAPED RAINBOW LORIKEET",
                                 "ROSENBERGS LORIKEET"],
    "Lampropeltis getula": ["CALIFORNIA KINGSNAKE", "SONORAN BLACK KINGSNAKE", "DESERT KINGSNAKE", "MEXICAN BLACK KINGSNAKE"],
    "Chinchilla brevicaudata": ["CHINCHILLA"],
    "Ovis aries": ["MOUFLON SHEEP"],
    "Agkistrodon contortrix": ["BROAD BANDED COPPERHEAD"],
}
# Species-table rows whose common_name belongs to another species, identified by the same model (checked against the
# table in 01_pairs.py; not a systematic scan of the table).
LABEL_CONFLICTS = {
    "Lophura edwardsi": "Superb fruit dove",          # Edwards's pheasant
    "Ptilinopus superbus": "Mount apo lorikeet",      # superb fruit dove
    "Cavia fulgida": "Guinea pig",                    # shiny guinea pig; the guinea pig is Cavia porcellus
    "Chrotopterus auritus": "Vampire bat",            # big-eared woolly bat
    "Cynomys ludovicianus": "Gunnison prairie dog",   # black-tailed prairie dog; Gunnison's is Cynomys gunnisoni
    "Ciconia ciconia": "Abdims stork",                # white stork; Abdim's stork is Ciconia abdimii
}
MASS = "adult_weight(g)"
GEST = "Gestation(months)"
MODELS = {  # name: (response, regressors); mass is always the last regressor, as in the paper
    "neo_mass": ("NeoplasiaPrevalence", [MASS]),
    "mal_mass": ("MalignancyPrevalence", [MASS]),
    "mal_gest_mass": ("MalignancyPrevalence", [GEST, MASS]),
    "neo_gest_mass": ("NeoplasiaPrevalence", [GEST, MASS]),
}
N_NULL = 300
SEED = 217
