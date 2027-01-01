"""Shared settings for analysis/vertebrate-cancer-codebook."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "vertebrate-cancer-codebook"
COMPTON = DATA / "compton"
TABLE = COMPTON / "species-cancer-prevalence-data.csv"
RECORDS = COMPTON / "cleanPath.species-cancer-prevalence-data.csv"
CODEBOOK = COMPTON / "data-description-species-cancer-prevalence-data.txt"
CODEBOOK_OLD = COMPTON / "data-description-min20-2022.05.16.txt"
TREE = COMPTON / "min20Fixed516.nwk"
BUTLER = DATA / "butler" / "species_data.csv"
RES = HERE / "results"
FIG = HERE / "figures"

TOL = 1e-6          # absolute tolerance for a formula to reproduce a deposited value (values are printed to 9 decimals)
MASS = "adult_weight(g)"
GEST = "Gestation(months)"
# Compton et al.'s all-vertebrate malignancy models (mass is the last regressor, as in the paper).
MODELS = {"mal_mass": [MASS], "mal_gest_mass": [GEST, MASS]}
