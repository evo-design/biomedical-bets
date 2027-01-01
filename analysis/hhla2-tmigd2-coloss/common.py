"""Shared settings for analysis/hhla2-tmigd2-coloss."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "hhla2-tmigd2-coloss"
TOGA = DATA / "toga"
NCBI = DATA / "ncbi"
RES = HERE / "results"
FIG = HERE / "figures"

HHLA2, TMIGD2 = "ENSG00000114455", "ENSG00000167664"   # Ensembl gene IDs used by TOGA's human reference
CALLS = ("I", "L")             # definite TOGA calls: intact, lost
HQ_INTACT, HQ_N50 = 16000, 1e6  # high-quality assemblies: at least 16,000 intact genes and contig N50 of at least 1 Mb
N_PERM, SEED = 10000, 320
MIN_LOST, MIN_INTACT = 50, 150  # comparator genes need definite calls in this many TMIGD2-lost and TMIGD2-intact species
# Species checked against NCBI RefSeq protein models (second annotation resource): human, eight rodents in which TOGA
# calls both genes intact, and seven rodents and other mammals in which TOGA calls HHLA2 lost.
NCBI_SPECIES = ["Homo sapiens", "Cavia porcellus", "Heterocephalus glaber", "Mesocricetus auratus", "Cricetulus griseus",
                "Peromyscus maniculatus bairdii", "Meriones unguiculatus", "Chinchilla lanigera", "Castor canadensis",
                "Mus musculus", "Rattus norvegicus", "Marmota marmota marmota", "Ictidomys tridecemlineatus",
                "Fukomys damarensis", "Felis catus", "Canis lupus familiaris", "Oryctolagus cuniculus"]
