"""Shared settings for analysis/compara-mouse-gaps."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "compara-mouse-gaps"
WORK = DATA / "work"
REST_CACHE = DATA / "rest"
RES = HERE / "results"
FIG = HERE / "figures"
RELEASES = [113, 114, 115, 116]
COMPARA_HUMAN = DATA / "compara/human_Compara.116.protein_default.homologies.tsv.gz"
COMPARA_MOUSE = DATA / "compara/mouse_Compara.116.protein_default.homologies.tsv.gz"
PEP_HUMAN = DATA / "pep/Homo_sapiens.GRCh38.pep.all.fa.gz"
PEP_MOUSE = DATA / "pep/Mus_musculus.GRCm39.pep.all.fa.gz"
MIN_HCOP = 3          # strict set: at least 3 non-Ensembl HCOP resources support the MGI pair
SEED = 7
N_CONTROLS = 1000
# Positive controls: human-mouse pairs with a known real difference (VHLL is a primate retrogene that Ensembl 116 pairs
# with Vhl; mouse lacks CXCL8; mouse Tlr10 is disrupted; rodents lack FAM111B; APOBEC3 expanded in primates)
POS_HUMAN = ["VHLL", "CXCL8", "TLR10", "FAM111B", "APOBEC3A"]
POS_MOUSE = ["Vhl", "Cxcl1", "Tlr1", "Fam111a", "Apobec3"]
NAMED = ["PTEN", "BRD4", "VHL", "PPP2R1A", "POLD3", "SETD1A"]
# RefSeq proteins used where Ensembl 116 has no protein for the MGI partner (MGI lists no NP_ for Lcn15 and Gm3443)
REFSEQ_FALLBACK = {"ENSG00000124333": "NP_035645", "ENSG00000168939": "NP_001025464", "ENSG00000177984": "XP_006498577",
                   "ENSG00000185973": "NP_620097", "ENSG00000186814": "NP_001357862", "ENSG00000187862": "NP_766114",
                   "ENSG00000204669": "XP_036017632"}
