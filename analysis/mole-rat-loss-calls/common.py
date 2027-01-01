"""Shared settings for analysis/mole-rat-loss-calls."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "mole-rat-loss-calls"
WORK = DATA / "work"
RES = HERE / "results"
FIG = HERE / "figures"

# Assemblies in time order: short name, label, FASTA
ASSEMBLIES = [
    ("hetgla1", "2011 short-read (HetGla_1.0)", "GCA_000230445.1_HetGla_1.0_genomic.fna.gz"),
    ("hetgla2", "2012 short-read (HetGla_female_1.0)", "GCF_000247695.1_HetGla_female_1.0_genomic.fna.gz"),
    ("lr2025", "2025 long-read (GCF_053883595.1)", "GCF_053883595.1_H.glaber_assembly_v1.0_genomic.fna.gz"),
    ("lr2026", "2026 long-read (GCA_988278965.1)", "GCA_988278965.1_mHetGla1.1.hap1_genomic.fna.gz"),
]
ASM = [a[0] for a in ASSEMBLIES]
LONG_READ = ["lr2025", "lr2026"]

# Every inactivation call of the 2011 genome paper that names a gene: Table 2 (visual perception), the melatonin
# receptors, and the gene lists of the pseudogene enrichments (visual perception, spermatogenesis, RING domain).
# Human symbols; the paper's GUCY2E is the mouse name of GUCY2D, and its ADC (arginine decarboxylase) is AZIN2.
CLAIMS = {
    "table2": ["RBP3", "ARR3", "PDE6C", "GUCA1B", "GJA10", "GUCY2D", "CRYBA4", "GNAT2", "SLC24A1", "CRYBB3", "RP1L1",
               "GRK7", "PDE6H", "EYS", "GUCA1C", "OPN1LW", "OPN1MW", "PRCD", "RD3"],
    "visual_go": ["CRB1"],
    "melatonin": ["MTNR1A", "MTNR1B"],
    "spermatogenesis": ["ADAM29", "AZIN2", "CCIN", "CCT6B", "DEDD", "OAZ3", "SHBG"],
    "ring": ["CNOT4", "KCNRG", "RNF5", "TRIM17", "TRIML1", "ZSWIM2"],
}
CLAIM_GENES = [g for v in CLAIMS.values() for g in v]
PAPER_SYMBOL = {"GUCY2D": "GUCY2E", "AZIN2": "ADC"}

SIX = ["GUCY2D", "SLC24A1", "AZIN2", "DEDD", "CNOT4", "RNF5"]
DISPUTED = ["GNAT2", "CRYBA4"]
EIGHT = SIX + DISPUTED

# Related human proteins, aligned alongside each of the eight genes so that the locus each gene aligns to can be
# checked: the named gene must score best there. The sets were chosen by hand from Ensembl Compara human paralogues
# (checked against release 116): all paralogues for SLC24A1, AZIN2, DEDD, and RNF5; the seven most similar for GNAT2
# (by Ensembl percent identity); the four most similar for GUCY2D; and the beta-crystallins for CRYBA4. CNOT4 has
# no Ensembl paralogue, so two proteins that share its domains stand in (RBM28, an RRM protein, and MKRN1, a
# RING-type zinc-finger protein); these are not close relatives, so the check is weaker for CNOT4.
PARALOGS = {"GNAT2": ["GNAT1", "GNAT3", "GNAI1", "GNAI2", "GNAI3", "GNAO1", "GNAZ"],
            "CRYBA4": ["CRYBA1", "CRYBA2", "CRYBB1", "CRYBB2", "CRYBB3"],
            "GUCY2D": ["GUCY2F", "GUCY2C", "NPR1", "NPR2"],
            "SLC24A1": ["SLC24A2", "SLC24A3", "SLC24A4", "SLC24A5"],
            "AZIN2": ["AZIN1", "ODC1"],
            "DEDD": ["DEDD2"],
            "RNF5": ["RNF185"],
            "CNOT4": ["RBM28", "MKRN1"]}

N_CONTROLS = 200
SEED = 217
CTRL_LEN = (150, 1500)       # control protein length range (amino acids)
MIN_COV = 0.90               # intact = at least 90% of the query aligned, no frameshift, no in-frame stop
