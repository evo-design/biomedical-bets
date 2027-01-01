"""Shared paths and constants for analysis/pcyox1-plasma-fad."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402,F401

DL = DATA / "pcyox1-plasma-fad" / "dl"
OT = DL / "opentargets_26.12"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

CLSA_FAD = DL / "gwas" / "GCST90200376.h.tsv.gz"      # CLSA plasma FAD (Chen et al. 2023), harmonised, GRCh38
GWASCAT = DL / "gwascat" / "gwas-catalog-associations_ontology-annotated-full.zip"
EQTLGEN = DL / "eqtlgen" / "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
HPA = DL / "hpa" / "proteinatlas.tsv.zip"
ROWS = DL / "rows"                                       # remote-tabix rows of other harmonised files
LD = DL / "ensembl_ld"                                   # Ensembl REST pairwise LD (1000 Genomes EUR)

# Study accessions (GWAS Catalog)
STUDY = {
    "clsa_fad": "GCST90200376",      # Chen 2023, CLSA, Metabolon, n 6,257
    "metsim_fad": "GCST90139668",    # Yin 2022, METSIM, Metabolon, n 6,136
    "fenland_pcyox1": "GCST90248900",  # Pietzner 2021, Fenland, SomaScan, n 10,708
    "ages_proteins": "GCST006585",   # Emilsson 2018, AGES, SomaScan
    "iceland_pcyox1": "GCST90089422",  # Gudjonsson 2022, AGES-Reykjavik, serum SomaScan
    "csf_pcyox1": "GCST90426696",    # Western 2024, CSF, SomaScan
    "ms_pcyox1": "GCST90453398",     # Niu 2025, plasma mass spectrometry, n 1,909
}

# GRCh38 position, effect allele, and other allele of each variant read (effects are reported for the first allele)
VARIANTS = {
    "rs2706762": ("2", 70261338, "T", "C"),     # PCYOX1 p.Ser149Phe (S149F), T allele = Phe
    "rs72902450": ("2", 70200444, "T", "C"),    # independent non-coding cis signal
    "rs12614299": ("2", 70272461, "C", "T"),    # Fenland cis signal 2 (C is the minor allele)
    "rs62395307": ("6", 31461735, "A", "G"),    # MHC, the second CLSA FAD locus
    "rs17200081": ("6", 31403268, "A", "G"),    # MHC, CSF PCYOX1 trans-pQTL
    "rs58542926": ("19", 19268740, "T", "C"),   # TM6SF2 p.Glu167Lys (E167K)
    "rs188247550": ("19", 19285807, "T", "C"),  # rare chr19 trans-pQTL of PCYOX1 in Fenland
    "rs668948": ("2", 21068657, "A", "G"),      # APOB region
    "rs483082": ("19", 44912921, "T", "G"),     # APOE region
    "rs174556": ("11", 61813163, "T", "C"),     # FADS region
    "rs12371": ("1", 180194255, "G", "A"),      # QSOX1 missense, the fourth-strongest CLSA FAD locus
}
PCYOX1_GENE = "ENSG00000116005"
PCYOX1_WINDOW = ("2", 70261338 - 250_000, 70261338 + 250_000)
