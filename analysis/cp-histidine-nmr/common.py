"""Shared paths and constants for analysis/cp-histidine-nmr."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402,F401

DL = DATA / "cp-histidine-nmr" / "dl"
ROWS = DL / "rows"                                       # remote-tabix rows of the indexed files
GWAS = DL / "gwas"
PHEWEB = DL / "pheweb"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

# Histidine genome-wide association studies (GWAS Catalog accession, GRCh38 files); "rows" files are read by tabix.
# Sample sizes n are the GWAS Catalog initial sample sizes of each accession (summed over ancestry groups).
STUDIES = {
    "ukb": dict(acc="GCST90501120", file="GCST90501120.h.tsv.gz", label="UK Biobank",
                assay="NMR, EDTA plasma", n=450015),                       # Zoodsma et al. 2025
    "estbb": dict(acc="GCST90449390", file="GCST90449390.tsv.gz", label="Estonian Biobank",
                  assay="NMR, plasma", n=185352),                          # Tambets et al. 2026
    "karjalainen": dict(acc="GCST90301974", file="rows", label="33-cohort NMR meta-analysis",
                        assay="NMR, mostly serum", n=136016,               # Karjalainen et al. 2024
                        n_serum=90223, n_plasma=45793),  # sample-type strata: 17 serum, 16 plasma cohorts (paper text)
    "lotta": dict(acc="GCST90010730", file="33414548-GCST90010730-EFO_0009769.h.tsv.gz",
                  label="Cross-platform meta-analysis", assay="mass spectrometry and NMR", n=80809),  # Lotta 2021
    "clsa": dict(acc="GCST90200377", file="rows", label="CLSA",
                 assay="mass spectrometry, plasma", n=8223),               # Chen et al. 2023
}

# Variants (GRCh38 chromosome, position, other allele, effect allele); effects are reported for the effect allele
CP_LEAD = "3_149183074_A_C"                 # rs10935742 at CP; C lowers NMR histidine in UK Biobank
VARIANTS = {
    "rs10935742": ("3", 149183074, "A", "C"),   # CP, lead histidine signal in UK Biobank
    "rs34004251": ("3", 149212164, "T", "A"),   # CP, second histidine signal
    "rs61733458": ("3", 149198428, "G", "A"),   # CP missense
    "rs76151636": ("13", 51944145, "G", "T"),   # ATP7B p.His1069Gln (H1069Q)
    "rs190025003": ("13", 52694391, "A", "T"),  # SUGT1 3' UTR, r2 = 1 with ATP7B H1069Q (Nurm 2026); lowers ceruloplasmin
}
GWS_MLOGP = 7.30103                             # -log10(5e-8)
MAF_MIN = 0.01                                  # leads: minor allele frequency of at least 1%
CLUMP = 500_000                                 # leads: one per window of +/- 500 kb (strongest first)
EXPECTED_Z_MIN = 8                              # leads counted in a replication summary: expected |z| at least this
