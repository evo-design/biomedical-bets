"""Shared paths and constants for analysis/adh1a-gluconate."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC, REPO  # noqa: E402,F401

SLUG = "adh1a-gluconate"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
OT = DL / "opentargets_26.12"

# GRCh38 positions; alleles are (test allele, other allele). z and beta are always oriented to the test allele.
SPLICE = ("rs28364331", "4", 99280138, "G", "A")    # ADH1A exon-7 donor region (+6), the gluconate-lowering allele
GLY294 = ("rs138883026", "4", 99280228, "A", "C")   # ADH1A Gly294Trp (c.880G>T on the minus strand)
ADH1B = ("rs1229984", "4", 99318162, "T", "C")      # ADH1B Arg48His; T is the His48 (fast-ethanol) allele
VARIANTS = {"A": SPLICE, "B": GLY294, "ADH1B": ADH1B}
# small windows read from each GWAS Catalog harmonised file (both ADH1A alleles; ADH1B Arg48His)
WINDOWS = [("4", 99280100, 99280300), ("4", 99318150, 99318175)]
# regional reads (lead +/- 250 kb) for the regional-lead test
REGIONS = [("clsa_gluconate_ADH", "GCST90200373", "4", 99030138, 99530138),
           ("gckd_urine_gluconate_ADH", "GCST90265178", "4", 99030138, 99530138)]
# METSIM metabolite PheWeb (GRCh38) variant pages
METSIM = {"B": "4-99280228-C-A", "A": "4-99280138-A-G", "ADH1B": "4-99318162-T-C"}


def gwascat_url(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return (f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/"
            f"harmonised/{acc}.h.tsv.gz")


def write_tsv(df, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")
