"""Shared constants for analysis/burden-linkage-artefacts (paths, the four loss-of-function variants, loci)."""
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC, REPO  # noqa: E402,F401

SLUG = "burden-linkage-artefacts"
DL = DATA / SLUG / "dl"
FG = DL / "finngen"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
RES.mkdir(exist_ok=True)

# The four FinnGen release 12 gene-level loss-of-function rows. FinnGen still names VARS1 by its old symbol VARS.
# `locus` is the neighbouring locus proposed to carry the signal (GRCh38 gene span from GENCODE v44 +/- 250 kb for
# ABCG5/ABCG8 and LDLR; the classical HLA class I-III span for the MHC).
CASES = [
    dict(gene="PLEKHH2", fg_gene="PLEKHH2", endpoint="K11_CHOLELITH", label="gallstones", variant="2:43679639:G:A",
         chrom="2", pos=43679639, locus="ABCG5/ABCG8", locus_lo=43812472 - 250000, locus_hi=43882988 + 250000,
         ensg="ENSG00000152527", genebass_code="131674", headline=True),
    dict(gene="C2", fg_gene="C2", endpoint="T1D", label="type 1 diabetes",
         variant="6:31934288:ATGGTGGACAGGGTCAGGAATCAGGAGTC:A", chrom="6", pos=31934288, locus="HLA",
         locus_lo=29700000, locus_hi=33100000, ensg="ENSG00000166278", genebass_code="130706", headline=True),
    dict(gene="VARS1", fg_gene="VARS", endpoint="L12_LICHENSCLERATROPH", label="lichen sclerosus",
         variant="6:31779781:G:A", chrom="6", pos=31779781, locus="HLA", locus_lo=29700000, locus_hi=33100000,
         ensg="ENSG00000204394", genebass_code="131822", headline=True),
    dict(gene="DHPS", fg_gene="DHPS", endpoint="E4_FH", label="familial hypercholesterolaemia",
         variant="19:12676016:C:T", chrom="19", pos=12676016, locus="LDLR", locus_lo=11089418 - 250000,
         locus_hi=11133820 + 250000, ensg="ENSG00000095059", genebass_code="130814", headline=False),
]
# Control: ABCG8's own rare stop-gain variant (p.Trp361Ter, rs137852987), a gallstone variant in the gene that carries
# the locus signal. The same conditioning should leave it standing.
CONTROL = dict(gene="ABCG8_W361X", fg_gene=None, endpoint="K11_CHOLELITH", label="gallstones", variant="2:43872094:G:A",
               chrom="2", pos=43872094, locus="ABCG5/ABCG8", locus_lo=43812472 - 250000, locus_hi=43882988 + 250000,
               headline=False)
BY_GENE = {c["gene"]: c for c in CASES}


def read_json(path):
    """Read a JSON file that may be gzip-compressed (Genebass serves gzip without saying so)."""
    raw = Path(path).read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return json.loads(raw)


def write_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
