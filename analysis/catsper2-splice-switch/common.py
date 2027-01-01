"""Shared paths and helpers for analysis/catsper2-splice-switch."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "catsper2-splice-switch"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# CATSPER2 (minus strand) exon 11 acceptor. rs7169097 = GRCh38 15-43632936-T-A = c.1179-2A>T on the MANE transcript
# ENST00000396879. Snaptron intron starts: MANE acceptor 43632935 (exon 11 ends at 43632934); in-frame alternative
# acceptor 6 nt downstream, intron start 43632929 (exon ends at 43632928).
CHROM, VPOS = "15", 43632936
MANE_INTRON_START, ALT_INTRON_START = 43632935, 43632929
# a third acceptor 8 nt downstream of the MANE acceptor (AG at 43632928-43632927; intron start 43632927), which
# shifts the reading frame; counted to show how much exon 11 splicing goes to a frameshifted product
FS_INTRON_START = 43632927
MIN_READS = 10          # junction reads (both acceptors) for a sample to be classified
MANE_ONLY, ALT_ONLY = 0.1, 0.9   # alternative-acceptor share cut-offs


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


def load_json(p):
    with open(p) as fh:
        return json.load(fh)
