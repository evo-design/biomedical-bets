"""Shared paths and helpers for analysis/orcs-decimal-loss."""
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC, REPO  # noqa: E402

SLUG = "orcs-decimal-loss"
A = REPO / "analysis" / SLUG
RES = A / "results"
FIGS = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
DL = DATA / SLUG / "dl"
ORCS_REL = "2.0.19"
ORCS_DIR = PUBLIC / "data" / "biogrid_orcs" / "screens"
ORCS_INDEX = ORCS_DIR / f"BIOGRID-ORCS-SCREEN_INDEX-{ORCS_REL}.index.tab.txt"

# The three affected records and the column that holds the log2 fold change in each (from the ORCS index).
SCREENS = [("2373", "SCORE.2"), ("2139", "SCORE.5"), ("2140", "SCORE.5")]
LABEL = {"2373": "Chen 2024", "2139": "Zhang 2022, CD8 T cells", "2140": "Zhang 2022, NK cells"}

# Authors' files
SRC_2373_V3 = DL / "orcs_source_2373" / "src.xlsx"            # hosted by ORCS; same bytes as Mendeley v3
MENDELEY_V3_META = DL / "mendeley" / "files_v3.json"
MENDELEY_V4_META = DL / "mendeley" / "files_v4.json"
SRC_2373_V4 = DL / "mendeley" / "v4" / "TKO_library_Figure 1E.csv"
ZHANG_XLS = DL / "zhang2022" / "mmc2.xls"
ZHANG_XLS_ORCS = DL / "orcs_source_2139" / "src.xls"            # the copy linked from ORCS 2139 and 2140
XLRD_WHEEL = DL / "pylib" / "xlrd-2.0.1-py2.py3-none-any.whl"
ASSAYBENCH = DL / "assaybench"

INT_RE = re.compile(r"^-?\d+(\.0)?$")


def orcs_file(sid):
    return ORCS_DIR / f"BIOGRID-ORCS-SCREEN_{sid}-{ORCS_REL}.screen.tab.txt"


def is_lost(v):
    """A value that lost its decimal point: integer-valued with magnitude >= 1000."""
    return v is not None and abs(v) >= 1000 and float(v).is_integer()


def restore(v):
    """Put the decimal point back after the first digit: -17474 -> -1.7474, -2546 -> -2.546."""
    if not is_lost(v):
        return v
    d = str(int(abs(v)))
    return math.copysign(int(d) / 10 ** (len(d) - 1), v)


def ndigits(v):
    return len(str(int(abs(v))))


def to_float(s):
    try:
        x = float(s)
    except (TypeError, ValueError):
        return None
    if math.isnan(x) or math.isinf(x):
        return None
    return x


def read_orcs(sid):
    """Rows of one ORCS screen file as dicts (strings)."""
    fn = orcs_file(sid)
    with open(fn) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(hdr, line.rstrip("\n").split("\t"))) for line in fh]
    if not rows:
        raise RuntimeError(f"no rows in {fn}")
    return rows


def import_xlrd():
    """xlrd (needed for the Excel 97 table) is loaded from the pinned wheel that fetch_data.sh downloads."""
    try:
        import xlrd  # noqa: F401
    except ImportError:
        if not XLRD_WHEEL.exists():
            raise
        sys.path.insert(0, str(XLRD_WHEEL))
    import xlrd
    return xlrd


def dump(obj, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True)
        fh.write("\n")


def write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join("" if x is None else str(x) for x in r) + "\n")
