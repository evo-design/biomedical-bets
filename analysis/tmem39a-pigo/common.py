"""Shared paths, constants and loaders for analysis/tmem39a-pigo."""
import glob
import os
import sys
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "tmem39a-pigo"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
ORCS = PUBLIC / "data" / "biogrid_orcs" / "screens"
DEPMAP = PUBLIC / "data" / "depmap_24q4" / "CRISPRGeneEffect.csv"
RELEASE = "2.0.19"
PMID = "42049019"           # Billmann et al. 2026, Cell
WT_SCREEN = 2548            # HAP1 wild-type screen of Billmann et al. 2026 (SCORE.1 minimal, SCORE.3 rich medium)
GENE = "TMEM39A"
GPI_QUERIES = ["PIGO", "PIGA", "PIGT"]          # the only GPI-pathway queries among the 222
# Data S4 column names of every screen of the three GPI queries (complete dataset); PIGT was screened twice
S4_GPI_SCREENS = {"PIGO_123_min": "PIGO", "PIGA_330_rich": "PIGA", "PIGT_171_min": "PIGT",
                  "PIGT_403_rich": "PIGT (second screen, rich medium)"}
# Genes followed through the page, by role
APOPTOSIS_NAMED = ["PAWR", "VDAC2", "BAK1", "BCL2L12", "BBC3", "HRK"]
OTHER_PIGO_ONLY = ["TM9SF2", "NUAK1"]
GPI_GENES = ["PIGM", "PIGV", "PGAP2"]           # GPI-pathway genes that suppress both PIGO and PIGT loss
MECHANISM = ["SACM1L", "SEC23A", "DDIT3", "TMEM39B", "TMEM131", "TMEM131L"]
# GPI-pathway genes in pathway order (Kinoshita 2020, table 2): first step, de-N-acetylation, inositol acylation,
# mannose 1, phosphoethanolamine on mannose 1, mannose 2, mannose 3, phosphoethanolamine on mannose 3 and 2,
# transamidase, remodelling
WT_FITNESS_GENES = ["PIGA", "PIGC", "PIGH", "PIGP", "PIGL", "PIGW", "PIGM", "PIGN", "PIGV", "PIGB", "PIGO", "PIGG",
                    "GPAA1", "PIGK", "PIGS", "PIGT", "PIGU", "PGAP1", "PGAP3", "PGAP2", "TMEM39A"]
# Core pro-death genes of mitochondrial apoptosis (Czabotar et al. 2014): the effectors, the BH3-only proteins, the
# apoptosome and the executioner caspases. Genes absent from the library are dropped and reported.
PRO_APOPTOTIC = ["BAX", "BAK1", "BOK", "BID", "BCL2L11", "BAD", "BIK", "BMF", "HRK", "PMAIP1", "BBC3", "CYCS",
                 "APAF1", "CASP9", "CASP3", "CASP7", "DIABLO"]


# The ORCS 2.0.19 screen files list the library gene TAFAZZIN (Entrez Gene 6901) under the placeholder identifier
# 101565U (type UNKNOWN), while the screen index names the TAFAZZIN query "ETG6901". The placeholder is replaced by the
# Entrez Gene ID so that the gene matches the query names.
ID_FIX = {"101565U": ("TAFAZZIN", "6901")}


def orcs_index():
    f = ORCS / f"BIOGRID-ORCS-SCREEN_INDEX-{RELEASE}.index.tab.txt"
    return pd.read_csv(f, sep="\t", low_memory=False).rename(columns={"#SCREEN_ID": "SCREEN_ID"})


def screen_path(sid):
    fs = glob.glob(str(ORCS / f"BIOGRID-ORCS-SCREEN_{sid}-{RELEASE}.screen.tab.txt"))
    if len(fs) != 1:
        raise FileNotFoundError(f"BioGRID ORCS screen {sid}: found {fs}")
    return fs[0]


def query_entrez(condition_name):
    """Entrez Gene ID of a Billmann query from its ORCS condition name ("Mutation: PIGO (ETG84720) KO")."""
    ent = condition_name.str.extract(r"\(ETG:?(\d+)\)")[0]
    if ent.isna().any():
        raise ValueError(f"no Entrez Gene ID in condition names: {list(condition_name[ent.isna()])}")
    return ent


def load_screen(sid):
    d = pd.read_csv(screen_path(sid), sep="\t", low_memory=False, dtype={"IDENTIFIER_ID": str})
    for bad, (symbol, good) in ID_FIX.items():
        m = d["IDENTIFIER_ID"] == bad
        if m.any():
            if not (d.loc[m, "OFFICIAL_SYMBOL"] == symbol).all():
                raise ValueError(f"screen {sid}: identifier {bad} is not {symbol}")
            if (d["IDENTIFIER_ID"] == good).any():
                raise ValueError(f"screen {sid}: {symbol} appears under both {bad} and {good}")
            d.loc[m, "IDENTIFIER_ID"] = good
    for c in ("SCORE.1", "SCORE.2", "SCORE.3", "SCORE.4"):
        if c in d.columns:
            d[c] = pd.to_numeric(d[c], errors="coerce")
    return d


def read_sheet(path, sheet=None, keep=None):
    """Stream one worksheet into a DataFrame (first row is the header). keep: optional list of column names.
    BB_DEV_CACHE (development only, unset in check_repro runs) names a directory for a parquet copy of the result."""
    cache = os.environ.get("BB_DEV_CACHE")
    if cache:
        cf = Path(cache) / f"{path.stem}_{sheet}_{len(keep or [])}.parquet"
        if cf.exists():
            return pd.read_parquet(cf)
        df = read_sheet.__wrapped__(path, sheet, keep)
        cf.parent.mkdir(parents=True, exist_ok=True)
        df.astype({c: str for c in df.columns if df[c].dtype == object}).to_parquet(cf)
        return pd.read_parquet(cf)
    return _read_sheet(path, sheet, keep)


def _read_sheet(path, sheet=None, keep=None):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet] if sheet is not None else wb.worksheets[0]
    it = ws.iter_rows(values_only=True)
    hdr = list(next(it))
    while hdr and hdr[-1] is None:
        hdr.pop()
    hdr = [str(h) for h in hdr]
    if keep is None:
        cols = list(range(len(hdr)))
    else:
        miss = [k for k in keep if k not in hdr]
        if miss:
            raise KeyError(f"{path.name} sheet {sheet}: columns not found {miss}")
        cols = [hdr.index(k) for k in keep]
    rows = [[r[i] for i in cols] for r in it if r is not None and any(x is not None for x in r)]
    wb.close()
    return pd.DataFrame(rows, columns=[hdr[i] for i in cols])


read_sheet.__wrapped__ = _read_sheet
