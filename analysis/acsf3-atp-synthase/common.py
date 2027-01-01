"""Shared paths and loaders for analysis/acsf3-atp-synthase."""
import glob
import html
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "acsf3-atp-synthase"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
ORCS = PUBLIC / "data" / "biogrid_orcs" / "screens"
RELEASE = "2.0.19"
WT_SCREEN = 2548            # HAP1 wild-type screen of Billmann et al. 2026
ARROYO_SCREEN = 1203        # K562 galactose screen of Arroyo et al. 2016
TO2019 = {1364: "Antimycin", 1367: "Antimycin + oligomycin", 1368: "Chloramphenicol", 1369: "Ethidium bromide",
          1370: "Metformin", 1371: "Oligomycin", 1372: "Piericidin"}
CV_QUERIES = ["ATP5L", "ATP5J", "ATPAF2"]   # ATP synthase subunits ATP5MG and ATP5PF, and assembly factor ATPAF2
GENE = "ACSF3"
GENE_ID = "197322"          # Entrez Gene ID of ACSF3
# The ORCS 2.0.19 screen files list the library gene TAFAZZIN (Entrez Gene 6901; "TAZ" in MitoCarta3.0) under the
# placeholder identifier 101565U (type UNKNOWN), while the screen index names the TAFAZZIN query "ETG6901". The
# placeholder is replaced by the Entrez Gene ID so that the gene matches MitoCarta3.0 and the query names.
ID_FIX = {"101565U": ("TAFAZZIN", "6901")}


def orcs_index():
    f = ORCS / f"BIOGRID-ORCS-SCREEN_INDEX-{RELEASE}.index.tab.txt"
    idx = pd.read_csv(f, sep="\t", low_memory=False).rename(columns={"#SCREEN_ID": "SCREEN_ID"})
    return idx


def query_entrez(condition_name):
    """Entrez Gene ID of a Billmann query from its ORCS condition name ("Mutation: ATP5L (ETG10632) KO")."""
    ent = condition_name.str.extract(r"\(ETG:?(\d+)\)")[0]
    if ent.isna().any():
        raise ValueError(f"no Entrez Gene ID in condition names: {list(condition_name[ent.isna()])}")
    return ent


def load_screen(sid):
    fs = glob.glob(str(ORCS / f"BIOGRID-ORCS-SCREEN_{sid}-{RELEASE}.screen.tab.txt"))
    if len(fs) != 1:
        raise FileNotFoundError(f"BioGRID ORCS screen {sid}: found {fs}")
    d = pd.read_csv(fs[0], sep="\t", low_memory=False, dtype={"IDENTIFIER_ID": str})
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


def mitocarta():
    """Human MitoCarta3.0 from the public HTML table: Entrez ID, symbol and MitoPathways for 1,136 genes."""
    t = (DL / "mitocarta" / "human.mitocarta3.0.html").read_text(encoding="utf-8", errors="strict")
    rows = []
    for tr in re.findall(r"<tr><td>(.*?)</tr>", t, flags=re.S):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", "<td>" + tr, flags=re.S)
        sym = html.unescape(re.sub(r"<[^>]+>", "", cells[0])).strip()
        syn = html.unescape(re.sub(r"<[^>]+>", "", cells[2]))
        m = re.search(r"gene:(\S+)", syn)
        if not m:
            raise ValueError(f"MitoCarta row without a gene identifier: {sym}")
        gid = m.group(1).rstrip(",")
        if not gid.isdigit():   # one entry (RP11_469A15.2) carries only an Ensembl ID; it cannot match a screen
            print(f"WARNING MitoCarta3.0 gene {sym} has no Entrez Gene ID ({gid}); kept by symbol only", flush=True)
            gid = None
        path = html.unescape(re.sub(r"<br>", " ", cells[6])).replace("\xa0", " ")
        rows.append({"entrez": gid, "symbol": sym, "pathways": re.sub(r"\s+", " ", path).strip()})
    mc = pd.DataFrame(rows)
    if len(mc) != 1136:
        raise ValueError(f"expected 1,136 MitoCarta3.0 genes, parsed {len(mc)}")
    return mc
