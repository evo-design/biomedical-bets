"""Shared loaders for analysis/pgp-oxphos-defects (imported by the numbered scripts)."""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "pgp-oxphos-defects"
DL = DATA / SLUG / "dl"
ORCS = PUBLIC / "data" / "biogrid_orcs" / "screens"
DEPMAP = PUBLIC / "data" / "depmap_24q4"
HGNC = PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv"
GEO = DL / "geo" / "GSE261899_CRISPR_vATPase_output_.mle.gene_summary.txt.gz"
PROCAN = DL / "procan" / "ProCan-DepMapSanger_protein_matrix_8498_averaged.txt"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

# Entrez IDs (HGNC): PGP 283871; published sensitisers to respiratory-chain block used as calibrators
GENES = {"PGP": 283871, "GOT1": 2805, "PFKP": 5214, "PC": 5091, "CLPP": 8192}

# The ten HAP1 query knockouts in genes of the respiratory chain, ATP synthase, CoQ synthesis and mitochondrial
# DNA and RNA (symbols as named in the ORCS records; ATP5J = ATP5PF, ATP5L = ATP5MG)
OXQ = ["NDUFA2", "FOXRED1", "ATP5J", "ATP5L", "ATPAF2", "COQ7", "COQ9", "MPV17", "NSUN3", "FASTKD3"]
OXQ_CLASS = {"NDUFA2": "Complex I", "FOXRED1": "Complex I", "ATP5J": "ATP synthase", "ATP5L": "ATP synthase",
             "ATPAF2": "ATP synthase", "COQ7": "CoQ synthesis", "COQ9": "CoQ synthesis",
             "MPV17": "mtDNA maintenance", "NSUN3": "mt-tRNA modification", "FASTKD3": "mt-RNA processing"}
BILLMANN_PMID = "42049019"

# Figure 3 (steps 07 to 10): the three phosphofructokinase-1 isoforms, with PGP and GOT1 for context. The ORCS
# 2.0.19 screen files list the library gene TAFAZZIN under the placeholder identifier 101565U (type UNKNOWN);
# orcs_screen() keeps ENTREZ_GENE rows only, so that row is left out here as in steps 01 to 06 (17,687 library genes
# per query). The TAFAZZIN query itself takes Entrez 6901 from its condition name (billmann_queries()).
PFK_GENES = {"PFKP": 5214, "PFKL": 5211, "PFKM": 5213, "GOT1": 2805, "PGP": 283871}
ISOFORMS = ["PFKP", "PFKL", "PFKM"]
CIQ = ["NDUFA2", "FOXRED1"]
CVQ = ["ATP5J", "ATP5L", "ATPAF2"]
# K562 screens of To et al. 2019 (SCORE.1 = dZ): the five respiratory-chain and ATP synthase inhibitors
TO2019_OXPHOS = {"1372": "Piericidin", "1370": "Metformin", "1364": "Antimycin", "1371": "Oligomycin",
                 "1367": "Antimycin + oligomycin"}


def orcs_index():
    f = ORCS / "BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
    return pd.read_csv(f, sep="\t", dtype=str).rename(columns={"#SCREEN_ID": "SCREEN_ID"})


def orcs_screen(sid):
    """One ORCS screen, indexed by Entrez ID, with SCORE.1-3 numeric ('-' -> NaN)."""
    f = ORCS / f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt"
    d = pd.read_csv(f, sep="\t", dtype=str)
    d = d[d.IDENTIFIER_TYPE == "ENTREZ_GENE"].copy()
    if d.empty:
        raise RuntimeError(f"ORCS screen {sid}: no ENTREZ_GENE rows")
    d["entrez"] = d.IDENTIFIER_ID.astype(int)
    for c in ("SCORE.1", "SCORE.2", "SCORE.3"):
        d[c] = pd.to_numeric(d[c].replace("-", np.nan), errors="coerce")
    n0 = len(d)
    d = d.drop_duplicates("entrez").set_index("entrez").sort_index()
    if len(d) != n0:
        print(f"WARNING ORCS screen {sid}: {n0 - len(d)} duplicate Entrez rows dropped")
    return d


def billmann_queries():
    """The 222 qGI query screens of Billmann et al. 2026: DataFrame(SCREEN_ID, qsym, qent)."""
    idx = orcs_index()
    b = idx[(idx.SOURCE_ID == BILLMANN_PMID) & idx["SCORE.1_TYPE"].str.contains("qGI", na=False)].copy()
    b["qsym"] = b.CONDITION_NAME.str.extract(r"Mutation:\s*([^\s(]+)")[0]
    b["qent"] = pd.to_numeric(b.CONDITION_NAME.str.extract(r"\(ETG:?(\d+)\)")[0], errors="raise").astype(int)
    if b.qsym.isna().any() or b.qsym.duplicated().any():
        raise RuntimeError("Billmann query symbols missing or duplicated")
    return b[["SCREEN_ID", "qsym", "qent"]].sort_values("qsym").reset_index(drop=True)


def mitocarta():
    """MitoCarta3.0 human inventory: DataFrame(symbol, entrez) of the 1,136 genes (entrez NaN where absent)."""
    h = (DL / "mitocarta" / "human.mitocarta3.0.html").read_text(encoding="utf-8", errors="replace")
    rows = re.findall(r"<tr><td>([^<]+)</td><td class=rmfeatures>.*?</td><td class=rmfeatures>([^<]*)</td>", h)
    out = []
    for sym, syn in rows:
        ids = re.findall(r"gene:(\d+)", syn)
        out.append((sym.strip(), int(ids[0]) if len(ids) == 1 else np.nan))
    mc = pd.DataFrame(out, columns=["symbol", "entrez"])
    if len(mc) != 1136:
        raise RuntimeError(f"MitoCarta3.0 HTML parsed {len(mc)} genes, expected 1,136")
    return mc


def mitopathways():
    """MitoCarta3.0 MitoPathways: dict pathway -> list of gene symbols (GMX: one column per pathway)."""
    lines = (DL / "mitocarta" / "Human.MitoPathways3.0.gmx").read_text().rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    paths = {h: [] for h in hdr}
    for line in lines[2:]:
        for h, v in zip(hdr, line.split("\t")):
            if v.strip():
                paths[h].append(v.strip())
    return paths


def pct_rank(s):
    """Percentile rank (average ties) as a fraction in (0, 1]."""
    return s.rank(pct=True)


def dump(obj, name):
    with open(RES / name, "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True)


def load(name):
    with open(RES / name) as fh:
        return json.load(fh)
