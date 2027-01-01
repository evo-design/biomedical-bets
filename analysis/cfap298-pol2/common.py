"""Shared paths, gene sets and loaders for analysis/cfap298-pol2."""
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "cfap298-pol2"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
Q = "CFAP298"                  # previous symbol C21orf59 (still used by Project Score and OpenCell)
MIN_LINES = 100                # pairwise-complete r needs at least 100 shared cell lines

# Reference gene sets (the same lists are used in every data set).
SETS = {
    "POL2ASM": "RPAP2 RPAP3 GPN1 GPN2 GPN3 URI1 UXT PDRG1 PFDN6 PIH1D1 RUVBL1 RUVBL2".split(),
    "POL2": [f"POLR2{c}" for c in "ABCDEFGHIJKL"],
    "RIBO_LARGE": "RPL3 RPL4 RPL5 RPL6 RPL7 RPL8 RPL9 RPL10 RPL11 RPL13 RPL14 RPL15 RPL18 RPL19 RPL23 RPL24".split(),
    "PROTEASOME": "PSMA1 PSMA2 PSMA3 PSMA4 PSMA5 PSMA6 PSMA7 PSMB1 PSMB2 PSMB3 PSMB4 PSMB5 PSMB6 PSMB7".split(),
    "SF3B_U2": "SF3B1 SF3B2 SF3B3 SF3B4 SF3B5 SF3A1 SF3A2 SF3A3 SNRPB SNRPD1 SNRPD2 SNRPD3".split(),
    "CCT": "TCP1 CCT2 CCT3 CCT4 CCT5 CCT6A CCT7 CCT8".split(),
    "POL1": "POLR1A POLR1B POLR1C POLR1D POLR1E POLR1F POLR1G POLR1H".split(),
    "POL3": "POLR3A POLR3B POLR3C POLR3D POLR3E POLR3F POLR3H POLR3K".split(),
    "MCM": "MCM2 MCM3 MCM4 MCM5 MCM6 MCM7".split(),
    "PREFOLDIN": "PFDN1 PFDN2 PFDN4 PFDN5 VBP1".split(),
    "MEDIATOR": "MED4 MED6 MED7 MED8 MED10 MED11 MED12 MED14 MED17 MED20 MED22 MED30".split(),
    "TFIIH": "ERCC2 ERCC3 GTF2H1 GTF2H2 GTF2H3 GTF2H4 CDK7 CCNH MNAT1".split(),
    "DNAAF": "DNAAF1 DNAAF2 DNAAF3 DNAAF4 DNAAF5 DNAAF6 DNAAF11 SPAG1 ZMYND10 LRRC6".split(),
}
# Sets used for the peer rank in the two CRISPR screens.
PEER_SETS_CRISPR = ["PREFOLDIN", "POL2ASM", "POL2", "PROTEASOME", "RIBO_LARGE", "SF3B_U2"]
# Sets used in the exploratory K562 Perturb-seq check (same lists; members absent from the screen are skipped).
PSEQ_SETS = {s: SETS[s] for s in ["POL2", "POL2ASM", "PREFOLDIN", "RIBO_LARGE", "PROTEASOME", "SF3B_U2", "MEDIATOR",
                                  "DNAAF"]}
LABEL = {"POL2ASM": "Pol II assembly factors", "POL2": "Pol II subunits", "PREFOLDIN": "Prefoldin",
         "MEDIATOR": "Mediator", "SF3B_U2": "U2 snRNP core", "RIBO_LARGE": "Large ribosomal subunit",
         "PROTEASOME": "20S proteasome", "CCT": "CCT chaperonin", "POL1": "Pol I", "POL3": "Pol III",
         "MCM": "MCM helicase", "TFIIH": "TFIIH", "DNAAF": "Dynein assembly factors"}


def strip_entrez(idx):
    """'SYMBOL (ENTREZ)' -> 'SYMBOL'."""
    return [re.sub(r"\s*\(.*\)$", "", str(i)) for i in idx]


def finish(m, name):
    """Drop duplicated symbols (first kept), cast to float, rename C21orf59 to CFAP298 if needed."""
    m = m[~m.index.duplicated()].astype(float)
    if Q not in m.index:
        alt = [i for i in m.index if i in ("C21orf59", "C21ORF59")]
        if not alt:
            raise RuntimeError(f"{Q} (C21orf59) missing from {name}")
        m = m.rename(index={alt[0]: Q})
    return m


def projectscore():
    """Sanger Project Score (Behan et al. 2019) corrected CRISPR logFCs: genes x 325 lines."""
    with zipfile.ZipFile(DL / "projectscore" / "essentiality_matrices.zip") as z:
        with z.open("EssentialityMatrices/01_corrected_logFCs.tsv") as f:
            m = pd.read_csv(f, sep="\t", index_col=0)
    return finish(m, "Project Score")


def demeter2():
    """DEMETER2 combined RNAi gene dependency (McFarland et al. 2018, v6): genes x lines."""
    m = pd.read_csv(DL / "demeter2" / "D2_combined_gene_dep_scores.csv", index_col=0)
    m.index = strip_entrez(m.index)
    return finish(m, "DEMETER2")


def depmap26q1():
    """DepMap Public 26Q1 Chronos gene effect: genes x 1,208 lines."""
    g = pd.read_csv(DL / "depmap_26q1" / "CRISPRGeneEffect_26Q1.csv", index_col=0)
    m = g.T
    m.index = strip_entrez(m.index)
    return finish(m, "DepMap 26Q1")


def corr_all(M, x, minn=MIN_LINES):
    """Pairwise-complete Pearson r of vector x (lines) with every row of M (NaN where fewer than minn lines)."""
    X = M.values
    ok = ~np.isnan(X) & ~np.isnan(x)[None, :]
    n = ok.sum(1)
    xm = np.where(ok, x[None, :], 0.0)
    Xm = np.where(ok, X, 0.0)
    sx = xm.sum(1); sy = Xm.sum(1); sxx = (xm ** 2).sum(1); syy = (Xm ** 2).sum(1); sxy = (xm * Xm).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (sxy - sx * sy / n) / np.sqrt((sxx - sx ** 2 / n) * (syy - sy ** 2 / n))
    r[n < minn] = np.nan
    return pd.Series(r, index=M.index)
