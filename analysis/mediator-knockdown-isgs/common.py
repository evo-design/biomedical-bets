"""Gene sets, symbol mapping and the robust z-score shared by every step.

ISG     46 symbols of interferon-stimulated genes (RIGI and its former symbol DDX58 both listed); each screen measures a
        subset (39 in X-Atlas/Orion HCT116, 10 in the K562 genome-wide pseudobulk, 6 in the essential-gene screens).
P53     15 p53 target genes, scored the same way as a comparison.
POS     positive controls: genes whose loss is known to switch on interferon signalling by itself (nucleic-acid
        sensing of self RNA or DNA), with former symbols (SKIV2L, TTC37) for screens that use them.
MEDIATOR  MED1 to MED31 (and MED12L, MED13L), CCNC, CDK8 and CDK19, after mapping former symbols to current ones.
TXN     other general transcription machinery: RNA polymerase II, Integrator, TFIID (TAFs), TFIIA to TFIIH, SPT
        factors, P-TEFb, NELF, ELL/AFF4, CAK and TBP.
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "mediator-knockdown-isgs" / "dl"
R = A / "results"
R.mkdir(exist_ok=True)

ISG = ("IFIT1 IFIT2 IFIT3 IFIT5 ISG15 ISG20 MX1 MX2 OAS1 OAS2 OAS3 OASL IFI6 IFI27 IFI35 IFI44 IFI44L IFIH1 RIGI DDX58 "
       "RSAD2 CMPK2 HERC5 HERC6 USP18 XAF1 BST2 STAT1 STAT2 IRF7 IRF9 PARP9 PARP14 DTX3L EPSTI1 SAMD9 SAMD9L PLSCR1 "
       "IFITM1 IFITM3 LGALS3BP TRIM22 SP110 DDX60 HELZ2 ZC3HAV1").split()
P53 = "CDKN1A MDM2 BBC3 GDF15 SESN1 SESN2 TP53I3 FAS ZMAT3 TNFRSF10B RRM2B DDB2 XPC AEN PHLDA3".split()
POS = ("ADAR TREX1 RNASEH2A RNASEH2B RNASEH2C SAMHD1 PNPT1 ATAD3A LSM11 POLA1 SKIC2 SKIC3 SKIV2L TTC37 USP18 "
       "SUPV3L1").split()
MEDRE = re.compile(r"^(MED\d+L?|CCNC|CDK8|CDK19)$")
MEDNAMED = re.compile(r"^MED\d+L?$")
TXN = re.compile(r"^(POLR2[A-L]|INTS\d+|TAF\d+[A-Z]?|GTF2[A-H]\d?|GTF2E\d|SUPT\d+H?|CDK9|CCNT1|NELF[A-E]|NELFCD|ELL|AFF4|"
                 r"CDK7|CCNH|MNAT1|ERCC[23]|TBP)$")


def hgnc_map():
    """Map former symbols to current HGNC symbols (only former symbols that point to a single current gene)."""
    with gzip.open(DL / "hgnc" / "hgnc_complete_set.txt.gz", "rt") as fh:
        h = pd.read_csv(fh, sep="\t", dtype=str, usecols=["symbol", "prev_symbol"])
    cur = set(h.symbol)
    prev = {}
    for s, p in zip(h.symbol, h.prev_symbol.fillna("")):
        for x in p.split("|"):
            if x:
                prev.setdefault(x, set()).add(s)
    prev = {k: next(iter(v)) for k, v in prev.items() if len(v) == 1}
    if len(cur) < 40000:
        raise SystemExit(f"HGNC table looks truncated: {len(cur)} symbols")
    return lambda x: x if x in cur else prev.get(x, x)


def rz(x, k=1.4826):
    """Robust z-score: (x - median) / (k * median absolute deviation), ignoring missing values."""
    x = np.asarray(x, dtype=float)
    med = np.nanmedian(x)
    mad = np.nanmedian(np.abs(x - med)) * k
    return (x - med) / mad
