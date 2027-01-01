"""Shared paths and helpers for analysis/cntn2-coloc-sign."""
import gzip
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "cntn2-coloc-sign"
DL = DATA / SLUG / "dl"          # downloads and links made by fetch_data.sh
OT = DL / "opentargets_26.12"    # Open Targets Platform 26.12 parquet outputs
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

CNTN2 = "UKB_PPP_EUR_CNTN2_Q02246_OID21426_v1"   # UK Biobank Pharma Proteomics Project, Olink, contactin-2
CVD = "FINNGEN_R12_I9_CVD_HARD"                   # FinnGen R12 hard cardiovascular disease
LEAD6 = "1_205074122_G_C"                          # rs1042831, the cis CNTN2 set ranked 6th that colocalizes with CVD_HARD
LEAD8 = "1_205271013_G_T"                          # rs1668868, the cis CNTN2 set ranked 8th that colocalizes with CVD_HARD
LEAD1 = "1_205043070_T_G"                          # rs2071533, the strongest CNTN2 pQTL
FLAG = "Reported and conditional effects have opposite signs"
CHR = "1"


def write_tsv(df, path):
    """Write a table sorted as given, with floats at 6 significant digits and no index."""
    path.parent.mkdir(parents=True, exist_ok=True)
    comp = {"method": "gzip", "mtime": 0} if path.suffix == ".gz" else None
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g", compression=comp)
    try:
        shown = path.relative_to(REPO)
    except ValueError:
        shown = path
    print(f"wrote {shown} ({len(df)} rows)", flush=True)


def norm_p(z):
    """Two-sided normal P value for a z statistic."""
    return math.erfc(abs(z) / math.sqrt(2))


def read_region(path):
    """Region extract written by fetch_data.sh: gzipped TSV with a header line (leading '#' removed)."""
    import pandas as pd
    with gzip.open(path, "rt") as f:
        df = pd.read_csv(f, sep="\t", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    if df.empty:
        raise RuntimeError(f"no rows in {path}")
    return df


def load_chain(path, chrom):
    """Aligned blocks of a UCSC liftOver chain for one target (GRCh38) chromosome, e.g. 'chr17'."""
    blocks = []
    with gzip.open(path, "rt") as fh:
        cur = None
        for line in fh:
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                cur = None
                if p[2] == chrom:
                    cur = {"t": int(p[5]), "q": int(p[10]), "qname": p[7], "qsize": int(p[8]), "qstrand": p[9]}
                continue
            if cur is None:
                continue
            size = int(p[0])
            blocks.append((cur["t"], cur["t"] + size, cur["q"], cur["qname"], cur["qsize"], cur["qstrand"]))
            if len(p) == 3:
                cur["t"] += size + int(p[1])
                cur["q"] += size + int(p[2])
    if not blocks:
        raise RuntimeError(f"no chain blocks for {chrom} in {path}")
    return blocks


def lift(blocks, pos1):
    """1-based GRCh38 position to (chromosome, 1-based GRCh37 position, strand), or (None, None, None)."""
    x = pos1 - 1
    for t0, t1, q0, qname, qsize, qstrand in blocks:
        if t0 <= x < t1:
            q = q0 + (x - t0)
            if qstrand == "-":
                q = qsize - q - 1
            return qname.replace("chr", ""), q + 1, qstrand
    return None, None, None
