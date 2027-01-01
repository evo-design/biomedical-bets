"""Shared paths and helpers for analysis/ctsh-coronary-locus."""
import gzip
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "ctsh-coronary-locus"
DL = DATA / SLUG / "dl"          # downloads and links made by fetch_data.sh
OT = DL / "opentargets_26.12"    # Open Targets Platform 26.12 parquet outputs
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

OLINK = "UKB_PPP_EUR_CTSH_P09668_OID20113_v1"   # UK Biobank Pharma Proteomics Project, Olink Explore 3072
SOMA = "qts000035_qtd000584_sun_2018_aptamer_plasma_ctsh_8465_52_3__1"   # INTERVAL SomaScan, CTSH.8465.52.3
CHD = "FINNGEN_R12_I9_CHD"                     # FinnGen R12 coronary heart disease
COLOC_LEAD = "15_78853901_C_T"                  # rs7165139, the CTSH pQTL lead that colocalizes with CHD
CHR = "15"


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
