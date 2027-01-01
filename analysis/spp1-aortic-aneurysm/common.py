"""Shared paths, constants, and helpers for analysis/spp1-aortic-aneurysm."""
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "spp1-aortic-aneurysm"
DL = DATA / SLUG / "dl"            # downloads and links made by fetch_data.sh
OT = DL / "opentargets_26.12"      # Open Targets Platform 26.12 parquet outputs
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

SPP1 = "ENSG00000118785"
GENES = {"ENSG00000118785": "SPP1", "ENSG00000152595": "MEPE", "ENSG00000029559": "IBSP", "ENSG00000152592": "DMP1"}
# rs1471401, 4:87,853,188 A>G on GRCh38 (4:88,774,340 on GRCh37). G is the SPP1-lowering allele.
RS = "rs1471401"
KEY38 = "4:87853188:A:G"
OTVAR = "4_87853188_A_G"
POS37 = 88774340
REGION38 = ("4", 87700000, 88250000)   # window for FinnGen, eQTL Catalogue, and colocalization


def load_json(p):
    with open(p) as f:
        return json.load(f)


def norm_p(z):
    """Two-sided normal p value for a z statistic."""
    return math.erfc(abs(z) / math.sqrt(2))


def write_tsv(df, name, **kw):
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / name
    if name.endswith(".gz"):
        kw.setdefault("compression", {"method": "gzip", "mtime": 0})   # byte-identical reruns
    df.to_csv(p, sep="\t", index=False, **kw)
    print(f"wrote {p} ({len(df)} rows)", flush=True)
    return p
