"""Shared paths and helpers for analysis/capn2-human-knockouts."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "capn2-human-knockouts"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
MANE = "ENST00000295006"
LOF = {"fs462": "1-223759329-G-GGAGC",      # c.1379_1382dup, p.Ser462AlafsTer44
       "splice": "1-223764208-G-A",          # c.1690+1G>A
       "fs592": "1-223769858-GCTGGGGCT-G"}   # c.1774_1781del, p.Leu592GlufsTer23
DUP = "1-223712873-C-CCACGGTAGGAAGCG"        # c.235_237+11dup at the end of exon 1 (called frameshift, no protein change)
MISSENSE = "1-223769884-T-C"                 # p.Leu600Pro


def load(name):
    with open(DL / name) as f:
        return json.load(f)


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / name
    df.to_csv(p, sep="\t", index=False)
    print(f"wrote {p} ({len(df)} rows)", flush=True)
