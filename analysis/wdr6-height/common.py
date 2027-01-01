"""Shared constants and helpers for analysis/wdr6-height (imported by the numbered scripts)."""
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "wdr6-height"
DL = DATA / SLUG / "dl"
RES = HERE / "results"

GENE = "WDR6"
ENSG = "ENSG00000178252"
MANE = "ENST00000608424"        # MANE Select (NM_018031.6), 1,121 residues
GB_CANONICAL = "ENST00000395474"  # Genebass annotation transcript (ENSP00000378857), 1,151 residues
REGION = ("3", 49006000, 49017000)   # GRCh38, WDR6 gene (49,007,062-49,015,953) with margins
HEIGHT = "continuous-50-both_sexes--irnt"
TRUNK_FFM = "continuous-23129-both_sexes--irnt"
FG_LOF = ["3-49008928-CTG-C", "3-49013040-A-G"]   # the two WDR6 variants in FinnGen's R12 LoF variant list

MAX_AF = 0.01     # rare-variant cap (pLoF allelic series, FinnGen missense)
MIN_AC = 3        # allele-count floor for the top-variant share and leave-top-out test


def z_from_p(beta, p):
    """Signed z from a two-sided P value and the sign of beta (P floored at 1e-300)."""
    p = np.clip(np.asarray(p, dtype=float), 1e-300, 1.0)
    return np.sign(beta) * stats.norm.isf(p / 2)


def ivw(beta, se):
    """Inverse-variance-weighted mean: beta, se, z, two-sided P."""
    beta, se = np.asarray(beta, float), np.asarray(se, float)
    w = 1 / se ** 2
    b = float((w * beta).sum() / w.sum())
    s = float(1 / np.sqrt(w.sum()))
    return b, s, b / s, float(2 * stats.norm.sf(abs(b / s)))


def fetch_json(url, dest, data=None, headers=None, tries=7):
    """Download url (POST if data is given) to dest unless it exists; return the parsed JSON. Errors propagate."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
    h.update(headers or {})
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
            with urllib.request.urlopen(req, timeout=600) as r:
                body = r.read()
            if body[:2] == b"\x1f\x8b":
                body = gzip.decompress(body)
            parsed = json.loads(body)
            break
        except Exception as e:  # retry transient network errors, then re-raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(5 * 2 ** k)
    dest.write_bytes(body)
    print(f"got  {dest}", flush=True)
    time.sleep(0.5)
    return parsed
