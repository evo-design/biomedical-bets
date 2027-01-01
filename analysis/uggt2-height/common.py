"""Shared constants and helpers for analysis/uggt2-height (imported by the numbered scripts)."""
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

SLUG = "uggt2-height"
DL = DATA / SLUG / "dl"
RES = HERE / "results"

GENE = "UGGT2"
ENSG = "ENSG00000102595"
CANONICAL = "ENST00000376747"   # Ensembl canonical transcript (ENSP00000365938, as annotated by Genebass)
GENE_SPAN = ("13", 95801580, 96053482)   # GRCh38
REGION = ("13", 94800000, 97060000)      # GRCh38, gene +/- about 1 Mb, for FinnGen and MVP region queries
HEIGHT = "continuous-50-both_sexes--irnt"
TOP = "13-95894596-G-A"        # rs143508056, p.Arg941Ter
TOP_RSID = "rs143508056"
MAX_AF = 0.01     # rare-variant cap (pLoF allelic series, synonymous control)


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
