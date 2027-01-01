"""Fetch Fenland SomaScan v4 summary statistics for the CR2 aptamer (SeqId 15570-99; Pietzner et al. 2021) from the
study's public look-up service at omicscience.org, for the extended MHC and the CR2 cis window (GRCh37), in 200 kb
chunks with the least strict p-value filter the service allows (it returns only variants with P <= 0.05). Writes <outdir>/fenland_cr2_<region>.tsv.gz (one row per variant, the service's columns)
and skips regions already on disk. Every chunk must answer; HTTP errors are retried, then raised.

    python3 analysis/dr4-soluble-cd21/00_fetch_fenland.py data/dr4-soluble-cd21/fenland
"""
import gzip
import json
import ssl
import sys
import time
import urllib.request
from pathlib import Path

OUT = Path(sys.argv[1])
APTAMER = "15570_99"
REGIONS = {"mhc": (6, 28477797, 33448354), "cis": (1, 206627575, 208663240)}  # CR2 GRCh37 207,627,575-207,663,240 +/- 1 Mb
STEP = 200_000
URL = "https://omicscience.org/apps/pgwas/processing/retr.php?m=range&chr={c}&from={a}&to={b}&trait={t}&pma=1"
# The service's certificate chain is incomplete, so the chain is not verified (public, read-only data).
CTX = ssl.create_default_context()
CTX.check_hostname = False
CTX.verify_mode = ssl.CERT_NONE


def fetch(url):
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=300, context=CTX) as r:
                return json.loads(r.read().decode())
        except Exception as ex:  # network errors only; retried, then raised below
            print(f"retry {attempt + 1}: {url} ({ex!r})", file=sys.stderr, flush=True)
            time.sleep(10 * 2 ** attempt)
    raise RuntimeError(f"failed: {url}")


OUT.mkdir(parents=True, exist_ok=True)
for name, (c, lo, hi) in REGIONS.items():
    dest = OUT / f"fenland_cr2_{name}.tsv.gz"
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        continue
    header, rows, a = None, [], lo
    while a <= hi:
        b = min(a + STEP - 1, hi)
        js = fetch(URL.format(c=c, a=a, b=b, t=APTAMER))
        if header is None:
            header = js["header"]
        elif js["header"] != header:
            raise RuntimeError("header changed between chunks")
        rows += js["results"]
        print(f"{name} {c}:{a}-{b} rows {len(js['results'])}", flush=True)
        a = b + 1
        time.sleep(2)
    if not rows:
        raise RuntimeError(f"no rows for {name}")
    rows.sort(key=lambda r: (r[1], str(r[3])))
    tmp = dest.with_suffix(".part")
    with gzip.open(tmp, "wt") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join("" if v is None else str(v) for v in r) + "\n")
    tmp.rename(dest)
    print(f"wrote {dest} ({len(rows)} rows)")
