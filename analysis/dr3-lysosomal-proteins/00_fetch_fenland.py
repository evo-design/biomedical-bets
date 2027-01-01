"""Fetch the Fenland SomaScan v4 association of the DR3 tag SNP rs2187668 (chr6:32,605,884, GRCh37) with the aptamers of
the lysosome-pathway proteins (Pietzner et al. 2021), from the study's public look-up service at omicscience.org.

    python3 00_fetch_fenland.py <outdir>

Writes <outdir>/fenland_rs2187668.tsv (the service's columns, one row per aptamer). Every aptamer must answer; HTTP
errors are retried, then raised. Skips the file if it is already on disk.
"""
import json
import ssl
import sys
import time
import urllib.request
from pathlib import Path

OUT = Path(sys.argv[1])
APTAMERS = {"16057_6": "IGF2R", "6077_63": "ADA2", "5646_20": "RNASE6", "16913_8": "RNASET2", "8891_7": "CPVL",
            "3178_5": "CTSC"}
POS = 32605884
URL = "https://omicscience.org/apps/pgwas/processing/retr.php?m=range&chr=6&from={p}&to={p}&trait={t}&pma=1"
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
dest = OUT / "fenland_rs2187668.tsv"
if dest.exists() and dest.stat().st_size > 0:
    print(f"have {dest}")
    sys.exit(0)
js = fetch(URL.format(p=POS, t=",".join(APTAMERS)))
hdr, rows = js["header"], js["results"]
H = {h: i for i, h in enumerate(hdr)}
rows = [r for r in rows if r[H["rsid"]] == "rs2187668"]
got = {r[H["Somamer"]] for r in rows}
if got != set(APTAMERS):
    raise RuntimeError(f"aptamers missing from the look-up: {sorted(set(APTAMERS) - got)}")
rows.sort(key=lambda r: list(APTAMERS).index(r[H["Somamer"]]))
with open(str(dest) + ".part", "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in rows:
        fh.write("\t".join("" if v is None else str(v) for v in r) + "\n")
Path(str(dest) + ".part").rename(dest)
print(f"wrote {dest} ({len(rows)} rows)")
