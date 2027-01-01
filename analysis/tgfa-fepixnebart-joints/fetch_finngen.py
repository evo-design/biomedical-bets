"""Fetch FinnGen R12 public summary statistics for the TGFA region (chr2:70,240,000-70,740,000, GRCh38) by remote tabix.

Usage: python3 fetch_finngen.py OUTDIR
Writes OUTDIR/finngen_R12_<ENDPOINT>_TGFA.tsv.gz with the FinnGen header (beta is for the ALT allele). Fails if a
region returns no rows.
"""
import gzip
import os
import sys
import tempfile
import time

import pysam

OUT = os.path.abspath(sys.argv[1])
os.makedirs(OUT, exist_ok=True)
BASE = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_%s.gz"
ENDPOINTS = ["M13_ARTHTROSIS_COX", "M13_ARTHROSIS_KNEE", "M13_ARTHROSIS"]
CHROM, START, END = "2", 70240000, 70740000
tmp = tempfile.mkdtemp(prefix="fg_tbi_")
os.chdir(tmp)  # pysam caches the remote index in the working directory
for ph in ENDPOINTS:
    url = BASE % ph
    last = None
    for attempt in range(6):
        try:
            tb = pysam.TabixFile(url, index=url + ".tbi")
            hdr = tb.header[-1] if tb.header else None
            rows = list(tb.fetch(CHROM, START, END))
            tb.close()
            break
        except Exception as ex:  # network flakiness: retry, then stop the run
            last = ex
            print("retry", ph, attempt, repr(ex), flush=True)
            time.sleep(10 * (attempt + 1))
    else:
        raise RuntimeError(f"failed {ph}: {last!r}")
    if not rows:
        raise RuntimeError(f"zero rows for {ph}")
    with gzip.open(os.path.join(OUT, f"finngen_R12_{ph}_TGFA.tsv.gz"), "wt") as f:
        if hdr:
            f.write(hdr + "\n")
        for r in rows:
            f.write(r + "\n")
    print(ph, len(rows), flush=True)
for x in os.listdir(tmp):
    os.remove(os.path.join(tmp, x))
os.rmdir(tmp)
