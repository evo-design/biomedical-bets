"""Read the row for rs10774021 (chr12:240,132, GRCh38) from GWAS Catalog harmonised summary statistics by remote tabix,
one file at a time with a pause (outputs are skipped when present). Usage: 00_fetch_gwas.py ACC [ACC ...]"""
import os
import sys
import tempfile
import time
import urllib.request
import zlib

import pysam

from common import DL

CHROM, POS = "12", 240132
OUT = DL / "gwas"
OUT.mkdir(parents=True, exist_ok=True)


def base(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return ("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
            f"GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/harmonised/{acc}.h.tsv.gz")


for acc in sys.argv[1:]:
    out = OUT / f"{acc}_{CHROM}_{POS}.tsv"
    if out.exists() and out.stat().st_size > 0:
        print("have", out)
        continue
    url = base(acc)
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)                       # htslib may write the index next to the working directory
        time.sleep(0.6)
        tbi = os.path.join(tmp, acc + ".h.tsv.gz.tbi")
        open(tbi, "wb").write(urllib.request.urlopen(url + ".tbi", timeout=120).read())
        time.sleep(0.6)
        req = urllib.request.Request(url, headers={"Range": "bytes=0-65535"})
        hdr = zlib.decompressobj(31).decompress(urllib.request.urlopen(req, timeout=120).read()).decode().split("\n")[0]
        tf = pysam.TabixFile(url, index=tbi)
        hits = list(tf.fetch(CHROM, POS - 1, POS))
        tf.close()
    if not hits:
        raise SystemExit(f"no row at {CHROM}:{POS} in {acc}")
    with open(out, "w") as f:
        f.write(hdr + "\n" + "\n".join(hits) + "\n")
    print("ok", acc, len(hits))
