"""Fetch Snaptron junction records for the EBF3 exon 8 donors and the two control loci (cached).

For each locus, every junction whose start equals the shared acceptor-side anchor is requested from Snaptron
(either=1), in GTEx v8 (gtexv2) and in recount3's human Sequence Read Archive compilation (srav3h). Existing files
are kept. HTTP errors stop the script.
"""
import os
import time
import urllib.request

from common import SNAP, LOCI

BASE = "https://snaptron.cs.jhu.edu"
UA = "research-client/1.0 (generic)"
REGION = {"EBF3": "chr10:129867913-129867913", "EBF3_e7ctrl": "chr10:129873597-129873597",
          "WT1": "chr11:32389180-32389180"}


def get(url, path, tries=3):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=900) as r, open(str(path) + ".part", "wb") as o:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    o.write(b)
            os.replace(str(path) + ".part", path)
            return
        except Exception as e:  # retried, then raised
            print(f"WARN attempt {k + 1} failed for {url}: {e}", flush=True)
            time.sleep(30 * (k + 1))
    raise RuntimeError(f"failed after {tries} tries: {url}")


SNAP.mkdir(parents=True, exist_ok=True)
for db in ("gtexv2", "srav3h"):
    for locus, L in LOCI.items():
        p = SNAP / f"{L['file']}.{db}.snap"
        if p.exists() and p.stat().st_size > 0:
            print("have", p)
            continue
        url = f"{BASE}/{db}/snaptron?regions={REGION[locus]}&either=1"
        print("fetch", url, flush=True)
        get(url, p)
        head = open(p).readline()
        if not head.startswith("DataSource"):
            raise SystemExit(f"unexpected Snaptron response in {p}: {head[:200]}")
        time.sleep(2)
