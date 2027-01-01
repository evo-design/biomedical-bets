"""Fetch step (called by fetch_data.sh): read small windows of GWAS Catalog harmonised summary statistics.

For every study in results/studies.tsv, the rows in two windows (ADH1A 4:99,280,100-99,280,300, which holds both
ADH1A alleles, and ADH1B 4:99,318,150-99,318,175) are read by remote tabix and cached as
DL/gwascat_rows/<accession>.tsv (header line, then rows). Two regional slices (lead +/- 250 kb) are cached under
DL/regions/. Files that exist are kept. One connection at a time, with a pause between requests; the first refusal or
server error stops the run with an error (no silent skipping). A study whose file is missing on the server (HTTP 404)
is reported and recorded in DL/gwascat_rows/missing.tsv.
"""
import csv
import sys
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, REGIONS, RES, WINDOWS, gwascat_url  # noqa: E402

PAUSE = 0.8
UA = "generic-research-client/1.0"


def call(fn, what, tries=5):
    """Run one request; refusals and server errors are retried with growing waits, then stop the run."""
    for t in range(1, tries + 1):
        time.sleep(PAUSE)
        try:
            return fn()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                raise
            err = f"HTTP {e.code}"
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as e:   # ValueError: failed remote seek
            err = repr(e)
        print(f"WARN {what}: {err} (attempt {t} of {tries})", flush=True)
        if t < tries:
            time.sleep(30 * t)
    raise SystemExit(f"STOP at {what}: {err}")


def get_tbi(acc):
    d = DL / "tbi"
    d.mkdir(parents=True, exist_ok=True)
    dest = d / f"{acc}.h.tsv.gz.tbi"
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = d / f"{acc}.part"

    def dl():
        req = urllib.request.Request(gwascat_url(acc) + ".tbi", headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as fo:
            fo.write(r.read())
    call(dl, f"index of {acc}")
    tmp.rename(dest)
    return dest


def header(acc):
    def h():
        req = urllib.request.Request(gwascat_url(acc), headers={"Range": "bytes=0-65535", "User-Agent": UA})
        with urllib.request.urlopen(req, timeout=120) as r:
            return r.read()
    raw = call(h, f"header of {acc}")
    line = zlib.decompressobj(31).decompress(raw).split(b"\n")[0].decode()
    if "base_pair_location" not in line and "hm_pos" not in line:
        raise SystemExit(f"unexpected header for {acc}: {line[:200]}")
    return line.lstrip("#").rstrip("\r")


def rows(acc, windows):
    tbi = get_tbi(acc)
    hdr = header(acc)
    out = []
    for ch, s, e in windows:
        def rd():
            tf = pysam.TabixFile(gwascat_url(acc), index=str(tbi))
            try:
                return list(tf.fetch(ch, s, e))
            finally:
                tf.close()
        out += call(rd, f"rows of {acc} at {ch}:{s}")
    return hdr, out


def save(dest, hdr, recs):
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".part")
    with open(tmp, "w") as fo:
        fo.write(hdr + "\n")
        for x in recs:
            fo.write(x + "\n")
    tmp.rename(dest)


def main():
    studies = list(csv.DictReader(open(RES / "studies.tsv"), delimiter="\t"))
    rowdir = DL / "gwascat_rows"
    rowdir.mkdir(parents=True, exist_ok=True)
    missing = []
    for r in studies:
        acc = r["acc"]
        dest = rowdir / f"{acc}.tsv"
        if dest.exists():
            continue
        try:
            hdr, recs = rows(acc, WINDOWS)
        except urllib.error.HTTPError:
            print(f"WARN {acc} ({r['trait']}): HTTP 404 on the server; recorded as missing", flush=True)
            missing.append(acc)
            continue
        save(dest, hdr, recs)
        if not recs:
            print(f"WARN {acc} ({r['trait']}): no rows in either window", flush=True)
        print(f"read {acc} ({len(recs)} rows)", flush=True)
    with open(rowdir / "missing.tsv", "w") as fo:
        fo.write("acc\n" + "".join(a + "\n" for a in sorted(missing)))
    for tag, acc, ch, s, e in REGIONS:
        dest = DL / "regions" / f"{tag}.tsv"
        if dest.exists():
            continue
        hdr, recs = rows(acc, [(ch, s, e)])
        if not recs:
            raise SystemExit(f"no rows in the region read for {acc}")
        save(dest, hdr, recs)
        print(f"read region {tag} ({len(recs)} rows)", flush=True)
    have = sum(1 for r in studies if (rowdir / f"{r['acc']}.tsv").exists())
    print(f"row files present for {have} of {len(studies)} studies; {len(missing)} missing on the server")


if __name__ == "__main__":
    main()
