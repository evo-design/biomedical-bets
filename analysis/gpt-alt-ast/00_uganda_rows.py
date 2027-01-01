#!/usr/bin/env python3
"""Read the rows needed from one Uganda Genome Resource summary-statistics file by HTTP range requests.

    00_uganda_rows.py URL DEST

The files (GWAS Catalog GCST009047 for ALT and GCST009046 for AST; Gurdasani et al. 2019) are BGZF-compressed text,
2.4-2.8 GB each, without an index. Rows are sorted by the variant identifier (chr:pos:allele1:allele2) with ':'
ignored, so each target is found by a binary search over byte offsets: decompress the first BGZF block at or after an
offset, compare its first identifier with the target, narrow the range, then stream blocks until the identifiers pass
the target. The header line and every row whose identifier starts with "chr:pos:" are written to DEST (space
separated, as in the source file). A target with no row is written as "<chr:pos> NOT FOUND". DEST is kept if it
exists. Network errors are retried and then raised.
"""
import struct
import sys
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

# GRCh37 chr:pos of the rows to read (see fetch_data.sh for the variants)
TARGETS = ["8:145718940", "8:145732498", "22:44324727", "4:88213808", "7:87041333", "8:9183596", "12:121622563",
           "2:233520254"]
UA = {"User-Agent": "biomedical-bets-analysis/1.0"}

url, dest = sys.argv[1], Path(sys.argv[2])
if dest.exists() and dest.stat().st_size > 0:
    print(f"have {dest}")
    sys.exit(0)


def rng(a, b):
    last = None
    for att in range(10):
        try:
            req = urllib.request.Request(url, headers=dict(UA, Range=f"bytes={a}-{b}"))
            with urllib.request.urlopen(req, timeout=90) as r:
                return r.read()
        except (urllib.error.URLError, ConnectionError, TimeoutError) as e:
            last = e
            time.sleep(3 * (att + 1))
    raise RuntimeError(f"range {a}-{b} of {url} failed after retries: {last}")


def size():
    for att in range(10):
        try:
            req = urllib.request.Request(url, method="HEAD", headers=UA)
            with urllib.request.urlopen(req, timeout=90) as r:
                return int(r.headers["Content-Length"])
        except (urllib.error.URLError, ConnectionError, TimeoutError):
            time.sleep(3 * (att + 1))
    raise RuntimeError(f"HEAD failed for {url}")


def next_block(off):
    """Return (offset, size, inflated bytes) of the first BGZF block starting at or after off."""
    buf = rng(off, off + 140000)
    i = 0
    while True:
        j = buf.find(b"\x1f\x8b\x08\x04", i)
        if j < 0 or j + 18 > len(buf):
            raise RuntimeError(f"no BGZF header near offset {off}")
        xlen = struct.unpack("<H", buf[j + 10:j + 12])[0]
        if buf[j + 12:j + 14] == b"BC":
            bsize = struct.unpack("<H", buf[j + 16:j + 18])[0] + 1
            blk = buf[j:j + bsize]
            if len(blk) < bsize:
                blk = rng(off + j, off + j + bsize - 1)
            try:
                data = zlib.decompress(blk[12 + xlen:], -15)
            except zlib.error:
                i = j + 1
                continue
            return off + j, bsize, data
        i = j + 1


def skey(k):
    return k.replace(":", "")


def first_key(off):
    bo, _, data = next_block(off)
    return bo, data.split(b"\n")[1].split()[0].decode()  # line 0 may be partial


S = size()
_, _, d0 = next_block(0)
res = [d0.split(b"\n")[0].decode()]
for t in TARGETS:
    tk = skey(t + ":")
    lo, hi = 0, S
    while hi - lo > 300_000:
        mid = (lo + hi) // 2
        _, k = first_key(mid)
        if skey(k) < tk:
            lo = mid
        else:
            hi = mid
    bo, bs, data = next_block(lo)
    carry = data.split(b"\n", 1)[1] if lo > 0 else data.split(b"\n", 1)[1]
    off = bo + bs
    found, passed, nblocks = [], False, 0
    while not passed and nblocks < 5000:
        bo2, bs2, d2 = next_block(off)
        off = bo2 + bs2
        nblocks += 1
        lines = (carry + d2).split(b"\n")
        carry = lines[-1]
        for ln in lines[:-1]:
            if not ln:
                continue
            k = ln.split()[0].decode()
            if k.startswith(t + ":"):
                found.append(ln.decode())
            elif skey(k) > tk + "~":
                passed = True
                break
        if not d2:
            break
    if found:
        res += found
        print(f"{t}: {len(found)} row(s)", file=sys.stderr)
    else:
        res.append(f"{t} NOT FOUND")
        print(f"WARNING: {t} NOT FOUND in {url}", file=sys.stderr)
dest.parent.mkdir(parents=True, exist_ok=True)
tmp = dest.with_suffix(".part")
tmp.write_text("\n".join(res) + "\n")
tmp.rename(dest)
print(f"wrote {dest}")
