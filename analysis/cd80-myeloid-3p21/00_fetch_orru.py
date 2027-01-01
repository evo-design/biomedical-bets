"""Read small windows of the Orru et al. 2020 immune-cell trait summary statistics from the GWAS Catalog FTP.

The GRCh37 files (GCSTxxxxxxxx_buildGRCh37.tsv.gz) are block-gzipped and sorted by chromosome and position but have
no tabix index, so each window is found by binary search over HTTP range requests and then read block by block.
Only the rows inside each window are stored. Requests go out one at a time, at least 0.6 s apart.

usage: python3 00_fetch_orru.py <traits.tsv> <outdir> <chrom> <start> <end> <tag>
traits.tsv: a tab-separated table with a header that includes the columns acc and trait (results/orru_traits.tsv,
written by 00_orru_traits.py); chrom, start, end: the GRCh37 window (1-based, inclusive); tag: a name for the window.
Writes <outdir>/<acc>__<tag>.tsv (the file's header line plus the rows in the window). Existing files are kept.
"""
import csv
import os
import sys
import time
import zlib
import urllib.error
import urllib.request

UA = {"User-Agent": "generic-research-client/1.0 (python-urllib)"}
CHUNK = 196608
BASE = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
_last = [0.0]


def url_of(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return f"{BASE}/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/{acc}_buildGRCh37.tsv.gz"


def _request(url, headers, method="GET"):
    """One HTTP request, paced; up to 10 attempts with growing waits (30 s to 5 min), then the error propagates."""
    for attempt in range(10):
        dt = time.time() - _last[0]
        if dt < 0.6:
            time.sleep(0.6 - dt)
        _last[0] = time.time()
        try:
            req = urllib.request.Request(url, headers=dict(UA, **headers), method=method)
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.headers, r.read()
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            if attempt == 9:
                raise
            wait = min(30 * (attempt + 1), 300)
            print(f"WARNING: {type(e).__name__} {e} for {url}; retrying in {wait} s", flush=True)
            time.sleep(wait)


def rng(url, a, b):
    return _request(url, {"Range": f"bytes={a}-{b}"})[1]


def size(url):
    return int(_request(url, {}, method="HEAD")[0]["Content-Length"])


def blocks(buf):
    """Yield (offset, block size, text) for each complete BGZF block in buf."""
    i = buf.find(b"\x1f\x8b\x08\x04")
    while i != -1 and i + 18 <= len(buf):
        if buf[i + 12:i + 14] != b"BC":
            i = buf.find(b"\x1f\x8b\x08\x04", i + 1)
            continue
        bsize = int.from_bytes(buf[i + 16:i + 18], "little") + 1
        if i + bsize > len(buf):
            return
        try:
            txt = zlib.decompress(buf[i + 18:i + bsize - 8], -15).decode("utf-8", "replace")
        except zlib.error:
            i = buf.find(b"\x1f\x8b\x08\x04", i + 1)
            continue
        yield i, bsize, txt
        i += bsize


def ckey(c):
    c = c.replace("chr", "")
    return int(c) if c.isdigit() else {"X": 23, "Y": 24, "MT": 25, "M": 25}.get(c, 99)


def first_key(url, off):
    text = ""
    for _, _, t in blocks(rng(url, off, off + CHUNK - 1)):
        text += t
        if text.count("\n") >= 3:
            break
    for line in text.split("\n")[1:]:      # the first line may be partial
        f = line.split("\t")
        if len(f) > 2 and f[1].isdigit():
            return (ckey(f[0]), int(f[1]))
    return None


def fetch(url, chrom, start, end):
    S = size(url)
    header = next(blocks(rng(url, 0, CHUNK - 1)))[2].split("\n")[0]
    lo_t, hi_t = (ckey(chrom), start), (ckey(chrom), end)
    lo, hi = 0, S
    while hi - lo > 4 * CHUNK:
        mid = (lo + hi) // 2
        k = first_key(url, mid)
        if k is None or k >= lo_t:
            hi = mid
        else:
            lo = mid
    rows, off, carry, first, done = [], lo, "", True, False
    while not done and off < S:
        buf = rng(url, off, min(S, off + CHUNK) - 1)
        consumed = 0
        for i, bs, t in blocks(buf):
            consumed = i + bs
            parts = (carry + t).split("\n")
            carry = parts[-1]
            body = parts[:-1]
            if first:
                body, first = body[1:], False
            for line in body:
                f = line.split("\t")
                if len(f) < 3 or not f[1].isdigit():
                    continue
                k = (ckey(f[0]), int(f[1]))
                if k > hi_t:
                    done = True
                    break
                if k >= lo_t:
                    rows.append(line)
            if done:
                break
        if consumed == 0:
            raise RuntimeError(f"no complete BGZF block at offset {off} of {url}")
        off += consumed
    return header, rows


def main():
    traits, outdir, chrom, start, end, tag = sys.argv[1:7]
    os.makedirs(outdir, exist_ok=True)
    with open(traits, newline="") as fh:
        rows_in = list(csv.DictReader(fh, delimiter="\t"))
    if not rows_in:
        raise RuntimeError(f"no traits in {traits}")
    for t in rows_in:
        acc, trait = t["acc"], t["trait"]
        out = os.path.join(outdir, f"{acc}__{tag}.tsv")
        if os.path.exists(out) and os.path.getsize(out) > 0:
            continue
        header, rows = fetch(url_of(acc), chrom, int(start), int(end))
        if not rows:
            raise RuntimeError(f"0 rows for {acc} ({trait}) in {chrom}:{start}-{end}")
        with open(out + ".part", "w") as f:
            f.write(header + "\n" + "".join(r + "\n" for r in rows))
        os.rename(out + ".part", out)
        print(f"{acc}\t{trait}\t{tag}\t{len(rows)} rows", flush=True)


if __name__ == "__main__":
    main()
