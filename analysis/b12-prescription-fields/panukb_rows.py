"""Read the rows of a few variants from a remote Pan-UKB flat file (bgzipped, tabix-indexed) without downloading it.

    python3 -I panukb_rows.py URL DEST CHROM:POS [CHROM:POS ...]

For each position, the tabix linear index (16 kb windows) gives the compressed offset of the first record of the
window; BGZF blocks are fetched from there by HTTP range requests and decompressed until the scan passes the position.
Every row at the exact position (all alleles) is kept. DEST gets the file's header line and the rows, sorted. The
remote tabix command misses rows of some of these files for small regions, which is why this reader is used.
Fails loudly on any network error or if a position returns no row.
"""
import gzip
import struct
import sys
import time
import urllib.request
import zlib

UA = {"User-Agent": "biomedical-bets-fetch/1.0"}


def get(url, start=None, end=None, tries=6):
    h = dict(UA)
    if start is not None:
        h["Range"] = f"bytes={start}-{end}"
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=120) as r:
                if start is not None and r.status != 206:
                    raise RuntimeError(f"range request answered {r.status}: {url}")
                return r.read()
        except Exception as e:  # noqa: BLE001 - retried, then re-raised
            if k == tries - 1:
                raise
            print(f"  retry {k + 1} after {e}", file=sys.stderr)
            time.sleep(10 * (k + 1))


def linear_offset(tbi, chrom, pos):
    """Compressed offset of the BGZF block holding the first record of the 16 kb window containing pos."""
    f = gzip.decompress(tbi)
    if f[:4] != b"TBI\x01":
        raise ValueError("not a tabix index")
    i = 4
    n_ref = struct.unpack_from("<i", f, i)[0]; i += 4
    i += 24  # format, col_seq, col_beg, col_end, meta, skip
    l_nm = struct.unpack_from("<i", f, i)[0]; i += 4
    names = f[i:i + l_nm].rstrip(b"\x00").decode().split("\x00"); i += l_nm
    if len(names) != n_ref:
        raise ValueError("index names do not match n_ref")
    for name in names:
        n_bin = struct.unpack_from("<i", f, i)[0]; i += 4
        for _ in range(n_bin):
            i += 4  # bin
            n_chunk = struct.unpack_from("<i", f, i)[0]; i += 4
            i += 16 * n_chunk
        n_intv = struct.unpack_from("<i", f, i)[0]; i += 4
        ioff = struct.unpack_from(f"<{n_intv}Q", f, i); i += 8 * n_intv
        if name == chrom:
            w = (pos - 1) >> 14
            if w >= n_intv:
                raise ValueError(f"{chrom}:{pos} beyond the indexed range")
            return ioff[w] >> 16
    raise KeyError(chrom)


def header(url):
    raw = get(url, 0, 65535)
    d = zlib.decompressobj(31).decompress(raw)
    return d.split(b"\n")[0].decode()


def rows_at(url, coff, chrom, pos, ncol, step=262144):
    buf, text, start, hits = b"", b"", coff, []
    while True:
        data = get(url, start, start + step - 1)
        start += len(data)
        buf += data
        while len(buf) >= 18:
            bsize = struct.unpack_from("<H", buf, 16)[0] + 1
            if len(buf) < bsize:
                break
            text += zlib.decompress(buf[18:bsize - 8], -15)
            buf = buf[bsize:]
        lines = text.split(b"\n")
        text = lines[-1]
        done = False
        for ln in lines[:-1]:
            x = ln.decode().split("\t")
            if len(x) != ncol or not x[1].isdigit():
                continue          # the partial first line of a block
            if x[0] != chrom:
                if hits or start - coff > 4 * step:
                    done = True
                continue
            p = int(x[1])
            if p == pos:
                hits.append("\t".join(x))
            elif p > pos:
                done = True
                break
        if done or len(data) < step:
            return hits


def main():
    url, dest, targets = sys.argv[1], sys.argv[2], sys.argv[3:]
    tbi = get(url + ".tbi")
    head = header(url)
    ncol = len(head.split("\t"))
    out = []
    for t in targets:
        chrom, pos = t.split(":")
        hits = rows_at(url, linear_offset(tbi, chrom, int(pos)), chrom, int(pos), ncol)
        if not hits:
            raise SystemExit(f"no row at {t} in {url}")
        out += hits
    out = sorted(set(out), key=lambda r: (r.split("\t")[0], int(r.split("\t")[1]), r))
    with open(dest, "w") as fh:
        fh.write(head + "\n" + "\n".join(out) + "\n")
    print(f"  {len(out)} rows -> {dest}")


if __name__ == "__main__":
    main()
