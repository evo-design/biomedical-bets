"""Read genomic windows from GWAS Catalog harmonized summary statistics over HTTP (remote tabix, pure Python).

    python -I fetch_regions.py REGIONS.tsv OUT_DIR

REGIONS.tsv columns: acc, chrom, start, end (further columns are ignored). For each row, the lines of the harmonised file
{acc}.h.tsv.gz with start <= base_pair_location <= end are written, below the file's header line, to
OUT_DIR/rows/{acc}__{chrom}_{start}_{end}.tsv. Windows already on disk are kept. The tabix index of each file is
downloaded once to OUT_DIR/tbi/. Requests are sequential over one connection with a short pause; any HTTP error stops
the run (an accession without a harmonised file is a hard error, since every listed window is used downstream).
"""
import gzip
import io
import struct
import sys
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

import pandas as pd

UA = "biomedical-bets-analysis/1.0 (python urllib)"


def base_url(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return (f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/"
            f"harmonised/{acc}.h.tsv.gz")


def get(url, rng=None, tries=5):
    last = None
    for i in range(tries):
        time.sleep(0.6)
        try:
            hdr = {"User-Agent": UA}
            if rng:
                hdr["Range"] = f"bytes={rng[0]}-{rng[1]}"
            with urllib.request.urlopen(urllib.request.Request(url, headers=hdr), timeout=120) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                raise RuntimeError(f"not found (no harmonized tabix file?): {url}") from e
            last = e
            print(f"WARN {url} {rng}: {e!r}; retry {i + 1}", file=sys.stderr, flush=True)
            time.sleep(15 * (i + 1))
        except Exception as e:  # network errors are retried a few times, then raised
            last = e
            print(f"WARN {url} {rng}: {e!r}; retry {i + 1}", file=sys.stderr, flush=True)
            time.sleep(15 * (i + 1))
    raise RuntimeError(f"request failed: {url} {rng}: {last!r}")


def parse_tbi(data):
    b = io.BytesIO(gzip.decompress(data))
    if b.read(4) != b"TBI\x01":
        raise RuntimeError("bad tabix index")
    n_ref, _fmt, _cs, _cb, _ce, _meta, _skip, l_nm = struct.unpack("<8i", b.read(32))
    names = b.read(l_nm).split(b"\x00")[:n_ref]
    idx = {}
    for k in range(n_ref):
        n_bin, = struct.unpack("<i", b.read(4))
        for _ in range(n_bin):
            _bin, n_chunk = struct.unpack("<Ii", b.read(8))
            b.read(16 * n_chunk)
        n_intv, = struct.unpack("<i", b.read(4))
        idx[names[k].decode()] = struct.unpack(f"<{n_intv}Q", b.read(8 * n_intv)) if n_intv else ()
    return idx


def bgzf_blocks(buf):
    off = 0
    while off + 18 <= len(buf):
        if buf[off:off + 4] != b"\x1f\x8b\x08\x04":
            raise RuntimeError("not a BGZF block")
        size = struct.unpack("<H", buf[off + 16:off + 18])[0] + 1
        if off + size > len(buf):
            return
        yield zlib.decompress(buf[off:off + size], 31)
        off += size


def read_window(url, ioff, chrom, start, end):
    if not ioff:
        raise RuntimeError(f"no index entries for chromosome {chrom}")
    w = min((start - 1) >> 14, len(ioff) - 1)
    voff = ioff[w]
    while voff == 0 and w > 0:
        w -= 1
        voff = ioff[w]
    coff, uoff = voff >> 16, voff & 0xFFFF
    size = 262144
    for _ in range(8):
        text = b""
        for k, blk in enumerate(bgzf_blocks(get(url, (coff, coff + size - 1)))):
            text += blk[uoff:] if k == 0 else blk
        lines = text.split(b"\n")
        if not text.endswith(b"\n"):
            lines = lines[:-1]
        hits, done, seen = [], False, False
        for ln in lines:
            if not ln:
                continue
            f = ln.split(b"\t", 2)
            if f[0].decode() != chrom:
                if seen:
                    done = True
                    break
                continue
            seen = True
            p = int(f[1])
            if p > end:
                done = True
                break
            if p >= start:
                hits.append(ln.decode().rstrip("\r"))
        if done:
            return hits
        size *= 2
    raise RuntimeError(f"could not reach the end of {chrom}:{start}-{end}")


def main():
    reg = pd.read_csv(sys.argv[1], sep="\t", dtype={"chrom": str})
    out = Path(sys.argv[2])
    (out / "rows").mkdir(parents=True, exist_ok=True)
    (out / "tbi").mkdir(parents=True, exist_ok=True)
    for acc, sub in reg.groupby("acc", sort=True):
        todo = [r for r in sub.itertuples()
                if not (out / "rows" / f"{acc}__{r.chrom}_{r.start}_{r.end}.tsv").is_file()
                or (out / "rows" / f"{acc}__{r.chrom}_{r.start}_{r.end}.tsv").stat().st_size == 0]
        if not todo:
            continue
        url = base_url(acc)
        tbi = out / "tbi" / f"{acc}.h.tsv.gz.tbi"
        if not (tbi.is_file() and tbi.stat().st_size > 0):
            tmp = tbi.with_name(tbi.name + ".part")
            tmp.write_bytes(get(url + ".tbi"))
            tmp.rename(tbi)
        idx = parse_tbi(tbi.read_bytes())
        header = zlib.decompressobj(31).decompress(get(url, (0, 65535))).split(b"\n")[0].decode().lstrip("#").rstrip("\r")
        if "base_pair_location" not in header:
            raise RuntimeError(f"unexpected header in {acc}: {header[:200]}")
        for r in todo:
            hits = read_window(url, idx.get(str(r.chrom), ()), str(r.chrom), int(r.start), int(r.end))
            if not hits:
                print(f"WARNING: no rows in {acc} {r.chrom}:{r.start}-{r.end}", file=sys.stderr, flush=True)
            dest = out / "rows" / f"{acc}__{r.chrom}_{r.start}_{r.end}.tsv"
            tmp = dest.with_name(dest.name + ".tmp")
            tmp.write_text(header + "\n" + "\n".join(hits) + ("\n" if hits else ""))
            tmp.rename(dest)
            print(f"{acc} {r.chrom}:{r.start}-{r.end}: {len(hits)} rows", flush=True)


if __name__ == "__main__":
    main()
