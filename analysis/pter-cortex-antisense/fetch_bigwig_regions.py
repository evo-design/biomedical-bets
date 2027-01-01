"""Download the PTER/C1QL3 window of ENCODE stranded RNA-seq signal tracks (bigWig) by HTTP range requests.

    python3 analysis/pter-cortex-antisense/fetch_bigwig_regions.py            # fetch what is missing
    CHECK_ONLY=1 python3 analysis/pter-cortex-antisense/fetch_bigwig_regions.py

For every plus- and minus-strand "signal of unique reads" bigWig listed in inputs/encode_short_tracks.tsv, the script
reads the file header, chromosome tree and R-tree index, fetches only the data blocks that overlap
chr10:16,484,000-16,522,000 (GRCh38) and writes the overlapping intervals to DATA/pter-cortex-antisense/encode_bw/<acc>.tsv
(columns start0, end0, value; zero-based half-open, clipped to the window). Files that already exist are kept.
A small reader is used instead of pyBigWig because remote opening with pyBigWig fails on this cluster.
"""
import os
import struct
import sys
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
OUT = DATA / "pter-cortex-antisense" / "encode_bw"
CHROM, LO0, HI0 = "chr10", 16_484_000 - 1, 16_522_000   # zero-based half-open window
UA = "research-data-client/1.0 (academic data check)"


class BW:
    def __init__(self, url):
        self.url = self._resolve(url)
        h = self.read(0, 64)
        magic, ver, nzoom, self.ctree, self.fdata, self.findex, fc, dfc, aso, tso, self.ubuf, _ = struct.unpack(
            "<IHHQQQHHQQIQ", h)
        if magic != 0x888FFC26:
            raise IOError(f"not a bigWig (magic {magic:x}) {url}")
        self.chroms = self._chrom_tree()

    def _resolve(self, url):
        for a in range(6):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": "bytes=0-0"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    return r.geturl()
            except Exception as e:  # network hiccup: retry, then fail loudly
                print("retry resolve", url, e, file=sys.stderr)
                time.sleep(5 * (a + 1))
        raise IOError("resolve failed " + url)

    def read(self, off, n):
        for a in range(6):
            try:
                req = urllib.request.Request(self.url, headers={"User-Agent": UA,
                                                                "Range": f"bytes={off}-{off + n - 1}"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    b = r.read()
                if len(b) != n:
                    raise IOError(f"short read {len(b)} of {n}")
                return b
            except Exception as e:
                print("retry read", off, n, e, file=sys.stderr)
                time.sleep(5 * (a + 1))
        raise IOError("read failed " + self.url)

    def _chrom_tree(self):
        magic, bs, ks, vs, ic, _ = struct.unpack("<IIIIQQ", self.read(self.ctree, 32))
        if magic != 0x78CA8C91:
            raise IOError("bad chromosome tree magic")
        out = {}

        def node(off):
            isleaf, _, cnt = struct.unpack("<BBH", self.read(off, 4))
            buf = self.read(off + 4, cnt * (ks + 8))
            for i in range(cnt):
                rec = buf[i * (ks + 8):(i + 1) * (ks + 8)]
                if isleaf:
                    cid, csz = struct.unpack("<II", rec[ks:])
                    out[rec[:ks].rstrip(b"\x00").decode()] = (cid, csz)
                else:
                    node(struct.unpack("<Q", rec[ks:])[0])
        node(self.ctree + 32)
        return out

    def _blocks(self, cid, s0, e0):
        res = []

        def ov(sc, sb, ec, eb):
            return (sc, sb) < (cid, e0) and (ec, eb) > (cid, s0)

        def node(off):
            isleaf, _, cnt = struct.unpack("<BBH", self.read(off, 4))
            if isleaf:
                buf = self.read(off + 4, cnt * 32)
                for i in range(cnt):
                    sc, sb, ec, eb, do, ds = struct.unpack("<IIIIQQ", buf[i * 32:(i + 1) * 32])
                    if ov(sc, sb, ec, eb):
                        res.append((do, ds))
            else:
                buf = self.read(off + 4, cnt * 24)
                for i in range(cnt):
                    sc, sb, ec, eb, co = struct.unpack("<IIIIQ", buf[i * 24:(i + 1) * 24])
                    if ov(sc, sb, ec, eb):
                        node(co)
        node(self.findex + 48)
        return res

    def intervals(self, chrom, s0, e0):
        cid = self.chroms[chrom][0]
        out = []
        for do, ds in self._blocks(cid, s0, e0):
            raw = self.read(do, ds)
            if self.ubuf > 0:
                raw = zlib.decompress(raw)
            c, st, en, step, span, typ, _, cnt = struct.unpack("<IIIIIBBH", raw[:24])
            if c != cid:
                continue
            p = 24
            for i in range(cnt):
                if typ == 1:
                    a, b, v = struct.unpack("<IIf", raw[p:p + 12]); p += 12
                elif typ == 2:
                    a, v = struct.unpack("<If", raw[p:p + 8]); p += 8; b = a + span
                elif typ == 3:
                    (v,) = struct.unpack("<f", raw[p:p + 4]); p += 4; a = st + i * step; b = a + span
                else:
                    raise IOError(f"unknown section type {typ}")
                lo, hi = max(a, s0), min(b, e0)
                if hi > lo and v == v:
                    out.append((lo, hi, v))
        return sorted(out)


def fetch(acc):
    dest = OUT / f"{acc}.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        return acc, "have"
    url = f"https://www.encodeproject.org/files/{acc}/@@download/{acc}.bigWig"
    iv = BW(url).intervals(CHROM, LO0, HI0)
    tmp = dest.with_suffix(".part")
    with open(tmp, "w") as f:
        f.write("start0\tend0\tvalue\n")
        for a, b, v in iv:
            f.write(f"{a}\t{b}\t{v!r}\n")
    os.replace(tmp, dest)
    if not iv:
        print(f"WARNING: {acc} has no signal in the window", file=sys.stderr)
    return acc, f"got {len(iv)} intervals"


def main():
    tr = pd.read_csv(A / "inputs" / "encode_short_tracks.tsv", sep="\t")
    accs = sorted(set(tr.plus_acc) | set(tr.minus_acc))
    if os.environ.get("CHECK_ONLY") == "1":
        acc = accs[0]
        BW(f"https://www.encodeproject.org/files/{acc}/@@download/{acc}.bigWig")
        print("ok   ENCODE bigWig range reads", acc)
        return
    OUT.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=int(os.environ.get("BW_THREADS", "6"))) as ex:
        for acc, msg in ex.map(fetch, accs):
            print(acc, msg, flush=True)
    missing = [a for a in accs if not (OUT / f"{a}.tsv").exists()]
    if missing:
        raise SystemExit(f"missing bigWig extracts: {missing}")
    print("bigWig extracts", len(accs))


if __name__ == "__main__":
    main()
