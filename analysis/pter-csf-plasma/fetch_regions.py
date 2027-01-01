#!/usr/bin/env python3
"""Download one genomic region of a remote bgzip + tabix file (GWAS Catalog harmonised summary statistics, or a
1000 Genomes VCF) with HTTP range requests, without downloading the whole file.

    python3 fetch_regions.py gwas  OUTDIR CHROM START END GCST [GCST ...]
    python3 fetch_regions.py url   OUTFILE CHROM START END URL

The tabix index (.tbi) is read to find the compressed byte range of the region; only that range is downloaded and
decompressed, and rows outside START..END are dropped. For GWAS Catalog files the first line (column names) is kept
as the header; for a VCF every leading '#' line is kept. Existing non-empty outputs are kept (cached). Network errors
are retried a few times and then raised.
"""
import gzip
import struct
import sys
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

UA = {"User-Agent": "bb-region-fetch/0.1"}


def get(url, rng=None, tries=8):
    h = dict(UA)
    if rng:
        h["Range"] = f"bytes={rng[0]}-{rng[1]}"
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=300) as r:
                return r.read()
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            if k == tries - 1:
                raise
            print(f"  retry {k + 1} after {e!r}: {url} {rng}", file=sys.stderr, flush=True)
            time.sleep(10 * (k + 1))


def reg2bins(beg, end):
    end -= 1
    bins = [0]
    for shift, off in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)]:
        bins += list(range(off + (beg >> shift), off + (end >> shift) + 1))
    return bins


def parse_tbi(raw):
    d = gzip.decompress(raw)
    if d[:4] != b"TBI\x01":
        raise RuntimeError("not a tabix index")
    p = 4
    n_ref, fmt, cs, cb, ce, meta, skip, l_nm = struct.unpack("<8i", d[p:p + 32])
    p += 32
    names = [x.decode() for x in d[p:p + l_nm].split(b"\x00")[:-1]]
    p += l_nm
    refs = []
    for _ in range(n_ref):
        (n_bin,) = struct.unpack("<i", d[p:p + 4])
        p += 4
        bins = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack("<Ii", d[p:p + 8])
            p += 8
            bins[b] = [struct.unpack("<QQ", d[p + 16 * k:p + 16 * k + 16]) for k in range(n_chunk)]
            p += 16 * n_chunk
        (n_intv,) = struct.unpack("<i", d[p:p + 4])
        p += 4
        ioff = struct.unpack(f"<{n_intv}Q", d[p:p + 8 * n_intv])
        p += 8 * n_intv
        refs.append((bins, ioff))
    return names, refs, cs, cb


def bgzf_decompress(data):
    out, p = [], 0
    while p + 18 <= len(data):
        bsize = struct.unpack("<H", data[p + 16:p + 18])[0] + 1
        if p + bsize > len(data):
            break
        out.append(zlib.decompress(data[p:p + bsize], 31))
        p += bsize
    return b"".join(out)


def fetch(url, chrom, start, end, vcf):
    names, refs, cs, cb = parse_tbi(get(url + ".tbi"))
    if chrom not in names:
        raise RuntimeError(f"{url}: sequence {chrom} not in index (first names {names[:5]})")
    bins, ioff = refs[names.index(chrom)]
    chunks = [c for b in reg2bins(start - 1, end) for c in bins.get(b, [])]
    lin = (start - 1) >> 14
    minoff = ioff[lin] if lin < len(ioff) else 0
    chunks = [c for c in chunks if c[1] > minoff]
    if not chunks:
        raise RuntimeError(f"{url}: no index chunks for {chrom}:{start}-{end}")
    # merge overlapping chunks (in compressed-block units) and download each merged range separately, so that a
    # record spanning a long interval (a structural variant in a VCF) does not pull in the bytes between
    spans = []
    for cb_, ce_ in sorted(chunks):
        b0, b1 = cb_ >> 16, (ce_ >> 16) + 65536 + 100
        if spans and b0 <= spans[-1][1]:
            spans[-1][1] = max(spans[-1][1], b1)
            spans[-1][3] = max(spans[-1][3], ce_)
        else:
            spans.append([b0, b1, cb_, ce_])
    parts = []
    for b0, b1, cb_, ce_ in spans:
        data = bgzf_decompress(get(url, (b0, b1)))
        text = data[cb_ & 0xFFFF:].decode(errors="replace")
        parts.append(text.rsplit("\n", 1)[0])     # the last line runs past the downloaded range
    body = "\n".join(parts)
    # header: first line (GWAS Catalog) or all leading '#' lines (VCF)
    head = b""
    size = 1 << 16
    while True:
        head = bgzf_decompress(get(url, (0, size)))
        txt = head.decode(errors="replace")
        if not vcf or "\n#CHROM" in txt and txt.split("\n#CHROM", 1)[1].find("\n") >= 0:
            break
        size *= 4
        if size > 1 << 26:
            raise RuntimeError(f"{url}: VCF header not found in the first 64 MB")
    lines = txt.replace("\r", "").split("\n")
    header = [lines[0]] if not vcf else [x for x in lines[:next(i for i, x in enumerate(lines) if not x.startswith("#"))]]
    ncol = len(header[-1].split("\t"))
    rows = []
    for line in body.replace("\r", "").split("\n"):     # some source files use CRLF line ends; store LF
        f = line.split("\t")
        if len(f) < ncol or f[cs - 1] != chrom:
            continue
        try:
            pos = int(f[cb - 1])
        except ValueError:
            continue
        if start <= pos <= end:
            rows.append(line)
    rows = list(dict.fromkeys(rows))      # a line can appear in two merged ranges; keep the first copy, in order
    if not rows:
        raise RuntimeError(f"{url}: 0 rows in {chrom}:{start}-{end}")
    return header, rows


def gwas_url(gcst):
    n = int(gcst[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return (f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/"
            f"{gcst}/harmonised/{gcst}.h.tsv.gz")


def main():
    mode = sys.argv[1]
    if mode == "gwas":
        outdir, chrom, start, end = Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
        outdir.mkdir(parents=True, exist_ok=True)
        jobs = [(outdir / f"{g}.region.tsv", gwas_url(g), False) for g in sys.argv[6:]]
    elif mode == "url":
        out, chrom, start, end, url = Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
        out.parent.mkdir(parents=True, exist_ok=True)
        jobs = [(out, url, ".vcf" in url)]
    else:
        sys.exit(__doc__)
    for out, url, vcf in jobs:
        if out.exists() and out.stat().st_size > 0:
            print(f"have {out}")
            continue
        header, rows = fetch(url, chrom, start, end, vcf)
        tmp = out.with_suffix(out.suffix + ".tmp")
        tmp.write_text("\n".join(header + rows) + "\n")
        tmp.rename(out)
        print(f"{out.name}: {len(rows)} rows from {url}", flush=True)
        time.sleep(1)


if __name__ == "__main__":
    main()
