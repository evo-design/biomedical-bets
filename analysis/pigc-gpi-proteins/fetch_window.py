"""Read one window of a GWAS Catalog harmonised summary-statistics file from the GWAS Catalog FTP server.

Some deposited files (AGES-Reykjavik among them) are plain gzip (not BGZF, no tabix index), so remote tabix cannot
seek in them. This script works for either kind: it reads the file in sequential 8 MB HTTP byte ranges (each range
retried on failure), decompresses incrementally, keeps the rows whose 'chromosome'/'base_pair_location' fall in the
window, and stops once the file's sort order has passed the window (chromosome 1 comes first, so only the start of
the file is read). The output is the file's own header line plus those rows.

    python -I fetch_window.py STUDY_URL OUT.tsv [CHR:LO-HI]      # default window 1:172441500-172449500 (PIGC)

STUDY_URL is the study folder given by the GWAS Catalog REST API (full_summary_stats); the harmonised file is found in
its harmonised/ subfolder. Fails loudly if a range cannot be read after retries or no row falls in the window."""
import re
import sys
import time
import urllib.request
import zlib
from pathlib import Path

UA = "biomedical-bets-analysis/1.0 (python urllib)"
CH = 8 * 1024 * 1024


def req(url, start=None, end=None, tries=12):
    last = None
    for i in range(tries):
        h = {"User-Agent": UA}
        if start is not None:
            h["Range"] = f"bytes={start}-{end}"
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=180) as r:
                data = r.read()
                if start is not None and r.status != 206:
                    raise RuntimeError(f"server ignored Range (status {r.status})")
                total = r.headers.get("Content-Range", "").split("/")[-1]
                if start is not None and len(data) != end - start + 1 and total != str(start + len(data)):
                    raise RuntimeError(f"short range read {len(data)} of {end - start + 1}")
                return data, r.headers
        except Exception as e:
            last = e
            print(f"WARN {url.split('/')[-1]} [{start}-{end}] try {i + 1}: {e}", file=sys.stderr, flush=True)
            time.sleep(min(15 * (i + 1), 120))
    raise RuntimeError(f"request failed {url} [{start}-{end}]: {last}")


def harmonised_url(base):
    """The harmonised file in the study folder, over https or, if the server refuses https connections, over http
    (the GWAS Catalog lists the folders with http:// URLs)."""
    last = None
    for scheme in ("https://", "http://"):
        folder = scheme + base.split("://", 1)[1].rstrip("/") + "/harmonised/"
        try:
            html = req(folder, tries=2)[0].decode()
        except RuntimeError as e:
            last = e
            continue
        files = sorted(set(re.findall(r'href="([^"/]+\.h\.tsv\.gz)"', html)))
        if len(files) > 1:
            files = [x for x in files if x.startswith("GCST")]
        if len(files) != 1:
            raise RuntimeError(f"expected one harmonised file in {folder}, found {files}")
        return folder + files[0]
    raise RuntimeError(f"study folder unreachable over https and http: {base}: {last}")


def scan(url, chrom, lo, hi):
    d = zlib.decompressobj(16 + zlib.MAX_WBITS)
    off, carry, header, rows, seen, passed, size = 0, b"", None, [], [], False, None
    while not passed:
        if size is not None and off >= size:
            break
        end = off + CH - 1 if size is None else min(off + CH - 1, size - 1)
        data, hd = req(url, off, end)
        if size is None:
            size = int(hd["Content-Range"].split("/")[-1])
        off += len(data)
        buf = b""
        while data:
            buf += d.decompress(data)
            if d.unused_data:                      # concatenated gzip members
                data = d.unused_data
                d = zlib.decompressobj(16 + zlib.MAX_WBITS)
            else:
                data = b""
        lines = (carry + buf).split(b"\n")
        carry = lines.pop()
        for raw in lines:
            p = raw.decode(errors="replace").split("\t")
            if header is None:
                header = p
                ci, cp = header.index("chromosome"), header.index("base_pair_location")
                continue
            c = p[ci]
            if not seen or seen[-1] != c:
                seen.append(c)
            if c == chrom:
                pos = int(p[cp]) if p[cp].isdigit() else -1
                if lo <= pos <= hi:
                    rows.append(p)
                if pos > hi:
                    passed = True
                    break
            elif chrom in seen:
                passed = True
                break
    return header, rows


def main():
    url, out = sys.argv[1], Path(sys.argv[2])
    win = sys.argv[3] if len(sys.argv) > 3 else "1:172441500-172449500"
    chrom, r = win.split(":")
    lo, hi = (int(x) for x in r.split("-"))
    hurl = harmonised_url(url)
    header, rows = scan(hurl, chrom, lo, hi)
    if not rows:
        raise SystemExit(f"no rows in {win} for {hurl}")
    tmp = out.with_suffix(".part")
    with open(tmp, "w") as f:
        f.write("\t".join(header) + "\n")
        for p in rows:
            f.write("\t".join(p) + "\n")
    tmp.rename(out)
    print(f"{out.name}: {len(rows)} rows from {hurl}")


if __name__ == "__main__":
    main()
