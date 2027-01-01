"""Read genomic windows from GWAS Catalog harmonised summary-statistics files by remote tabix.

    python -I fetch_rows.py REQUESTS.tsv OUTDIR [TABIX] [WORKERS]

REQUESTS.tsv has the columns accession, folder (the study's summary-statistics folder from the GWAS Catalog), chrom,
start, end. For each request the harmonised file <folder>/harmonised/<accession>.h.tsv.gz is read at chrom:start-end
with the tabix command (htslib reads the .tbi index and the needed blocks over HTTP), and OUTDIR/<accession>__<chrom>_
<start>_<end>.tsv receives the file's header line followed by the rows. Files that already exist and are non-empty are
kept, so a second run reads nothing. Each request is retried; a request that still fails stops the run with an error,
and a window without rows is reported as a warning."""
import concurrent.futures as cf
import csv
import subprocess
import sys
import tempfile
import time
import urllib.request
import zlib
from pathlib import Path

UA = "biomedical-bets-analysis/1.0 (python urllib)"


def schemes(url):
    base = url.split("://", 1)[1]
    return ["http://" + base, "https://" + base]


def header(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": "bytes=0-65535"})
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read()
    text = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data)
    line = text.split(b"\n", 1)[0].decode().lstrip("#").rstrip("\r")
    if "base_pair_location" not in line:
        raise RuntimeError(f"no header line in the first 64 kB of {url}")
    return line


def one(r, outdir, tabix):
    acc, chrom, start, end = r["accession"], r["chrom"], int(r["start"]), int(r["end"])
    dest = outdir / f"{acc}__{chrom}_{start}_{end}.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        return acc, "have"
    last = None
    for attempt in range(8):
        for url in schemes(f"{r['folder'].rstrip('/')}/harmonised/{acc}.h.tsv.gz"):
            try:
                hdr = header(url)
                with tempfile.TemporaryDirectory() as tmp:   # tabix caches the remote index in its working directory
                    res = subprocess.run([tabix, url, f"{chrom}:{start}-{end}"], cwd=tmp, capture_output=True,
                                         text=True, timeout=600)
                if res.returncode != 0:
                    raise RuntimeError(res.stderr.strip()[-300:])
                part = dest.with_suffix(".part")
                part.write_text(hdr + "\n" + res.stdout.replace("\r", ""))
                part.rename(dest)
                return acc, "rows" if res.stdout.strip() else "no rows"
            except Exception as e:  # noqa: BLE001  (retried, then raised below)
                last = f"{url}: {e}"
        print(f"WARN {acc} attempt {attempt + 1}: {last}", file=sys.stderr, flush=True)
        time.sleep(min(15 * (attempt + 1), 120))
    raise RuntimeError(f"{acc} failed after retries: {last}")


def main():
    req, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    tabix = sys.argv[3] if len(sys.argv) > 3 else "tabix"
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    outdir.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(req), delimiter="\t"))
    if not rows:
        raise SystemExit(f"no requests in {req}")
    counts = {}
    with cf.ThreadPoolExecutor(max_workers=workers) as ex:
        for acc, status in ex.map(lambda r: one(r, outdir, tabix), rows):
            counts[status] = counts.get(status, 0) + 1
            if status == "no rows":
                print(f"WARN {acc}: no rows in the requested window", file=sys.stderr, flush=True)
    print(f"rows: {len(rows)} requests: {counts}", flush=True)


if __name__ == "__main__":
    main()
