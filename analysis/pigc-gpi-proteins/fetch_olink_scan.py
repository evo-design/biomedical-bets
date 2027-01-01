"""Read the rows at a few positions from every UK Biobank Olink harmonised file of Loya et al. 2025 (GWAS Catalog).

Every study of PubMed 39789286 listed in the GWAS Catalog study table (3,049 traits, of which about 2,900 are Olink
proteins) is read by remote tabix at the given single-base GRCh38 positions, together with the file's header line (the
first 64 kB of the file, decompressed). The output for each study is OUTDIR/<accession>.tsv: the header line, then the
rows at the positions in the order given (none for a position absent from the file). Files that already exist and are
non-empty are kept, so a second run reads nothing.

    python -I fetch_olink_scan.py STUDIES.tsv OUTDIR REGIONS [TABIX] [WORKERS]

REGIONS is a comma-separated list such as 16:376476-376476,16:374277-374277. The GWAS Catalog gives http:// study
folders; they are tried over https first and, if the server refuses https connections, over http. A study that still
fails after retries stops the run with an error."""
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
    return ["https://" + base, "http://" + base]


def header(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": "bytes=0-65535"})
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read()
    text = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data)
    line = text.split(b"\n", 1)[0].decode()
    if "base_pair_location" not in line:
        raise RuntimeError(f"no header line in the first 64 kB of {url}")
    return line


def one(acc, folder, outdir, regions, tabix):
    dest = outdir / f"{acc}.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        return acc, "have"
    last = None
    for attempt in range(12):
        for url in schemes(f"{folder.rstrip('/')}/harmonised/{acc}.h.tsv.gz"):
            try:
                hdr = header(url)
                with tempfile.TemporaryDirectory() as tmp:   # tabix caches the remote index in its working directory
                    res = subprocess.run([tabix, url] + regions, cwd=tmp, capture_output=True, text=True, timeout=600)
                if res.returncode != 0:
                    raise RuntimeError(res.stderr.strip()[-300:])
                part = dest.with_suffix(".part")
                part.write_text(hdr + "\n" + res.stdout)
                part.rename(dest)
                return acc, "rows" if res.stdout.strip() else "no row"
            except Exception as e:  # noqa: BLE001  (retried, then raised below)
                last = f"{url}: {e}"
        print(f"WARN {acc} attempt {attempt + 1}: {last}", file=sys.stderr, flush=True)
        time.sleep(min(20 * (attempt + 1), 180))
    raise RuntimeError(f"{acc} failed after retries: {last}")


def main():
    studies, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    regions = [r for r in sys.argv[3].split(",") if r]
    tabix = sys.argv[4] if len(sys.argv) > 4 else "tabix"
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 6
    outdir.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(studies), delimiter="\t"))   # read in the order listed
    if not rows:
        raise SystemExit(f"no studies in {studies}")
    counts = {}
    with cf.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(one, r["accession"], r["url"], outdir, regions, tabix) for r in rows]
        for i, f in enumerate(cf.as_completed(futs), 1):
            acc, status = f.result()
            counts[status] = counts.get(status, 0) + 1
            if status == "no row":
                print(f"WARN {acc}: no row at {regions}", file=sys.stderr, flush=True)
            if i % 250 == 0:
                print(f"{i} of {len(rows)} studies: {counts}", flush=True)
    print(f"olink scan: {len(rows)} studies: {counts}", flush=True)


if __name__ == "__main__":
    main()
