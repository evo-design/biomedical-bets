"""Read records in a region from GWAS Catalog harmonized summary statistics by remote tabix.

    python 01_fetch_rows.py <requests.tsv> [n_workers]

requests.tsv has columns acc, set, chrom, start, end (GRCh38). For each accession the script downloads the tabix index
of the harmonized file once (DATA/kyat3-hmtb/dl/tbi/), reads the indexed blocks that cover the region by HTTP range
requests (pysam remote tabix), and writes every record in [start, end], with the file header, to
DATA/kyat3-hmtb/dl/rows/<acc>.tsv. A study with no record in the region gets a file holding only the header and the
line "#absent". Existing row files are kept, so the step can be re-run after a network failure.

A few harmonized files have no tabix index on the server (HTTP 404 for the .tbi). For those the whole harmonized file is
downloaded once to DATA/kyat3-hmtb/dl/full/ and the region is read from it.

If the environment variable BB_TBI_CACHE names one or more directories (separated by ":") that already hold indexes
downloaded from the same files (<acc>.h.tsv.gz.tbi), an index found there is linked instead of downloaded again.

The EBI FTP server refuses connections intermittently, so every request is retried with backoff over http and https.
Accessions that still fail are listed and the script exits with status 1 (nothing is silently skipped).
"""
import csv
import gzip
import os
import urllib.error
import random
import subprocess
import sys
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "kyat3-hmtb" / "dl"
TRIES = 14
CACHE = [Path(p) for p in os.environ.get("BB_TBI_CACHE", "").split(":") if p]


def base_urls(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    path = f"pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/harmonised/{acc}.h.tsv.gz"
    return [f"http://ftp.ebi.ac.uk/{path}", f"https://ftp.ebi.ac.uk/{path}"]


class NoIndex(Exception):
    pass


def backoff(i):
    time.sleep(min(300, 5 * 1.6 ** i) * (0.75 + 0.5 * random.random()))


def download(url_list, dest):
    tmp = dest.with_name(dest.name + f".part{os.getpid()}")
    for i in range(TRIES):
        url = url_list[i % len(url_list)]
        try:
            with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as fo:
                while True:
                    chunk = r.read(1 << 22)
                    if not chunk:
                        break
                    fo.write(chunk)
            tmp.rename(dest)
            return
        except urllib.error.HTTPError as e:
            if e.code == 404 and url.endswith(".tbi"):
                raise NoIndex(url)
            print(f"WARN download {url} attempt {i + 1}: {e}", flush=True)
            backoff(i)
        except Exception as e:
            print(f"WARN download {url} attempt {i + 1}: {e}", flush=True)
            backoff(i)
    raise RuntimeError(f"could not download {url_list[0]}")


def header(url):
    req = urllib.request.Request(url, headers={"Range": "bytes=0-65535"})
    with urllib.request.urlopen(req, timeout=120) as r:
        raw = r.read()
    line = zlib.decompressobj(31).decompress(raw).split(b"\n")[0].decode()
    if "base_pair_location" not in line:
        raise RuntimeError(f"unexpected header in {url}: {line[:200]}")
    return line.lstrip("#").split("\t")


def index_for(acc, urls):
    tbi = DL / "tbi" / f"{acc}.h.tsv.gz.tbi"
    if tbi.exists() and tbi.stat().st_size > 0:
        return tbi
    for c in CACHE:
        src = c / f"{acc}.h.tsv.gz.tbi"
        if src.exists() and src.stat().st_size > 0:
            os.symlink(src.resolve(), tbi)
            return tbi
    download([u + ".tbi" for u in urls], tbi)
    return tbi


def from_whole_file(acc, urls, chrom, start, end, out):
    """Region from a harmonized file that has no tabix index: download the file once, then filter it."""
    full = DL / "full" / f"{acc}.h.tsv.gz"
    full.parent.mkdir(parents=True, exist_ok=True)
    if not (full.exists() and full.stat().st_size > 0):
        # curl resumes interrupted transfers (-C -); the result must pass gzip -t before it is kept
        part = full.with_name(full.name + ".part")
        for i in range(TRIES):
            r = subprocess.run(["curl", "-fsSL", "--max-time", "3600", "-C", "-", "-o", str(part), urls[i % 2]])
            if r.returncode == 0 and subprocess.run(["gzip", "-t", str(part)]).returncode == 0:
                part.rename(full)
                break
            print(f"WARN whole-file download {acc} attempt {i + 1}: curl {r.returncode}", flush=True)
            backoff(i)
        else:
            raise RuntimeError(f"could not download {urls[0]}")
    n = 0
    tmp = out.with_name(out.name + ".part")
    with gzip.open(full, "rt") as f, open(tmp, "w") as fo:
        hdr = f.readline().rstrip("\n").lstrip("#").split("\t")
        ic, ip = hdr.index("chromosome"), hdr.index("base_pair_location")
        fo.write("\t".join(hdr) + "\n")
        for line in f:
            x = line.split("\t", ip + 1)
            if x[ic] in (chrom, "chr" + chrom) and x[ip].isdigit() and start <= int(x[ip]) <= end:
                fo.write(line)
                n += 1
        if n == 0:
            fo.write("#absent\n")
    tmp.rename(out)
    return acc, f"{n} record(s) from the whole file"


def fetch_one(acc, chrom, start, end):
    out = DL / "rows" / f"{acc}.tsv"
    if out.exists() and out.stat().st_size > 0:
        return acc, "have"
    urls = base_urls(acc)
    try:
        tbi = index_for(acc, urls)
    except NoIndex:
        return from_whole_file(acc, urls, chrom, start, end, out)
    last = None
    for i in range(TRIES):
        url = urls[i % len(urls)]
        try:
            hdr = header(url)
            tb = pysam.TabixFile(url, index=str(tbi))
            recs = []
            for c in (chrom, "chr" + chrom):
                if c in tb.contigs:
                    recs += [line.split("\t") for line in tb.fetch(c, start - 1, end)]
            tb.close()
            ipos = hdr.index("base_pair_location")
            recs = [r for r in recs if start <= int(r[ipos]) <= end]
            tmp = out.with_name(out.name + ".part")
            with open(tmp, "w") as fo:
                fo.write("\t".join(hdr) + "\n")
                for r in recs:
                    fo.write("\t".join(r) + "\n")
                if not recs:
                    fo.write("#absent\n")
            tmp.rename(out)
            return acc, f"{len(recs)} record(s)"
        except Exception as e:
            last = e
            print(f"WARN tabix {acc} attempt {i + 1}: {e}", flush=True)
            backoff(i)
    raise RuntimeError(f"{acc}: {last}")


def main():
    req = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    rows = list(csv.DictReader(open(req), delimiter="\t"))
    (DL / "rows").mkdir(parents=True, exist_ok=True)
    (DL / "tbi").mkdir(parents=True, exist_ok=True)
    todo = [r for r in rows if not (DL / "rows" / f"{r['acc']}.tsv").exists()]
    print(f"{len(rows)} accessions, {len(todo)} to fetch", flush=True)
    failed = []
    with ThreadPoolExecutor(workers) as ex:
        futs = {ex.submit(fetch_one, r["acc"], r["chrom"], int(r["start"]), int(r["end"])): r["acc"] for r in todo}
        for k, f in enumerate(as_completed(futs), 1):
            a = futs[f]
            try:
                print(k, *f.result(), flush=True)
            except Exception as e:
                print(f"FAILED {a}: {e}", flush=True)
                failed.append(a)
    if failed:
        print("failed accessions:", " ".join(sorted(failed)), flush=True)
        sys.exit(1)
    print("all rows present", flush=True)


if __name__ == "__main__":
    main()
