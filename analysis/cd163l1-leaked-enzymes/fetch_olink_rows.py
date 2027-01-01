"""Read the rows at two CD163L1 positions from every UK Biobank Olink harmonised file of Loya et al. 2025.

Positions (GRCh38): chr12:7,396,413 (rs4072797, the CD163L1 Asp588Asn missense) and chr12:7,407,872 (rs76502535,
an intronic variant in complete linkage disequilibrium with it). The study of each named protein (trait "<NAME>
protein levels" of PubMed 39789286 in the GWAS Catalog study table) is read by remote tabix at both positions,
together with the file's header line (the first 64 kB of the file, decompressed). The output for each study is
$OUT/<accession>.tsv: the header line plus the rows at the positions. Files that already exist and are non-empty are
kept, so a second run reads nothing.

    python -I fetch_olink_rows.py STUDIES.tsv OUTDIR TABIX WORKERS PROTEIN [PROTEIN ...]

The GWAS Catalog gives http:// study folders. They are tried over https first and, if the server refuses https
connections, over http. A study that still fails after retries stops the run with an error."""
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
REGIONS = ["12:7396413-7396413", "12:7407872-7407872"]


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


def one(acc, folder, outdir, tabix):
    dest = outdir / f"{acc}.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        return acc, "have"
    last = None
    for attempt in range(8):
        for url in schemes(f"{folder.rstrip('/')}/harmonised/{acc}.h.tsv.gz"):
            try:
                hdr = header(url)
                with tempfile.TemporaryDirectory() as tmp:   # tabix caches the remote index in its working directory
                    res = subprocess.run([tabix, url] + REGIONS, cwd=tmp, capture_output=True, text=True,
                                         timeout=300)
                if res.returncode != 0:
                    raise RuntimeError(res.stderr.strip()[-300:])
                part = dest.with_suffix(".part")
                part.write_text(hdr + "\n" + res.stdout)
                part.rename(dest)
                return acc, "rows" if res.stdout.strip() else "no row"
            except Exception as e:  # noqa: BLE001  (retried, then raised below)
                last = f"{url}: {e}"
        print(f"WARN {acc} attempt {attempt + 1}: {last}", file=sys.stderr, flush=True)
        time.sleep(min(15 * (attempt + 1), 120))
    raise RuntimeError(f"{acc} failed after retries: {last}")


def main():
    studies, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    tabix, workers, proteins = sys.argv[3], int(sys.argv[4]), sys.argv[5:]
    outdir.mkdir(parents=True, exist_ok=True)
    allrows = {r["trait"]: r for r in csv.DictReader(open(studies), delimiter="\t")}
    missing = [p for p in proteins if f"{p} protein levels" not in allrows]
    if missing:
        raise SystemExit(f"proteins without a study in {studies}: {missing}")
    rows = sorted((allrows[f"{p} protein levels"] for p in proteins), key=lambda r: r["accession"])
    counts = {}
    with cf.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(one, r["accession"], r["url"], outdir, tabix) for r in rows]
        for i, f in enumerate(cf.as_completed(futs), 1):
            acc, status = f.result()
            counts[status] = counts.get(status, 0) + 1
            if status == "no row":
                print(f"WARN {acc}: no row at {REGIONS}", file=sys.stderr, flush=True)
            if i % 250 == 0:
                print(f"{i} of {len(rows)} studies: {counts}", flush=True)
    print(f"olink rows: {len(rows)} studies: {counts}", flush=True)


if __name__ == "__main__":
    main()
