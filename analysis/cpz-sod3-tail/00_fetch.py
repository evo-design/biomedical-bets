"""Fetch the region extracts and web-API records used by cpz-sod3-tail (called by fetch_data.sh).

1. GWAS Catalog harmonised summary statistics (eight studies, common.SUMSTATS): rows in chr4:8,400,000-8,700,000 by
   remote tabix, with the column header (the first line of the bgzip stream) on top.
2. Sun et al. 2018 plasma CPZ (SomaScan, INTERVAL; GCST90240599): the harmonised file is plain gzip without an index,
   so it is streamed once over HTTP and only the rows in the same region are kept (about 72 MB is read).
3. GTEx Portal API v2: every significant single-tissue cis-eQTL of CPZ in GTEx v8 (variant, tissue, normalized
   effect size of the alternative allele, P value).
4. Ensembl REST: 1000 Genomes phase 3 phased genotypes of rs3796735 and rs3103067 and the list of European samples,
   for the linkage disequilibrium between the two SOD3 lead variants.

Every output is written once under DATA/cpz-sod3-tail/dl/ and kept while it exists. Network errors are retried and
then raised.
"""
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import API, CHROM, END, REG, START, SUMSTATS, SUN_CPZ, sumstats_url  # noqa: E402

PY_BIN = Path(sys.executable).parent
TABIX = os.environ.get("BB_TABIX") or (str(PY_BIN / "tabix") if (PY_BIN / "tabix").exists() else "tabix")
REGION = f"{CHROM}:{START}-{END}"
UA = {"User-Agent": "generic-client/1.0", "Accept": "application/json"}


def retry(fn, what, tries=6):
    last = None
    for k in range(tries):
        try:
            return fn()
        except Exception as e:  # retried, then raised
            last = e
            print(f"  retry {k + 1} for {what}: {e!r}", file=sys.stderr)
            time.sleep(10 * (k + 1))
    raise RuntimeError(f"failed after {tries} tries: {what}: {last!r}")


def first_line(url):
    def go():
        req = urllib.request.Request(url, headers={"Range": "bytes=0-65535"})
        with urllib.request.urlopen(req, timeout=180) as r:
            raw = r.read()
        return zlib.decompressobj(31).decompress(raw).split(b"\n")[0].decode().rstrip("\r")
    return retry(go, url)


def tabix_region(acc):
    dest = REG / f"{acc}.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        return
    url = sumstats_url(acc)
    hdr = first_line(url)

    def go():
        with tempfile.TemporaryDirectory() as tmp:  # tabix saves the remote index in the working directory
            r = subprocess.run([TABIX, url, REGION], cwd=tmp, capture_output=True, text=True, timeout=900)
            if r.returncode != 0:
                raise RuntimeError(r.stderr.strip()[:300])
            return r.stdout
    rows = [ln for ln in retry(go, url).split("\n") if ln]
    if not rows:
        raise RuntimeError(f"remote tabix returned no rows for {url}")
    REG.mkdir(parents=True, exist_ok=True)
    dest.write_text("\n".join([hdr] + rows) + "\n")
    print(f"got  {dest} ({len(rows)} rows)")


def stream_region(acc, url):
    """Stream a plain-gzip file sorted by chromosome and position; keep rows of the region, stop after it."""
    dest = REG / f"{acc}.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        return

    def go():
        d = zlib.decompressobj(31)
        buf, header, rows, done, seen = b"", None, [], False, False
        with urllib.request.urlopen(url, timeout=600) as r:
            while not done:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                buf += d.decompress(chunk)
                lines = buf.split(b"\n")
                buf = lines[-1]
                for ln in lines[:-1]:
                    s = ln.decode(errors="replace").rstrip("\r")
                    f = s.split("\t")
                    if header is None:
                        header = f
                        ci, pi = header.index("hm_chrom"), header.index("hm_pos")
                        continue
                    if len(f) <= max(ci, pi) or f[ci] != CHROM:
                        if seen and rows:
                            done = True
                            break
                        continue
                    seen = True
                    try:
                        p = int(float(f[pi]))
                    except ValueError:
                        continue
                    if START <= p <= END:
                        rows.append(s)
                    elif p > END and rows:
                        done = True
                        break
        if not rows or not done:   # a stream that ends before passing the region may be truncated
            raise RuntimeError(f"stream of {url} ended before passing {REGION} ({len(rows)} rows)")
        return header, rows
    header, rows = retry(go, url, tries=4)
    REG.mkdir(parents=True, exist_ok=True)
    dest.write_text("\n".join(["\t".join(header)] + rows) + "\n")
    print(f"got  {dest} ({len(rows)} rows)")


def cache_json(name, url):
    p = API / name
    if p.exists() and p.stat().st_size > 0:
        print(f"have {p}")
        return json.loads(p.read_text())

    def go():
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=300) as r:
            return json.load(r)
    obj = retry(go, url)
    API.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    print(f"got  {p}")
    time.sleep(1.0)
    return obj


for acc in SUMSTATS:
    tabix_region(acc)
stream_region(SUN_CPZ[0], SUN_CPZ[3])

# GTEx v8 significant cis-eQTLs of CPZ (GENCODE v26 gene id from the GTEx reference endpoint)
g = cache_json("gtex_gene_CPZ.json", "https://gtexportal.org/api/v2/reference/gene?geneId=CPZ&gencodeVersion=v26"
               "&genomeBuild=GRCh38%2Fhg38")
gid = g["data"][0]["gencodeId"]
e = cache_json("gtex_v8_eqtl_CPZ.json", f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={gid}"
               "&datasetId=gtex_v8&itemsPerPage=10000")
if e["paging_info"]["totalNumberOfItems"] != len(e["data"]):
    raise RuntimeError("GTEx eQTL response is paged; raise itemsPerPage")

# Ensembl REST: phased 1000 Genomes genotypes for the LD between the two curated SOD3 leads
cache_json("ensembl_pop_EUR.json", "https://rest.ensembl.org/info/variation/populations/human/"
           "1000GENOMES:phase_3:EUR?content-type=application/json")
for rs in ("rs3796735", "rs3103067"):
    cache_json(f"ensembl_gt_{rs}.json", f"https://rest.ensembl.org/variation/human/{rs}?genotypes=1;"
               "content-type=application/json")
cache_json("ensembl_info_data.json", "https://rest.ensembl.org/info/data?content-type=application/json")
print("00_fetch.py: done")
