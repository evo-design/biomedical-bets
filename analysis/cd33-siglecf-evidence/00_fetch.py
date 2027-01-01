#!/usr/bin/env python3
"""Download the public records used by the cd33-siglecf-evidence analysis (called by fetch_data.sh).

Every file is cached under DATA/cd33-siglecf-evidence/ and kept when present, so a second run downloads nothing.

  ot_<release>/evidence_impc/*.parquet   Open Targets Platform IMPC (animal model) evidence, releases 25.12, 26.09,
                                         and 26.12 (about 1.2 GB together)
  ot_26.12/association_by_datatype_direct/*.parquet   Open Targets 26.12 direct associations by data type (330 MB)
  mgi/HOM_MouseHumanSequence.rpt.gz      MGI mouse-human homology classes
  hgnc/hgnc_complete_set.txt.gz          HGNC complete set (Ensembl gene id -> HGNC id)
  ensembl/homology_<SYMBOL>.json         Ensembl REST: mouse orthologs of CD33, FCGR2B, and DNMT3B (Compara)

Each Open Targets directory gets a _files.txt listing the files of the release directory; a directory whose listed
files are all present (and match the server's sizes when first downloaded) is not fetched again.
"""
import gzip
import http.client
import re
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "cd33-siglecf-evidence"
OT = "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform"
TABLES = [("25.12", "evidence_impc"), ("26.09", "evidence_impc"), ("26.12", "evidence_impc"),
          ("26.12", "association_by_datatype_direct")]
ENS = "https://rest.ensembl.org"
GENES = ["CD33", "FCGR2B", "DNMT3B"]
TRIES = 40


def get(url, headers=None, method="GET", rng=None):
    """Return (bytes, headers, status) for url, retrying connection failures and server errors."""
    last = None
    for attempt in range(TRIES):
        h = dict(headers or {})
        if rng is not None:
            h["Range"] = f"bytes={rng}-"
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h, method=method), timeout=600) as r:
                return (r.read() if method == "GET" else b""), r.headers, r.status
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            if e.code in (400, 404, 416):
                break
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, ConnectionError, OSError) as e:
            last = repr(e)
        time.sleep(min(60, 3 * (attempt + 1)))
    raise SystemExit(f"failed after retries: {url} ({last})")


def fetch_file(url, dest, size=None):
    """Stream url into dest.part (resuming with Range requests after dropped connections), then rename to dest."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0 and (size is None or dest.stat().st_size == size):
        print(f"have {dest}", flush=True)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    last = None
    for attempt in range(TRIES * 5):
        have = tmp.stat().st_size if tmp.exists() else 0
        if size is not None and have >= size:
            break
        h = {"Range": f"bytes={have}-"} if have else {}
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=600) as r:
                with open(tmp, "ab" if have and r.status == 206 else "wb") as f:
                    while True:
                        chunk = r.read(1 << 20)
                        if not chunk:
                            break
                        f.write(chunk)
            if size is None:
                break
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            if e.code in (400, 404, 416):
                break
            time.sleep(min(60, 3 * (attempt % TRIES + 1)))
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, ConnectionError, OSError) as e:
            last = repr(e)
            time.sleep(min(60, 3 * (attempt % TRIES + 1)))
    if not tmp.exists() or (size is not None and tmp.stat().st_size != size):
        raise SystemExit(f"{dest}: download incomplete ({last})")
    tmp.rename(dest)
    print(f"got  {url} -> {dest}", flush=True)


def ot_table(rel, table):
    d = OUT / f"ot_{rel}" / table
    d.mkdir(parents=True, exist_ok=True)
    lst = d / "_files.txt"
    if lst.exists():
        files = [x.split("\t") for x in lst.read_text().split("\n") if x]
        if all((d / f).exists() and (d / f).stat().st_size == int(n) for f, n in files):
            print(f"have {d} ({len(files)} files)", flush=True)
            return
    html, _, _ = get(f"{OT}/{rel}/output/{table}/")
    names = sorted(set(re.findall(r'href="([^"?/][^"]*\.parquet)"', html.decode())))
    if not names:
        raise SystemExit(f"no parquet files listed for {rel} {table}")
    def one(f):
        _, h, _ = get(f"{OT}/{rel}/output/{table}/{f}", method="HEAD")
        n = int(h["Content-Length"])
        fetch_file(f"{OT}/{rel}/output/{table}/{f}", d / f, n)
        return f, n

    with ThreadPoolExecutor(max_workers=8) as pool:      # eight connections; the server is slow per connection
        files = list(pool.map(one, names))
    lst.write_text("".join(f"{f}\t{n}\n" for f, n in files))


for rel, table in TABLES:
    ot_table(rel, table)


def fetch_gz(url, dest):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        return
    raw = dest.with_suffix("")
    fetch_file(url, raw)
    with open(raw, "rb") as fi, gzip.open(dest, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    raw.unlink()


fetch_gz("https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt",
         OUT / "mgi" / "HOM_MouseHumanSequence.rpt.gz")
fetch_gz("https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
         OUT / "hgnc" / "hgnc_complete_set.txt.gz")
for g in GENES:
    dest = OUT / "ensembl" / f"homology_{g}.json"
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        continue
    data, _, _ = get(f"{ENS}/homology/symbol/human/{g}?target_species=mus_musculus;type=orthologues;sequence=none",
                  {"Content-Type": "application/json", "Accept": "application/json"})
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(data)
    print(f"got  homology {g} -> {dest}")
