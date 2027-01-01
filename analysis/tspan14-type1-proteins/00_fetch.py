"""Fetch the region extracts and web-API records used by tspan14-type1-proteins (called by fetch_data.sh).

1. GWAS Catalog harmonised summary statistics in chr10:80,400,000-80,600,000 by remote tabix, with the column header
   on top: the UKB-PPP Olink file of each of the 25 trans targets (Loya et al. 2025), and the files of the same proteins
   in Qatari plasma (SomaScan, Thareja et al. 2022) and cerebrospinal fluid (SomaScan, Western et al. 2024), matched by
   protein name through UniProt.
2. AGES-Reykjavik serum SomaScan files (Gudjonsson et al. 2022) for MET, ITGA5, and CDH3: plain gzip without an index,
   streamed once over HTTP, keeping only rows in the same region.
3. Ensembl REST: linkage disequilibrium (1000 Genomes phase 3, Europeans) between rs10748526 and the disease leads.

Every output is written once under DATA/tspan14-type1-proteins/dl/ and kept while it exists. Network errors are
retried and then raised.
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

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AGES, AGES_PMID, API, CHROM, END, GWASCAT_STUDIES, LD_PAIRS, LOYA_PMID, REG, START, TARGETS,  # noqa: E402
                    THAREJA_PMID, WESTERN_PMID, ages_url, name_index, study_map, sumstats_url, uniprot_classes)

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
        return "have"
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
    time.sleep(0.5)
    return f"got {len(rows)} rows"


def stream_region(acc, url):
    """Stream a plain-gzip file sorted by chromosome and position; keep rows of the region, stop after it."""
    dest = REG / f"{acc}.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        return "have"

    def go():
        d = zlib.decompressobj(31)
        buf, header, rows, done, seen = b"", None, [], False, False
        req = urllib.request.Request(url, headers={"User-Agent": "generic-client/1.0"})
        with urllib.request.urlopen(req, timeout=600) as r:
            while not done:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                buf += d.decompress(chunk)
                while d.unused_data:   # concatenated gzip members
                    rest = d.unused_data
                    d = zlib.decompressobj(31)
                    buf += d.decompress(rest)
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
    return f"got {len(rows)} rows"


def cache_json(name, url):
    p = API / name
    if p.exists() and p.stat().st_size > 0:
        return json.loads(p.read_text())

    def go():
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=300) as r:
            return json.load(r)
    obj = retry(go, url)
    API.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    time.sleep(1.0)
    return obj


st = pd.read_csv(GWASCAT_STUDIES, sep="\t", dtype=str)
U, _ = uniprot_classes()
names = name_index(U)
plan = []
for pmid, cohort in ((LOYA_PMID, "loya"), (THAREJA_PMID, "qatar"), (WESTERN_PMID, "csf")):
    s = study_map(st, pmid, names)
    for acc, syms in zip(s["STUDY ACCESSION"], s["syms"]):
        if set(syms) & set(TARGETS):
            plan.append((cohort, acc, ";".join(syms)))
P = pd.DataFrame(plan, columns=["cohort", "accession", "symbols"]).sort_values(["cohort", "symbols", "accession"])
loya_syms = {t for x in P[P.cohort == "loya"].symbols for t in x.split(";")}
if set(TARGETS) - loya_syms:
    raise RuntimeError(f"no Loya study for {sorted(set(TARGETS) - loya_syms)}")
print(P.groupby("cohort").size().to_dict())
for r in P.itertuples():
    print(r.cohort, r.accession, r.symbols, tabix_region(r.accession), flush=True)

for acc, sym in AGES.items():
    tr = st.loc[st["STUDY ACCESSION"] == acc, "DISEASE/TRAIT"]
    if len(tr) != 1 or tr.iloc[0] != f"Serum levels of protein {sym}" or \
            st.loc[st["STUDY ACCESSION"] == acc, "PUBMED ID"].iloc[0] != AGES_PMID:
        raise RuntimeError(f"{acc} is not the AGES study of {sym}")
    print("ages", acc, sym, stream_region(acc, ages_url(acc)), flush=True)

for a, b in LD_PAIRS:
    ld = cache_json(f"ensembl_ld_{a}_{b}.json", f"https://rest.ensembl.org/ld/human/pairwise/{a}/{b}?"
                    "population_name=1000GENOMES:phase_3:EUR;content-type=application/json")
    if not ld:
        raise RuntimeError(f"Ensembl returned no LD for {a}-{b}")
cache_json("ensembl_info_data.json", "https://rest.ensembl.org/info/data?content-type=application/json")
print("00_fetch.py: done")
