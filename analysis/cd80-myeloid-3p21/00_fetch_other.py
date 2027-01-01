"""Fetch the non-Orru inputs of cd80-myeloid-3p21 into $BB_DATA/cd80-myeloid-3p21/dl/ (existing non-empty files kept).

1. BloodVariome supplementary tables (Lopez de Lapuente Portilla et al. 2026, bioRxiv), from Europe PMC (preprint
   PPR1217052; the zip holds EMS215071-supplement-Supplementary_Tables.xlsx; Table S4D is the effect matrix).
2. UK Biobank Pharma Proteomics Project (Olink, 47,745 people): plasma CD80 (GWAS Catalog GCST90468650, harmonised,
   GRCh38): the rows at rs758800 (3:52,495,250), by remote tabix.
3. eQTLGen phase I cis-eQTLs (release 2019-12-11, whole blood): rows for rs758800, streamed and filtered.
Requests go out one at a time, about 0.6 s apart.
"""
import os
import subprocess
import sys
import time
import zipfile
import zlib
from pathlib import Path

import pysam
import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "cd80-myeloid-3p21" / "dl"
UA = {"User-Agent": "generic-research-client"}
EBI = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"


def have(p):
    return Path(p).exists() and Path(p).stat().st_size > 0


def download(url, dest):
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, headers=UA, stream=True, timeout=1800) as r:
        r.raise_for_status()
        with open(str(dest) + ".part", "wb") as fo:
            for chunk in r.iter_content(1 << 20):
                fo.write(chunk)
    os.rename(str(dest) + ".part", dest)
    print("downloaded", url)


# 1. BloodVariome supplementary tables
xlsx = DL / "bloodvariome" / "EMS215071-supplement-Supplementary_Tables.xlsx"
if have(xlsx):
    print("have", xlsx)
else:
    z = DL / "bloodvariome" / "PPR1217052_supplementaryFiles.zip"
    if not have(z):
        download("https://www.ebi.ac.uk/europepmc/webservices/rest/PPR1217052/supplementaryFiles", z)
    with zipfile.ZipFile(z) as zf:
        xlsx.write_bytes(zf.read("EMS215071-supplement-Supplementary_Tables.xlsx"))

# 2. UKB-PPP plasma CD80 at rs758800
dest = DL / "ukbppp" / "GCST90468650__rs758800.tsv"
if have(dest):
    print("have", dest)
else:
    url = f"{EBI}/GCST90468001-GCST90469000/GCST90468650/harmonised/GCST90468650.h.tsv.gz"
    (DL / "tbi").mkdir(parents=True, exist_ok=True)
    os.chdir(DL / "tbi")  # pysam stores remote tabix indexes in the working directory
    for a in range(4):
        try:
            with requests.get(url, headers={**UA, "Range": "bytes=0-65535"}, timeout=120) as r:
                r.raise_for_status()
                blk = r.content
            rows = list(pysam.TabixFile(url).fetch("3", 52495249, 52495250))
            break
        except (OSError, requests.RequestException) as e:
            if a == 3:
                raise
            print(f"WARNING: {type(e).__name__} {e}; retrying in {30 * (a + 1)} s", flush=True)
            time.sleep(30 * (a + 1))
    bsize = int.from_bytes(blk[16:18], "little") + 1
    hdr = zlib.decompress(blk[18:bsize - 8], -15).split(b"\n")[0].decode()
    if not rows:
        raise RuntimeError("no UKB-PPP CD80 row at 3:52495250")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(hdr + "\n" + "".join(r + "\n" for r in rows))
    print("fetched UKB-PPP CD80 rows")

# 3. eQTLGen cis-eQTL rows for rs758800
dest = DL / "eqtlgen" / "eqtlgen_cis_rows.tsv"
if have(dest):
    print("have", dest)
else:
    url = ("https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/"
           "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz")
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = (f"set -o pipefail; curl -sfL --retry 3 '{url}' | gzip -dc | "
           f"awk -F'\\t' 'NR==1 || $2==\"rs758800\"' > '{dest}.part' && mv '{dest}.part' '{dest}'")
    subprocess.run(["bash", "-c", cmd], check=True)
    print("fetched eQTLGen rows")

print("00_fetch_other: done")
