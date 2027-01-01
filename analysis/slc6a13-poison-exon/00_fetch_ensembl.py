"""Step 0b. Sequence and annotation inputs for the exon frame analysis (03_exon.py) and the linkage in 05_eqtl_ld.py.

Writes to DEST (default DATA/slc6a13-poison-exon/dl/ensembl/), keeping files that already exist and are non-empty:
  chr12_220000_265000_fwd.txt   GRCh38 forward-strand sequence of chr12:220,000-265,000 (Ensembl REST)
  ens_SLC6A13_lookup.json       Ensembl REST lookup of SLC6A13 (ENSG00000010379) with all transcripts and exons
  mane_SLC6A13_features.tsv     MANE Select v1.5 GTF rows for ENST00000343164 (feature, start, end, strand, frame)
  ld_post_rs11062102.json       Ensembl REST pairwise linkage of rs10774021 and rs11062102, 1000 Genomes phase 3 EUR
  ensembl_release.json          Ensembl REST /info/data: the Ensembl release served when the files were fetched
Network errors propagate (no silent fallbacks).

  python3 analysis/slc6a13-poison-exon/00_fetch_ensembl.py [DEST]
"""
import gzip
import io
import json
import sys
import time
import urllib.request
from pathlib import Path

from common import DL, MANE

ENS = "https://rest.ensembl.org"
MANE_GTF = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
DEST = Path(sys.argv[1]) if len(sys.argv) > 1 else DL / "ensembl"
DEST.mkdir(parents=True, exist_ok=True)


def get(url, accept=None):
    for k in range(5):
        req = urllib.request.Request(url, headers={"User-Agent": "bb-fetch/0.1", **({"Accept": accept} if accept else {})})
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code not in (429, 503) or k == 4:
                raise
            time.sleep(10 * (k + 1))


def write(name, data):
    p = DEST / name
    if p.exists() and p.stat().st_size > 0:
        print("have", p)
        return
    tmp = p.with_suffix(p.suffix + ".part")
    tmp.write_bytes(data)
    tmp.rename(p)
    print("wrote", p)


def need(name):
    p = DEST / name
    return not (p.exists() and p.stat().st_size > 0)


if need("ensembl_release.json"):
    write("ensembl_release.json", get(f"{ENS}/info/data", "application/json"))
if need("chr12_220000_265000_fwd.txt"):
    seq = get(f"{ENS}/sequence/region/human/12:220000..265000:1?coord_system_version=GRCh38", "text/plain").strip()
    assert len(seq) == 45001, len(seq)
    write("chr12_220000_265000_fwd.txt", seq)
if need("ens_SLC6A13_lookup.json"):
    write("ens_SLC6A13_lookup.json", get(f"{ENS}/lookup/id/ENSG00000010379?expand=1", "application/json"))
if need("ld_post_rs11062102.json"):
    write("ld_post_rs11062102.json",
          get(f"{ENS}/ld/human/pairwise/rs10774021/rs11062102?population_name=1000GENOMES:phase_3:EUR", "application/json"))
if need("mane_SLC6A13_features.tsv"):
    rows = []
    with gzip.open(io.BytesIO(get(MANE_GTF)), "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.rstrip("\n").split("\t")
            if f'transcript_id "{MANE}.' in x[8] and x[2] in ("exon", "CDS", "start_codon", "stop_codon"):
                rows.append("\t".join([x[2], x[3], x[4], x[6], x[7]]))
    assert rows, "ENST00000343164 not found in the MANE GTF"
    write("mane_SLC6A13_features.tsv", ("\n".join(rows) + "\n").encode())
json.load(open(DEST / "ens_SLC6A13_lookup.json"))
