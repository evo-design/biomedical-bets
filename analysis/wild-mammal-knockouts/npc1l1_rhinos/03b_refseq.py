"""NCBI RefSeq protein models of NPC1L1 in rhinoceroses, with the titles NCBI gives them.

Searches NCBI protein through E-utilities for every RefSeq model of the gene in the family and writes accession,
length, species, title, and whether the title starts "LOW QUALITY PROTEIN" (NCBI's label for a model built by
correcting indels or stops in the genome sequence) to results/refseq_models.tsv. Such a label shows that NCBI's
annotation pipeline found the genome sequence broken; on its own it does not show that the gene is lost. The live
database is not versioned, so a later run may list newer models.
"""
import csv
import re
import sys
import time
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
TERM = "Rhinocerotidae[Organism] AND NPC1L1[Gene] AND refseq[filter]"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = {"User-Agent": "generic-research-client/1.0 (python-requests)"}


def get(url, **kw):
    for i in range(6):
        r = requests.get(url, headers=UA, timeout=120, **kw)
        if r.status_code == 429 or r.status_code >= 500:
            print("WARN", r.status_code, url, "retrying", file=sys.stderr)
            time.sleep(10 * (i + 1))
            continue
        r.raise_for_status()
        return r
    r.raise_for_status()


ids = get(f"{EU}/esearch.fcgi", params={"db": "protein", "term": TERM, "retmode": "json", "retmax": 500}
          ).json()["esearchresult"]["idlist"]
if not ids:
    raise RuntimeError(f"no RefSeq protein found for {TERM}")
time.sleep(0.5)
res = get(f"{EU}/esummary.fcgi", params={"db": "protein", "id": ",".join(ids), "retmode": "json"}).json()["result"]
rows = []
for u in res["uids"]:
    t = res[u]["title"]
    m = re.search(r"\[([^\]]+)\]\s*$", t)
    rows.append({"accession": res[u]["accessionversion"], "length": res[u]["slen"],
                 "species": m.group(1) if m else "", "title": t,
                 "low_quality": int(t.startswith("LOW QUALITY PROTEIN"))})
rows.sort(key=lambda r: r["accession"])
RES.mkdir(exist_ok=True)
with open(RES / "refseq_models.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r["accession"], r["low_quality"], r["title"])
