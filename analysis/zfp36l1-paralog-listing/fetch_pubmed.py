"""Fetch PubMed titles and abstracts for every PMID cited by a GenCC Limited or Moderate assertion.

    python3 fetch_pubmed.py <gencc_submissions.tsv> <pubmed_cache.jsonl>

Records already in the cache are kept; missing PMIDs are fetched from NCBI E-utilities (efetch, 200 per request,
3.5 s apart). A PMID that PubMed does not return is stored with "missing": true so that it is not requested again.
"""
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import pandas as pd

UA = {"User-Agent": "generic-research-client/1.0 (python-urllib)"}
gencc_f, cache_f = sys.argv[1], sys.argv[2]
g = pd.read_csv(gencc_f, sep="\t", dtype=str)
u = g[g.classification_title.isin(["Limited", "Moderate"])]
pmids = sorted({p for s in u.submitted_as_pmids.fillna("") for p in re.findall(r"\d{5,9}", s)})
cache = set()
if os.path.exists(cache_f):
    for line in open(cache_f):
        cache.add(json.loads(line)["pmid"])
todo = [p for p in pmids if p not in cache]
print(f"fetch_pubmed: {len(pmids)} cited PMIDs, {len(todo)} to fetch", flush=True)
with open(cache_f, "a") as fo:
    for i in range(0, len(todo), 200):
        batch = todo[i:i + 200]
        data = urllib.parse.urlencode({"db": "pubmed", "retmode": "xml", "id": ",".join(batch)}).encode()
        x = None
        for attempt in range(5):
            try:
                x = urllib.request.urlopen(urllib.request.Request(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi", data=data, headers=UA), timeout=180).read()
                break
            except Exception as e:  # retry transient server errors, then fail loudly
                print(f"efetch error {e}; retry {attempt + 1}", flush=True)
                time.sleep(15 * (attempt + 1))
        if x is None:
            raise RuntimeError(f"efetch failed for batch starting {batch[0]}")
        seen = set()
        for art in ET.fromstring(x).findall(".//PubmedArticle"):
            pm = art.findtext(".//MedlineCitation/PMID")
            at = art.find(".//ArticleTitle")
            title = "".join(at.itertext()) if at is not None else ""
            ab = " ".join("".join(a.itertext()) for a in art.findall(".//Abstract/AbstractText"))
            fo.write(json.dumps({"pmid": pm, "title": title, "abstract": ab}) + "\n")
            seen.add(pm)
        for pm in batch:
            if pm not in seen:
                print(f"warning: PubMed returned no record for PMID {pm}", flush=True)
                fo.write(json.dumps({"pmid": pm, "title": "", "abstract": "", "missing": True}) + "\n")
        time.sleep(3.5)
print("fetch_pubmed: done", flush=True)
