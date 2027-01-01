"""External check of the misfiled names: GBIF vernacular-name search of each clear or debatable zoo name.

For each name, the GBIF Backbone species search (vernacular names, species rank, top 10) is queried once and the answer
cached in DATA/gbif/ (delete the cache to query again; answers can change as GBIF updates). The answers behind the page
were retrieved on December 27, 2026; results/gbif_cache_sha256.tsv records the sha256 of every cached answer used, so a
re-query that changes any answer shows up as a changed results table. A clear pair counts toward
the GBIF-confirmed lower bound when GBIF gives an exact English vernacular match to some species and none to the
species the record is filed under.

Writes results/gbif_check.tsv.
"""
import hashlib
import json
import re
import time
import urllib.parse
import urllib.request

import pandas as pd

from common import GBIF_DIR, RES

BACKBONE = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
GBIF_DIR.mkdir(parents=True, exist_ok=True)
g = pd.read_csv(RES / "pairs.tsv", sep="\t")
g = g[g.cat.isin(["clear", "debatable"])]
if g.empty:
    raise SystemExit("no clear or debatable pairs in results/pairs.tsv")


def norm_vn(v):
    v = v.upper().replace("-", " ").replace("'", "")
    return re.sub(r"\s+", " ", v).strip()


def cache_path(q):
    return GBIF_DIR / (re.sub(r"[^A-Za-z]+", "_", q) + ".json")


def search(q):
    cache = cache_path(q)
    if cache.exists() and cache.stat().st_size > 0:
        return json.loads(cache.read_text())
    url = "https://api.gbif.org/v1/species/search?" + urllib.parse.urlencode(
        {"q": q, "qField": "VERNACULAR", "rank": "SPECIES", "datasetKey": BACKBONE, "limit": 10})
    last = None
    for attempt in range(4):
        try:
            js = json.load(urllib.request.urlopen(url, timeout=60))
            break
        except Exception as e:  # network errors: retry, then fail loudly
            last = e
            print("retry", q, e)
            time.sleep(2 ** attempt)
    else:
        raise RuntimeError(f"GBIF query failed for {q!r}: {last}")
    cache.write_text(json.dumps(js))
    time.sleep(0.4)
    return js


rows = []
for _, r in g.iterrows():
    js = search(r.src_norm.title())
    hits = []
    for x in js.get("results", []):
        vn = [norm_vn(v["vernacularName"]) for v in x.get("vernacularNames", []) if v.get("language") in ("eng", "", None)]
        hits.append((x.get("canonicalName"), r.src_norm in vn))
    exact = [n for n, e in hits if e]
    rows.append(dict(Species=r.Species, src=r.src_norm, cat=r["cat"], n=r.n, neo=r.neo, n_hits=len(hits),
                     gbif_exact=";".join(map(str, exact)), gbif_top=";".join(str(n) for n, _ in hits[:5]),
                     assigned_in_exact=r.Species in exact, assigned_in_hits=r.Species in [n for n, _ in hits],
                     other_exact=any(n != r.Species for n in exact)))
out = pd.DataFrame(rows)
out["confirmed"] = (out["cat"] == "clear") & out.other_exact & ~out.assigned_in_exact
out.to_csv(RES / "gbif_check.tsv", sep="\t", index=False)
queries = sorted(set(g.src_norm.str.title()))
pd.DataFrame([(q, cache_path(q).name, hashlib.sha256(cache_path(q).read_bytes()).hexdigest()) for q in queries],
             columns=["query", "file", "sha256"]).to_csv(RES / "gbif_cache_sha256.tsv", sep="\t", index=False)
c = out[out["cat"] == "clear"]
print("clear pairs", len(c), "records", int(c.n.sum()), "| GBIF-confirmed pairs", int(c.confirmed.sum()),
      "records", int(c[c.confirmed].n.sum()), "| assigned species among GBIF hits:",
      c[c.assigned_in_hits][["Species", "src", "n"]].to_dict("records"))
if (out.n_hits == 0).all():
    raise SystemExit("GBIF returned no hits for any name; check the API answer")
