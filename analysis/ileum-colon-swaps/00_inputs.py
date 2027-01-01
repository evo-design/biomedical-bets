"""Record what was downloaded: SHA-256 and size of each input file, GEO listing dates and series record dates."""
import hashlib
import json
import re

import pandas as pd

from common import G1, G2, REF, RES, write_tsv

FILES = [
    G1 / "GSE193677_MSCCR_Biopsy_counts.txt.gz",
    G1 / "GSE193677_MSCCR_Biopsy_adjcounts.txt.gz",
    G1 / "GSE193677_series_matrix.txt.gz",
    G2 / "GSE109142_RAW.tar",
    G2 / "GSE109142_series_matrix.txt.gz",
    REF / "hgnc_complete_set.txt",
]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


rows = [{"file": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)} for p in FILES]
write_tsv(pd.DataFrame(rows).sort_values("file"), "input_sha256.tsv")

rec = {}
for d, acc in [(G1, "GSE193677"), (G2, "GSE109142")]:
    txt = (d / f"{acc}_series.txt").read_text(errors="replace")
    r = {}
    for key in ["Series_status", "Series_submission_date", "Series_last_update_date", "Series_pubmed_id"]:
        m = re.search(rf"^!{key} = (.*)$", txt, re.M)
        r[key] = m.group(1).strip() if m else None
    r["n_sample_records"] = len(re.findall(r"^!Series_sample_id = ", txt, re.M))
    listings = {}
    for lf in sorted(d.glob("*_listing.html")):
        html = lf.read_text(errors="replace")
        for name, date in re.findall(r'href="([^"]+\.(?:gz|tar))">[^<]*</a>\s+(\d{4}-\d\d-\d\d \d\d:\d\d)', html):
            listings[name] = date
    r["listing_dates"] = dict(sorted(listings.items()))
    rec[acc] = r
json.dump(rec, open(RES / "geo_record.json", "w"), indent=1, sort_keys=True)
print(json.dumps(rec, indent=1))
