"""Step 00: record what GEO served: SHA-256 and size of every downloaded series file, the last-modified dates in GEO's
directory listing, and the series record's status and last update date.

Outputs: results/input_sha256.tsv, results/geo_record.json
"""
import hashlib
import json
import re

import pandas as pd

from common import GEO, RES

RES.mkdir(parents=True, exist_ok=True)
files = ["GSE246987_counts.txt.gz", "GSE246987_metadata.txt.gz", "GSE246987_RAW.tar", "filelist.txt"]
rows = []
for name in files:
    h = hashlib.sha256()
    with open(GEO / name, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    rows.append([name, (GEO / name).stat().st_size, h.hexdigest()])
pd.DataFrame(rows, columns=["file", "bytes", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)

listing = (GEO / "suppl_listing.html").read_text()
modified = {m.group(1): m.group(2) for m in re.finditer(r'<a href="([^"/]+)">[^<]+</a>\s+(\d{4}-\d\d-\d\d \d\d:\d\d)', listing)}
series = (GEO / "GSE246987_series.txt").read_text()
field = lambda k: re.search(rf"^!Series_{k} = (.*)$", series, re.M).group(1).strip()
samples = (GEO / "GSE246987_samples.txt").read_text()
rec = {
    "listing_last_modified": dict(sorted(modified.items())),
    "series_status": field("status"),
    "series_submission_date": field("submission_date"),
    "series_last_update_date": field("last_update_date"),
    "series_pubmed_id": field("pubmed_id"),
    "n_sample_records": len(re.findall(r"^\^SAMPLE", samples, re.M)),
    "privacy_note": "Submitter states that missing raw files are due to patient privacy concerns." in series,
    "raw_tar_members": len((GEO / "raw_tar_members.txt").read_text().split()),
    "filelist_members": sum(1 for ln in (GEO / "filelist.txt").read_text().splitlines()[1:] if ln.startswith("File")),
}
json.dump(rec, open(RES / "geo_record.json", "w"), indent=1, sort_keys=True)
print(json.dumps(rec, indent=1))
