"""Annotate the SLC25A34 variants of the UK Biobank exome-wide alanine file with the Ensembl Variant Effect Predictor
(REST, POST /vep/homo_sapiens/region) and cache the response. Called by fetch_data.sh; skips if the output exists.

usage: 00_vep.py <GCST90497090 region file> <output json>
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

src, out = Path(sys.argv[1]), Path(sys.argv[2])
if out.exists() and out.stat().st_size > 0:
    sys.exit(0)
d = pd.read_csv(src, sep="\t", dtype=str)
if len(d) == 0:
    raise RuntimeError(f"no rows in {src}")
# harmonized files carry hm_variant_id or variant_id as chr_pos_ref_alt (GRCh38); the effect allele is the alt allele
vid = "hm_variant_id" if "hm_variant_id" in d.columns else "variant_id"
ids = sorted(set(d[vid].dropna()), key=lambda v: (int(v.split("_")[1]), v))
lines = []
for v in ids:
    c, p, r, a = v.split("_")
    lines.append(f"{c} {p} {v} {r} {a} . . .")
ann = []
for i in range(0, len(lines), 150):
    body = json.dumps({"variants": lines[i:i + 150], "canonical": 1, "mane": 1, "sift": "b", "polyphen": "b",
                       "AlphaMissense": 1}).encode()
    for attempt in range(6):
        try:
            req = urllib.request.Request("https://rest.ensembl.org/vep/homo_sapiens/region", data=body,
                                         headers={"Content-Type": "application/json", "Accept": "application/json",
                                                  "User-Agent": "generic-research-client/1.0"})
            with urllib.request.urlopen(req, timeout=300) as r:
                ann += json.load(r)
            break
        except Exception as e:  # retry transient REST errors, then fail loudly
            print(f"VEP batch {i}: attempt {attempt + 1} failed: {e}", file=sys.stderr)
            if attempt == 5:
                raise
            time.sleep(20 * (attempt + 1))
    time.sleep(1)
if len(ann) != len(lines):
    print(f"WARNING: VEP returned {len(ann)} records for {len(lines)} variants", file=sys.stderr)
ann.sort(key=lambda a: a["id"])
out.parent.mkdir(parents=True, exist_ok=True)
json.dump(ann, open(out, "w"), indent=0, sort_keys=True)
print(f"VEP: {len(ann)} variants annotated -> {out}")
