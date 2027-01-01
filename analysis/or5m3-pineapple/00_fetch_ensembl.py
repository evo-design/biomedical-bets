"""Fetch Ensembl GRCh37 gene and CDS features for chr11:55.4-57.0 Mb, then VEP consequences of every 1000 Genomes
biallelic variant (at least 3 alt copies) that lies within 2 bases of a CDS. Cached JSON files are kept.

    python3 -I analysis/or5m3-pineapple/00_fetch_ensembl.py <region.vcf.gz> <out_dir>
"""
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

vcf, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
REST = "https://grch37.rest.ensembl.org"
CH, A, B = "11", 55_400_000, 57_000_000


def get(url, data=None):
    req = urllib.request.Request(url, data=json.dumps(data).encode() if data else None,
                                 headers={"Content-Type": "application/json", "Accept": "application/json",
                                          "User-Agent": "research-client/1.0"})
    for k in range(6):
        try:
            r = urllib.request.urlopen(req, timeout=180).read()
            time.sleep(0.6)
            return json.loads(r)
        except Exception as e:  # retry, then fail loudly
            print(f"WARN {url} attempt {k + 1}: {e}", flush=True)
            time.sleep(5 + 10 * k)
    raise RuntimeError(f"failed: {url}")


cdsf = out / "cds_features.json"
if cdsf.exists():
    print(f"have {cdsf}")
else:
    feats = []
    for s in range(A, B, 400_000):
        feats += get(f"{REST}/overlap/region/human/{CH}:{s}-{min(B, s + 400_000)}?feature=cds;feature=gene")
    cdsf.write_text(json.dumps(feats))
vepf = out / "vep_cds_variants.json"
if vepf.exists():
    print(f"have {vepf}")
    sys.exit(0)
feats = json.loads(cdsf.read_text())
cds = [(f["start"], f["end"]) for f in feats if f["feature_type"] == "cds"]
lines = []
with gzip.open(vcf, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 10)
        pos, r_, a_ = int(p[1]), p[3], p[4]
        if "," in a_:
            continue
        gts = line.rstrip("\n").split("\t")[9:]
        if sum(g.count("1") for g in gts) < 3:
            continue
        if not any(s - 2 <= pos <= e + 2 for s, e in cds):
            continue
        if len(r_) == 1 and len(a_) == 1:
            lines.append(f"{CH} {pos} {pos} {r_}/{a_} 1")
        elif len(r_) > len(a_):
            lines.append(f"{CH} {pos + 1} {pos + len(r_) - 1} {r_[1:]}/- 1")
        else:
            lines.append(f"{CH} {pos + 1} {pos} -/{a_[1:]} 1")
res = []
for k in range(0, len(lines), 150):
    res += get(f"{REST}/vep/homo_sapiens/region", {"variants": lines[k:k + 150]})
if not res:
    raise RuntimeError("VEP returned no records")
vepf.write_text(json.dumps(res))
print(f"VEP records: {len(res)} for {len(lines)} variants")
