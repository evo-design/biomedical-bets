#!/usr/bin/env python3
"""Fetch the three FN1 EDB junctions from the Snaptron web API (recount3 alignments) and cache the responses gzipped.

- gtexv2 (GTEx v8) and tcgav2 (TCGA): each junction by exact coordinates, all samples.
- srav3h: the same junctions restricted to the runs of the Human Protein Atlas tissue study (ERP003613). The rows of
  that study are first extracted from the full srav3h sample table into hpa_samples.tsv.
Requests are sequential, with retries. Existing cache files are kept.
"""
from common import *

# ------------------------------------------------------------------ HPA sample rows from the srav3h table
hpa_path = SNAP / "hpa_samples.tsv"
with open(SNAP / "srav3h_samples.tsv") as f:
    hdr = f.readline()
    i_s = hdr.rstrip("\n").split("\t").index("study")
    keep = [ln for ln in f if ln.split("\t", i_s + 1)[i_s] == HPA_STUDY]
if not keep:
    raise SystemExit(f"no rows of {HPA_STUDY} in srav3h_samples.tsv")
keep.sort(key=lambda ln: int(ln.split("\t", 1)[0]))
with open(hpa_path, "w") as f:
    f.write(hdr + "".join(keep))
hpa_rails = [int(ln.split("\t", 1)[0]) for ln in keep]
print(f"{HPA_STUDY}: {len(hpa_rails)} runs", flush=True)

base = "https://snaptron.cs.jhu.edu"


def save(url, out):
    if out.exists():
        print("have", out.name, flush=True)
        return
    txt = fetch(url)
    if not txt.startswith("DataSource") or txt.count("\n") < 2:
        raise SystemExit(f"unexpected Snaptron response for {url[:200]}: {txt[:200]!r}")
    with gzip.open(out, "wt") as f:
        f.write(txt)
    print(out.name, txt.count("\n") - 1, "rows", flush=True)


for k, (s, e) in J.items():
    for comp in ("gtexv2", "tcgav2"):
        save(f"{base}/{comp}/snaptron?regions={CHROM}:{s}-{e}&exact=1", SNAP / f"fn1_{k}_{comp}.tsv.gz")
    save(f"{base}/srav3h/snaptron?regions={CHROM}:{s}-{e}&exact=1&sids=" + ",".join(map(str, hpa_rails)),
         SNAP / f"fn1_{k}_hpa.tsv.gz")
