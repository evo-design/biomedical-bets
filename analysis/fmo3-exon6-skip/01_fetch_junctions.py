#!/usr/bin/env python3
"""Fetch the three FMO3 junctions around exon 6 from the Snaptron web API (recount3 alignments) and cache the gzipped
responses: gtexv2 (GTEx v8), tcgav2 (TCGA), and srav3h (public human RNA-seq in the Sequence Read Archive), each
junction by exact coordinates over all samples. Requests are sequential, with retries. Existing cache files are kept.
"""
from common import *

base = "https://snaptron.cs.jhu.edu"
SNAP.mkdir(parents=True, exist_ok=True)
for comp in COMPS:
    for name, (s, e) in J.items():
        out = SNAP / f"fmo3_{name}_{comp}.tsv.gz"
        if out.exists():
            print("have", out.name, flush=True)
            continue
        txt = fetch(f"{base}/{comp}/snaptron?regions={CHROM}:{s}-{e}&exact=1")
        if not txt.startswith("DataSource") or txt.count("\n") < 2:
            raise SystemExit(f"unexpected Snaptron response for {comp} {name}: {txt[:200]!r}")
        with gzip.open(out, "wt") as f:
            f.write(txt)
        print(out.name, txt.count("\n") - 1, "rows", flush=True)
