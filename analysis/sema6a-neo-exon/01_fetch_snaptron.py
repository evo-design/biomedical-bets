#!/usr/bin/env python3
"""Fetch the SEMA6A junctions and gene coverage from the Snaptron web API (recount3 alignments).

- Junctions: every minus-strand junction inside chr5:116466000-116475000 for GTEx v8 (gtexv2), TCGA (tcgav2) and SRA
  human (srav3h).
- Genes: per-sample base-pair coverage of SEMA6A and PMEL (recount3 gene sums) for gtexv2 and tcgav2.
Responses are cached gzipped under DATA/sema6a-neo-exon/snaptron/ and skipped when present."""
import gzip

from sema import BASE, GENES, REGION, SNAP, fetch, gene_file, region_file

jobs = []
for comp in ["gtexv2", "tcgav2", "srav3h"]:
    jobs.append((region_file(comp), f"{BASE}/{comp}/snaptron?regions={REGION}&rfilter=strand:-"))
for comp in ["gtexv2", "tcgav2"]:
    for g in GENES:
        jobs.append((gene_file(comp, g), f"{BASE}/{comp}/genes?regions={g}"))
for out, url in jobs:
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        print("have", out.name, flush=True)
        continue
    txt = fetch(url)
    n = txt.count("\n") - 1
    if n < 1:
        raise SystemExit(f"no rows returned: {url}")
    tmp = out.with_suffix(".part")
    with gzip.GzipFile(tmp, "wb", mtime=0) as f:
        f.write(txt.encode())
    tmp.rename(out)
    print(out.name, n, "rows", flush=True)
print("done", flush=True)
