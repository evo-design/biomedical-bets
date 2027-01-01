#!/usr/bin/env python3
"""Fetch every junction that ends at the shared RPL22 exon 2 donor or starts at either exon 3 acceptor from the Snaptron
web API (recount3 alignments) for GTEx v8 (gtexv2), TCGA (tcgav2) and SRA human (srav3h). Responses are cached gzipped
under DATA/rpl22-neojunction/snaptron/junctions/ and skipped when present."""
import gzip

from rpl import BASE, COMPS, QUERIES, SNAP, fetch, raw_file

(SNAP / "junctions").mkdir(parents=True, exist_ok=True)
for comp in COMPS:
    for tag, q in QUERIES.items():
        out = raw_file(comp, tag)
        if out.exists():
            print("have", out.name, flush=True)
            continue
        url = f"{BASE}/{comp}/snaptron?{q}"
        txt = fetch(url)
        n = txt.count("\n") - 1
        if n < 1:
            raise SystemExit(f"no junctions returned: {url}")
        tmp = out.with_suffix(".part")
        with gzip.open(tmp, "wt") as f:
            f.write(txt)
        tmp.rename(out)
        print(comp, tag, n, "junctions", flush=True)
print("done", flush=True)
