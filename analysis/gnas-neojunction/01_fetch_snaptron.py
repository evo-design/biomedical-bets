#!/usr/bin/env python3
"""Fetch junction counts from the Snaptron web API (recount3 alignments) for TCGA (tcgav2) and GTEx v8 (gtexv2):
every junction overlapping the end of the GNAS second-to-last exon and the start of the last exon, every junction
leaving the EGFR exon 1 donor (positive control), and every junction ending at the RPL22 exon 2 donor (comparator).
Responses are cached gzipped under DATA/gnas-neojunction/snaptron/junctions/ and skipped when present. The RPL22 query
is identical to the one in analysis/rpl22-neojunction; if that analysis has already cached it, the same file is
hard-linked so that both pages read the same response."""
import gzip
import os

from gnas import BASE, COMPS, DATA, QUERIES, SNAP, fetch, raw_file

(SNAP / "junctions").mkdir(parents=True, exist_ok=True)
for comp in COMPS:
    for tag, (_, _, q) in QUERIES.items():
        out = raw_file(comp, tag)
        if out.exists():
            print("have", out.name, flush=True)
            continue
        if tag.startswith("rpl22_"):
            sib = DATA / "rpl22-neojunction" / "snaptron" / "junctions" / f"{comp}_{tag.removeprefix('rpl22_')}.tsv.gz"
            if sib.exists():
                try:
                    os.link(sib, out)
                except OSError:
                    out.write_bytes(sib.read_bytes())
                print("link", sib, "->", out.name, flush=True)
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
