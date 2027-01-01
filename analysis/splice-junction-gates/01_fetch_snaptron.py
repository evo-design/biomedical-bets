#!/usr/bin/env python3
"""Fetch junction counts for each locus in sjg.LOCI from the Snaptron web API (recount3 alignments) for TCGA
(tcgav2), GTEx v8 (gtexv2) and SRA human (srav3h). Responses are cached gzipped under DATA/<slug>/snaptron/junctions/
and skipped when present."""
import gzip
from sjg import BASE, COMPS, LOCI, SNAP, fetch, junction_file

(SNAP / "junctions").mkdir(parents=True, exist_ok=True)
for locus, (region, strand, mode) in LOCI.items():
    for comp in COMPS:
        out = junction_file(comp, locus)
        if out.exists():
            print("have", out.name, flush=True)
            continue
        s = "%2B" if strand == "+" else "-"
        q = "contains=1" if mode == "contains" else "either=1"
        url = f"{BASE}/{comp}/snaptron?regions={region}&{q}&rfilter=strand:{s}"
        txt = fetch(url)
        n = txt.count("\n") - 1
        if n < 1:
            raise SystemExit(f"no junctions returned: {url}")
        tmp = out.with_suffix(".part")
        with gzip.open(tmp, "wt") as f:
            f.write(txt)
        tmp.rename(out)
        print(comp, locus, n, "junctions", flush=True)
print("done", flush=True)
