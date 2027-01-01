#!/usr/bin/env python3
"""Fetch junction counts from the Snaptron web API (recount3 STAR alignments).

1. Every minus-strand junction inside the RPL22 and RPL7 loci, for TCGA (tcgav2) and SRA human (srav3h).
2. For the junction-level extension: every annotated junction on the gene's strand inside the span of each extension
   gene's MANE introns (results/junction_set.tsv), for TCGA only.
Responses are cached gzipped under DATA/short-read-neojunctions/snaptron/ and skipped when present."""
import gzip

import polars as pl

from srn import BASE, COMPS, LOCI, RES, SNAP, fetch, raw_file


def get(url, out):
    if out.exists():
        return "have"
    txt = fetch(url)
    n = txt.count("\n") - 1
    if n < 1:
        raise SystemExit(f"no junctions returned: {url}")
    tmp = out.with_suffix(".part")
    with gzip.open(tmp, "wt") as f:
        f.write(txt)
    tmp.rename(out)
    return n


(SNAP / "junctions").mkdir(parents=True, exist_ok=True)
for locus, region in LOCI.items():
    for comp in COMPS:
        r = get(f"{BASE}/{comp}/snaptron?regions={region}&contains=1&rfilter=strand:-", raw_file(comp, locus))
        print(comp, locus, r, flush=True)

(SNAP / "genes").mkdir(parents=True, exist_ok=True)
T = pl.read_csv(RES / "junction_set.tsv", separator="\t").filter(pl.col("set") != "core")
span = T.group_by("gene").agg(pl.col("chrom").first(), pl.col("strand").first(), pl.col("start").min().alias("lo"),
                              pl.col("end").max().alias("hi")).sort("gene")
for g, c, st, lo, hi in span.iter_rows():
    s = "%2B" if st == "+" else "-"
    r = get(f"{BASE}/tcgav2/snaptron?regions={c}:{lo}-{hi}&contains=1&rfilter=strand:{s}&rfilter=annotated:1",
            SNAP / "genes" / f"{g}_tcgav2.tsv.gz")
    print("tcgav2", g, r, flush=True)
print("done", flush=True)
