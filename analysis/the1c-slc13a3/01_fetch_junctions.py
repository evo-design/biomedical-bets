#!/usr/bin/env python3
"""Fetch splice-junction counts from the Snaptron web API (cached under DATA/<slug>/snaptron/junctions/).

For each compilation (tcgav2, gtexv2, srav3h): every junction overlapping the target junction's span, every junction
overlapping its acceptor-side and donor-side intron ends (for the share), and the reference junctions of the
melanocyte genes MLANA and PMEL (chosen as the annotated junction with the most reads in TCGA melanoma)."""
import gzip
import hashlib

from common import COMPS, MARKER_GENES, RES, SNAP, junction_table, marker_junction, marker_reads

for comp in COMPS:
    t = junction_table(comp)
    print(comp, "target junction: samples with reads", len(t), "total reads", int(t.reads.sum()), flush=True)
for gene in MARKER_GENES:
    print(gene, "reference junction", marker_junction(gene), flush=True)
    for comp in COMPS:
        s = marker_reads(comp, gene)
        print(f"   {comp}: samples with reads {len(s)}", flush=True)

# SHA-256 of the cached Snaptron inputs (junction responses hashed after decompression; sample metadata as stored), so
# that a later re-fetch from the unversioned API can be compared with the responses used here
rows = []
for f in sorted((SNAP / "junctions").glob("*.tsv.gz")) + sorted(SNAP.glob("*_samples.tsv")):
    h = hashlib.sha256()
    with (gzip.open(f, "rb") if f.suffix == ".gz" else open(f, "rb")) as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    rows.append(f"{f.relative_to(SNAP)}\t{h.hexdigest()}\n")
RES.mkdir(parents=True, exist_ok=True)
with open(RES / "snaptron_inputs_sha256.tsv", "w") as out:
    out.write("file\tsha256_uncompressed\n" + "".join(rows))
print("done", flush=True)
