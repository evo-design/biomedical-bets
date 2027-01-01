"""Read an ENCODE long-read BAM from stdin and keep the records that overlap chr10:15,000,000-18,000,000.

    curl -sL <ENCODE BAM URL> | python3 fetch_longread_region.py <out.unsorted.bam> [pacbio|ont]

PacBio "alignments" BAMs from ENCODE declare coordinate sorting but are not in header order, so they are read to the
end. ONT BAMs are in header order; reading stops after chr10, and a record out of coordinate order stops the run
with an error instead of silently missing reads.
"""
import sys

import pysam

LO, HI = 15_000_000, 18_000_000
out_path = sys.argv[1]
full = len(sys.argv) < 3 or sys.argv[2] != "ont"
inp = pysam.AlignmentFile("-", "rb")
tid10 = inp.get_tid("chr10")
if tid10 < 0:
    raise SystemExit("no chr10 in the BAM header")
if not full and inp.header.get("HD", {}).get("SO") != "coordinate":
    raise SystemExit(f"BAM not coordinate-sorted: {inp.header.get('HD')!r}")
out = pysam.AlignmentFile(out_path, "wb", header=inp.header)
seen = kept = 0
last = (-1, -1)
for r in inp:
    seen += 1
    if not full:
        if r.reference_id < 0:
            break
        cur = (r.reference_id, r.reference_start)
        if cur < last:
            raise SystemExit(f"records out of coordinate order at record {seen}: {cur} after {last}")
        last = cur
        if r.reference_id > tid10 or (r.reference_id == tid10 and r.reference_start > HI):
            break
    if r.reference_id == tid10 and r.reference_end is not None and r.reference_end > LO and r.reference_start < HI:
        out.write(r)
        kept += 1
out.close()
print("records read", seen, "kept", kept, flush=True)
if kept == 0:
    raise SystemExit("no records in chr10:15-18 Mb")
