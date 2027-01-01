#!/usr/bin/env python3
"""Could skip reads come from elsewhere in the genome? Exact search of hg38 (all sequences, both strands) for the
exon 15-17 junction sequence and, as controls, the two exon-16 inclusion junctions and single-exon segments.

A processed pseudogene or paralog copied from a d16HER2 mRNA would contain the exon 15-17 junction sequence and could
produce reads that align as skip junctions. Junction k-mers are 15 + 15 nt and 25 + 25 nt across each junction.
Outputs: results/junction_kmers.tsv, results/n09.json
"""
import json
from common import *

ex, J = erbb2_junctions()
from pyfaidx import Fasta  # noqa: E402

fa = Fasta(str(HG38), as_raw=True, sequence_always_upper=True)
e = {k: fa["chr17"][int(ex.loc[k, "start"]) - 1:int(ex.loc[k, "end"])] for k in (15, 16, 17)}
assert len(e[16]) == 48
kmers = {}
for w in (15, 25):
    kmers[f"skip_15_17_{2 * w}"] = e[15][-w:] + e[17][:w]
    kmers[f"inc_15_16_{2 * w}"] = e[15][-w:] + e[16][:w]
    kmers[f"inc_16_17_{2 * w}"] = e[16][-w:] + e[17][:w]
kmers["exon16_48"] = e[16]
kmers["exon15_last30"] = e[15][-30:]
kmers["exon17_first30"] = e[17][:30]
comp = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(comp)[::-1]

hits = {k: [] for k in kmers}
for name in fa.keys():
    s = fa[name][:]
    for k, km in kmers.items():
        for strand, q in (("+", km), ("-", rc(km))):
            i = s.find(q)
            while i != -1:
                hits[k].append(f"{name}:{i + 1}{strand}")
                i = s.find(q, i + 1)
    if name in ("chr1", "chr17", "chrX"):
        print(name, flush=True)
rows = [{"kmer": k, "sequence": kmers[k], "n_hits": len(v), "hits": ";".join(v[:10])} for k, v in sorted(hits.items())]
pd.DataFrame(rows).to_csv(RES / "junction_kmers.tsv", sep="\t", index=False)
N = {r["kmer"]: r["n_hits"] for r in rows}
json.dump(N, open(RES / "n09.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1))
