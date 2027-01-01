"""Step 01. Internal coding exons of MANE Select v1.5 transcripts, their reading-frame status and the three junctions
that measure natural skipping (skip junction and the two inclusion junctions).

An exon is internal and coding when it lies between the first and last coding exons of its transcript (so the whole
exon is coding). It is in frame when its length is divisible by 3 and joining its neighbours does not create a stop
codon at the new junction. Junction coordinates follow recount3: first and last intronic base, 1-based.

Output: $BB_DATA/natural-skip-screen/exons.tsv.gz (one row per internal coding exon)
"""
import gzip
import re

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from common import BIG, HG38, MANE_GTF, write_tsv

STOPS = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def parse_gtf():
    tx, ex, cds = {}, {}, {}
    with gzip.open(MANE_GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in ("transcript", "exon", "CDS", "stop_codon") or 'tag "MANE_Select"' not in f[8]:
                continue
            tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            if f[2] == "transcript":
                tx[tid] = dict(gene=re.search(r'gene_name "([^"]+)"', f[8]).group(1), chrom=f[0], strand=f[6],
                               refseq=(re.search(r'db_xref "RefSeq:([^"]+)"', f[8]) or [None, None])[1])
            elif f[2] == "exon":
                n = int(re.search(r"exon_number (\d+)", f[8]).group(1))
                ex.setdefault(tid, {})[n] = (int(f[3]), int(f[4]))
            else:  # CDS or stop codon: coding segments
                cds.setdefault(tid, []).append((int(f[3]), int(f[4])))
    return tx, ex, cds


def main():
    tx, ex, cds = parse_gtf()
    fa = Fasta(str(HG38), as_raw=True, sequence_always_upper=True)
    contigs = set(fa.keys())
    rows, n_tx, n_bad, n_offcontig = [], 0, 0, 0
    for tid, info in tx.items():
        if tid not in cds:
            continue
        if info["chrom"] not in contigs or "_" in info["chrom"]:
            n_offcontig += 1
            continue
        n_tx += 1
        exons = ex[tid]
        order = sorted(exons)
        segs = sorted(set(cds[tid]))
        coding = {}
        for n in order:
            s, e = exons[n]
            parts = [(max(s, a), min(e, b)) for a, b in segs if a <= e and b >= s]
            if parts:
                coding[n] = (min(p[0] for p in parts), max(p[1] for p in parts))
        cnums = sorted(coding)
        # CDS sequence in transcript order, with the start offset of each coding exon
        seq, off = [], {}
        pos = 0
        for n in cnums:
            a, b = coding[n]
            s = fa[info["chrom"]][a - 1:b]
            if info["strand"] == "-":
                s = rc(s)
            off[n] = pos
            pos += len(s)
            seq.append(s)
        seq = "".join(seq)
        ok = len(seq) % 3 == 0 and seq[:3] == "ATG" and seq[-3:] in STOPS
        n_bad += not ok
        first, last = cnums[0], cnums[-1]
        for n in cnums:
            if n in (first, last) or n - 1 not in exons or n + 1 not in exons:
                continue
            a, b = coding[n]
            if (a, b) != exons[n]:
                raise SystemExit(f"internal coding exon not fully coding: {tid} exon {n}")
            L = b - a + 1
            o = off[n]
            stop = None
            if L % 3 == 0 and ok:
                ph = o % 3
                stop = False if ph == 0 else (seq[o - ph:o] + seq[o + L:o + L + 3 - ph]) in STOPS
            up, dn = exons[n - 1], exons[n + 1]
            if info["strand"] == "+":
                skip, il, ir = (up[1] + 1, dn[0] - 1), (up[1] + 1, a - 1), (b + 1, dn[0] - 1)
            else:
                skip, il, ir = (dn[1] + 1, up[0] - 1), (b + 1, up[0] - 1), (dn[1] + 1, a - 1)
            rows.append(dict(transcript_id=tid, refseq=info["refseq"], gene=info["gene"], chrom=info["chrom"],
                             strand=info["strand"], exon_number=n, n_exons=len(order), exon_start=a, exon_end=b,
                             coding_len=L, cds_offset=o, cds_ok=ok, len_div3=L % 3 == 0, junction_stop=stop,
                             in_frame=bool(L % 3 == 0 and stop is False),
                             skip_s=skip[0], skip_e=skip[1], il_s=il[0], il_e=il[1], ir_s=ir[0], ir_e=ir[1]))
    X = pd.DataFrame(rows).sort_values(["chrom", "exon_start", "transcript_id"]).reset_index(drop=True)
    print(f"MANE Select coding transcripts on primary contigs: {n_tx} (off primary contigs: {n_offcontig}); "
          f"CDS failing the ATG/stop/length check: {n_bad}")
    print(f"internal coding exons: {len(X)}; length divisible by 3: {int(X.len_div3.sum())}; "
          f"of those with a junction stop codon: {int((X.junction_stop == True).sum())}; in frame: {int(X.in_frame.sum())}")
    if n_bad > 0.01 * n_tx:
        raise SystemExit("more than 1% of CDS sequences fail the ATG/stop check; coordinate logic is wrong")
    write_tsv(X, BIG / "exons.tsv.gz")


if __name__ == "__main__":
    main()
