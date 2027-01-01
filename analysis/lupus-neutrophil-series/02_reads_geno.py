"""Per-run worker: cache the first R1 reads of one run, hash the first 100,000, and (genotyped runs) count alleles.

usage: 02_reads_geno.py <run_accession>

1. Download (cached): the first 4,000,000 spots (genotyped runs) or 100,000 spots (others) from NCBI SRA with
   fastq-dump --split-spot; keep mate 1 of each spot, with the run accession removed from the read name, in
   DATA/.../reads/<run>.R1.fq.gz. The record count is checked; a short file is an error.
2. Read identity: 64-bit hashes of the read name (Illumina name without the accession), the sequence, and
   sequence+quality of the first 100,000 records -> DATA/.../work/heads/<run>.npz.
3. Genotyped runs: minimap2 -ax sr to the MANE Select CDS reference, MAPQ >= 20, primary alignments only; counts of
   A/C/G/T at base quality >= 20 at every position with depth >= 10 -> DATA/.../private/<run>.npz (mode 600; deleted
   by 04_concordance.py after the concordance matrix is built). Non-identifying statistics ->
   DATA/.../work/geno_stats/<run>.json.
"""
import gzip
import hashlib
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import BIN, FQD, NGENO, NHEAD, PRIVATE, READS, REF, RES, WORK

run = sys.argv[1]
man = pd.read_csv(RES / "run_manifest.tsv", sep="\t", dtype={"library": str}).set_index("run")
r = man.loc[run]
geno = int(r.genotype) == 1
want = min(NGENO if geno else NHEAD, int(r.read_count))
(WORK / "heads").mkdir(parents=True, exist_ok=True)
(WORK / "geno_stats").mkdir(parents=True, exist_ok=True)


def tail(h):
    """Read name without the run accession: first token after it, '/1' or '/2' stripped."""
    p = h.split()
    t = p[1] if len(p) > 1 else b""
    return t[:-2] if t.endswith(b"/1") or t.endswith(b"/2") else t


# ------------------------------------------------------------------ 1. cached download of the first R1 reads
fq = READS / f"{run}.R1.fq.gz"
if not fq.exists():
    tmp = READS / f"{run}.R1.fq.gz.part"
    p = subprocess.Popen([FQD, "--stdout", "--split-spot", "--skip-technical", "-X", str(want), run],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    gz = subprocess.Popen(["pigz", "-1", "-p", "2", "-c"], stdin=subprocess.PIPE, stdout=open(tmp, "wb"))
    k = n = 0
    f = p.stdout
    while True:
        h = f.readline()
        if not h:
            break
        s = f.readline()
        f.readline()
        q = f.readline()
        if k % 2 == 0:  # mate 1 of each spot
            gz.stdin.write(b"@" + tail(h) + b"\n" + s + b"+\n" + q)
            n += 1
        k += 1
    p.wait()
    gz.stdin.close()
    gz.wait()
    if p.returncode != 0 or gz.returncode != 0:
        raise RuntimeError(f"fastq-dump or pigz failed for {run} (rc {p.returncode}, {gz.returncode})")
    if n != want or k != 2 * want:
        raise RuntimeError(f"{run}: got {n} R1 records of {k} total, expected {want}")
    os.replace(tmp, fq)
    print(f"{run}: cached {n} R1 reads", flush=True)


def records(path):
    with gzip.open(path, "rb") as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().rstrip(b"\n")
            f.readline()
            q = f.readline().rstrip(b"\n")
            yield h[1:].rstrip(b"\n"), s, q


def h64(b):
    return int.from_bytes(hashlib.blake2b(b, digest_size=8).digest(), "little")


# ------------------------------------------------------------------ 2. read-name and sequence hashes
heads = WORK / "heads" / f"{run}.npz"
if not heads.exists():
    hh, hs, hsq = [], [], []
    for i, (h, s, q) in enumerate(records(fq)):
        if i >= NHEAD:
            break
        hh.append(h64(h))
        hs.append(h64(s))
        hsq.append(h64(s + b"\t" + q))
    np.savez(str(heads)[:-4] + ".tmp.npz", tail=np.array(hh, dtype=np.uint64), seq=np.array(hs, dtype=np.uint64),
             seqqual=np.array(hsq, dtype=np.uint64))
    os.replace(str(heads)[:-4] + ".tmp.npz", heads)

# ------------------------------------------------------------------ 3. alignment and allele counts (private)
stats_f = WORK / "geno_stats" / f"{run}.json"
out = PRIVATE / f"{run}.npz"
if geno and not (stats_f.exists() and out.exists()):
    PRIVATE.mkdir(parents=True, exist_ok=True)
    os.chmod(PRIVATE, 0o700)
    import pysam
    bam = PRIVATE / f"{run}.bam"
    threads = os.environ.get("LNS_MM_THREADS", "3")
    cmd = (f"{BIN}/minimap2 -ax sr -t {threads} --secondary=no {REF}/mane_cds_auto.mmi {fq} 2>/dev/null | "
           f"{BIN}/samtools view -b -q 20 -F 0x904 - | {BIN}/samtools sort -@ 2 -m 1G -o {bam} -")
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")
    subprocess.run([f"{BIN}/samtools", "index", str(bam)], check=True)
    b = pysam.AlignmentFile(str(bam))
    names = list(b.references)
    cidx, pos, cnt = [], [], []
    for st in b.get_index_statistics():
        if st.mapped == 0:
            continue
        L = b.get_reference_length(st.contig)
        A, C, G, T = b.count_coverage(st.contig, 0, L, quality_threshold=20, read_callback="all")
        M = np.vstack([A, C, G, T]).astype(np.int64)
        k = np.where(M.sum(0) >= 10)[0]
        if len(k) == 0:
            continue
        cidx.append(np.full(len(k), names.index(st.contig), dtype=np.uint16))
        pos.append(k.astype(np.uint32))
        cnt.append(np.minimum(M[:, k], 65535).astype(np.uint16).T)
    mapped = int(b.mapped)
    b.close()
    tmp = PRIVATE / f"{run}.tmp.npz"
    np.savez(tmp, c=np.concatenate(cidx), p=np.concatenate(pos), n=np.vstack(cnt))
    os.chmod(tmp, 0o600)
    os.replace(tmp, out)
    os.remove(bam)
    os.remove(str(bam) + ".bai")
    json.dump({"run": run, "series": r.series, "records_used": want, "mapped_q20": mapped,
               "positions_depth10": int(sum(len(x) for x in pos))}, open(stats_f, "w"), indent=1)
    print(f"{run}: genotyped, {mapped} reads mapped at MAPQ >= 20", flush=True)
