"""Reference for genotyping: spliced coding sequence of every autosomal MANE v1.5 Select transcript (transcript
orientation), cut from hg38, plus its minimap2 short-read index. Autosomes only, so that male X hemizygosity cannot
create spurious genotype differences.
Writes DATA/lupus-neutrophil-series/ref/mane_cds_auto.fa(.mmi)."""
import collections
import gzip
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import BIN, DL, HG38, REF

out_fa, out_mmi = REF / "mane_cds_auto.fa", REF / "mane_cds_auto.mmi"
if out_mmi.exists() and out_mmi.stat().st_size > 0:
    print("have", out_mmi)
    sys.exit(0)
fai = {}
for line in open(str(HG38) + ".fai"):
    n, ln, off, lb, lby = line.split("\t")[:5]
    fai[n] = (int(ln), int(off), int(lb), int(lby))
fh = open(HG38, "rb")


def fetch(chrom, start, end):  # 1-based inclusive
    ln, off, lb, lby = fai[chrom]
    s0, e0 = start - 1, end
    b0 = off + (s0 // lb) * lby + s0 % lb
    b1 = off + ((e0 - 1) // lb) * lby + (e0 - 1) % lb + 1
    fh.seek(b0)
    return fh.read(b1 - b0).replace(b"\n", b"").decode().upper()


comp = str.maketrans("ACGTN", "TGCAN")
tx = collections.defaultdict(list)
info = {}
auto = {f"chr{i}" for i in range(1, 23)}
with gzip.open(DL / "mane" / "MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if p[2] != "CDS" or 'tag "MANE_Select"' not in p[8] or p[0] not in auto:
            continue
        t = re.search(r'transcript_id "([^"]+)"', p[8]).group(1)
        tx[t].append((int(p[3]), int(p[4])))
        info[t] = (p[0], p[6])
n, tot = 0, 0
tmp = str(out_fa) + ".tmp"
with open(tmp, "w") as o:
    for t, ex in tx.items():
        chrom, strand = info[t]
        ex.sort()
        seq = "".join(fetch(chrom, a, b) for a, b in ex)
        if strand == "-":
            seq = seq.translate(comp)[::-1]
        o.write(f">{t}\n")
        for i in range(0, len(seq), 80):
            o.write(seq[i:i + 80] + "\n")
        n += 1
        tot += len(seq)
os.replace(tmp, out_fa)
print("transcripts", n, "total bp", tot)
subprocess.run([f"{BIN}/samtools", "faidx", str(out_fa)], check=True)
subprocess.run([f"{BIN}/minimap2", "-x", "sr", "-d", str(out_mmi) + ".tmp", str(out_fa)], check=True)
os.replace(str(out_mmi) + ".tmp", out_mmi)
