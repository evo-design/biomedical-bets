"""Whole-run identity of the runs deposited as GSE261866 sle_pmn5 (SRR28380586) and sle_pmn13 (SRR28380578).

Downloads both SRA files from NCBI's public cloud copy (cached under DATA/.../sra/), checks size and md5 against
NCBI's locator record, decodes them with fastq-dump --split-spot (mates 1 and 2 interleaved), and compares the two
streams record by record: sequence, quality string and read name with the run accession removed. Also a SHA-256
over the (name, sequence, quality) stream of each run.
Negative control: the same comparison on the first 100,000 R1 reads of another SLE run of the series is done in
05_read_identity.py (read names shared between distinct runs).
Writes results/wholerun.json.
"""
import hashlib
import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import D, DL, DUP_A, DUP_B, FQD, RES

SRA = D / "sra"
SRA.mkdir(parents=True, exist_ok=True)
res = {"source": "NCBI SRA public cloud copy, decoded with fastq-dump --split-spot"}
paths = {}
for run in (DUP_A, DUP_B):
    f = json.load(open(DL / "sra" / f"sdl_{run}.json"))["result"][0]["files"][0]
    out = SRA / run
    if not (out.exists() and out.stat().st_size == int(f["size"])):
        subprocess.run(["curl", "-fsSL", "--retry", "10", "--retry-delay", "10", "-C", "-", "-o", str(out),
                        f["locations"][0]["link"]], check=True)
    h = hashlib.md5()
    with open(out, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 24), b""):
            h.update(blk)
    if out.stat().st_size != int(f["size"]) or h.hexdigest() != f["md5"]:
        raise RuntimeError(f"{run}: size or md5 mismatch ({h.hexdigest()} vs {f['md5']})")
    res[f"{run}_size"] = int(f["size"])
    res[f"{run}_md5_verified"] = f["md5"]
    paths[run] = out
    print(run, "md5 OK", flush=True)


def records(path):
    p = subprocess.Popen([FQD, "--stdout", "--split-spot", "--skip-technical", str(path)], stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, bufsize=1 << 22)
    f = p.stdout
    while True:
        h = f.readline()
        if not h:
            break
        s = f.readline()
        f.readline()
        q = f.readline()
        yield h.rstrip(b"\n"), s.rstrip(b"\n"), q.rstrip(b"\n")
    p.wait()
    if p.returncode != 0:
        raise RuntimeError(f"fastq-dump failed on {path}")


def tail(h):
    sp = h.find(b" ")
    return h[sp + 1:] if sp >= 0 else b""


ha, hb = hashlib.sha256(), hashlib.sha256()
n = ds = dq = dt = da = 0
ga, gb = records(paths[DUP_A]), records(paths[DUP_B])
while True:
    ra, rb = next(ga, None), next(gb, None)
    if ra is None or rb is None:
        extra_a = 0 if ra is None else 1 + sum(1 for _ in ga)
        extra_b = 0 if rb is None else 1 + sum(1 for _ in gb)
        break
    n += 1
    ta, tb = tail(ra[0]), tail(rb[0])
    ha.update(ta + b"\n" + ra[1] + b"\n" + ra[2] + b"\n")
    hb.update(tb + b"\n" + rb[1] + b"\n" + rb[2] + b"\n")
    x, y, z = ra[1] != rb[1], ra[2] != rb[2], ta != tb
    ds += x
    dq += y
    dt += z
    da += x or y or z
res.update({"records_compared": n, "spots": n // 2, "extra_records_A": extra_a, "extra_records_B": extra_b,
            "differ_sequence": ds, "differ_quality": dq, "differ_name": dt, "differ_any": da,
            "sha256_A": ha.hexdigest(), "sha256_B": hb.hexdigest(), "sha256_equal": ha.hexdigest() == hb.hexdigest()})
json.dump(res, open(RES / "wholerun.json", "w"), indent=1)
print(json.dumps(res, indent=1))
