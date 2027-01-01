"""Read alignments (MRF) of the late-fetal samples and their partners in the two Allen alignment directories: for
each alignment file, the set of (strand, start) read positions on chromosome 22, compared between files (Jaccard
index); plus the member lists of all MRF archives in both directories (size and CRC-32), to find files that are
byte-identical between the directory labeled Gencode v3c and the one labeled Gencode v10.
Inputs: DATA/allen/mrf_v10/*.zip, DATA/allen/mrf_v3c/*.zip, DATA/allen/zip_members.tsv.
Outputs: results/mrf_files.tsv, mrf_jaccard.tsv, zip_identity.tsv, zip_dates.tsv."""
import hashlib
import itertools
import zipfile
from multiprocessing import Pool

import pandas as pd

from common import D, RES

JOBS = []
for d in ["mrf_v10", "mrf_v3c"]:
    for zf in sorted((D / "allen" / d).glob("*.zip")):
        with zipfile.ZipFile(zf) as z:
            for m in sorted(z.namelist()):
                if m.endswith(".mrf"):
                    JOBS.append((d, str(zf), m))


def work(job):
    d, zf, m = job
    h = hashlib.md5()
    n = 0
    c22 = set()
    with zipfile.ZipFile(zf) as z, z.open(m) as f:
        for raw in f:
            h.update(raw)
            if raw.startswith(b"AlignmentBlocks") or raw.startswith(b"#"):
                continue
            n += 1
            p = raw.split(b"|", 1)[0].strip().split(b":")
            if p[0] == b"chr22":
                c22.add((p[1], int(p[2])))
    return dict(dir=d, archive=zf.rsplit("/", 1)[1], member=m, md5=h.hexdigest(), n_alignments=n,
                n_chr22_positions=len(c22)), c22


if __name__ == "__main__":
    with Pool(min(len(JOBS), 8)) as p:
        res = p.map(work, JOBS)
    info = pd.DataFrame([r[0] for r in res]).sort_values(["dir", "member"])
    info.to_csv(RES / "mrf_files.tsv", sep="\t", index=False)
    print(info.to_string(), flush=True)
    sets = {f"{r[0]['dir']}/{r[0]['member']}": r[1] for r in res}
    rows = []
    for a, b in itertools.combinations(sorted(sets), 2):
        A, B = sets[a], sets[b]
        rows.append(dict(a=a, b=b, n_a=len(A), n_b=len(B), jaccard_chr22=len(A & B) / max(1, len(A | B))))
    pd.DataFrame(rows).to_csv(RES / "mrf_jaccard.tsv", sep="\t", index=False, float_format="%.6f")
    # byte identity between the two directories from the archive member lists
    zm = pd.read_csv(D / "allen" / "zip_members.tsv", sep="\t", dtype={"crc32": str})
    zm = zm[zm.member.str.endswith(".mrf")]
    v10 = set(zip(zm.loc[zm.dir == "v10", "size"], zm.loc[zm.dir == "v10", "crc32"]))
    z3 = zm[zm.dir == "v3c"].copy()
    z3["identical_in_v10_dir"] = [(s, c) in v10 for s, c in zip(z3["size"], z3["crc32"])]
    z3.to_csv(RES / "zip_identity.tsv", sep="\t", index=False)
    zd = zm.groupby("dir").date.agg(["min", "max", "count"])
    zd["n_archives"] = zm.groupby("dir").archive.nunique()
    zd.reset_index().to_csv(RES / "zip_dates.tsv", sep="\t", index=False)
    print(int(z3.identical_in_v10_dir.sum()), "of", len(z3), "v3c-directory MRF files identical to a v10-directory file", flush=True)
