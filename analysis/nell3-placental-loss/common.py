"""Shared paths and helpers for analysis/nell3-placental-loss."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "nell3-placental-loss"
D = DATA / SLUG
DL = D / "dl"
WORK = D / "work"            # BLAST databases, raw miniprot and tblastn outputs (large, outside the repository)
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
OPOSSUM = "XP_007504908.2"   # Monodelphis domestica LOC103093635 (the query protein)


def table(name):
    rows = []
    with open(HERE / name) as f:
        header = None
        for line in f:
            if line.startswith("#"):
                header = line[1:].strip().split("\t")
                continue
            if line.strip():
                rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def read_fasta(fn):
    import gzip
    op = gzip.open if str(fn).endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(fn, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def opossum_len():
    """Length of the opossum query protein, read from the FASTA written by 00_queries.py."""
    s = read_fasta(D / "opossum.faa")
    if len(s) != 1:
        raise RuntimeError(f"{D / 'opossum.faa'}: expected one sequence, found {len(s)}")
    return len(next(iter(s.values())))
