"""Build the protein query set aligned to the four naked mole-rat assemblies.

Queries (FASTA headers):
  HS_<gene>    human MANE Select protein of every gene named in an inactivation call of the 2011 genome paper
  PAR_<gene>   human MANE Select proteins of the closest paralogs of the eight genes examined in detail
  CTRL_<gene>  200 random human MANE Select proteins of 150 to 1,500 amino acids (seed 217), the calibration set
  MM_<gene>    reviewed mouse UniProt proteins of the eight genes (a second query species)
Writes DATA/work/query.faa, DATA/work/query8.faa (the eight human proteins), results/query_roles.tsv, and
results/input_sha256.tsv.
"""
import gzip
import hashlib
import random

import pandas as pd

from common import CLAIM_GENES, CTRL_LEN, DATA, EIGHT, N_CONTROLS, PARALOGS, RES, SEED, WORK

RES.mkdir(exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

ms = pd.read_csv(DATA / "ref/MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
ms = ms[ms.MANE_status == "MANE Select"]
s2p = dict(zip(ms.symbol, ms.Ensembl_prot.str.split(".").str[0]))
seqs, cur = {}, None
with gzip.open(DATA / "ref/MANE.GRCh38.v1.5.ensembl_protein.faa.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            cur = line[1:].split()[0].split(".")[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
seqs = {k: "".join(v).rstrip("*") for k, v in seqs.items()}


def human(sym):
    p = s2p.get(sym)
    return seqs.get(p) if p else None


rows, fasta = [], []
for g in CLAIM_GENES:
    q = human(g)
    if q is None:
        print(f"WARNING: no MANE Select protein for claim gene {g}; it cannot be tested")
        rows.append((f"HS_{g}", g, "claim", "", 0))
        continue
    fasta.append((f"HS_{g}", q))
    rows.append((f"HS_{g}", g, "claim", s2p[g], len(q)))
for g, ps in PARALOGS.items():
    for p in ps:
        q = human(p)
        if q is None:
            raise SystemExit(f"no MANE Select protein for paralog {p}")
        fasta.append((f"PAR_{p}", q))
        rows.append((f"PAR_{p}", p, f"paralog_of_{g}", s2p[p], len(q)))
pool = sorted(s for s in s2p if s not in CLAIM_GENES and s2p[s] in seqs
              and CTRL_LEN[0] <= len(seqs[s2p[s]]) <= CTRL_LEN[1])
ctrl = random.Random(SEED).sample(pool, N_CONTROLS)
for g in ctrl:
    fasta.append((f"CTRL_{g}", seqs[s2p[g]]))
    rows.append((f"CTRL_{g}", g, "control", s2p[g], len(seqs[s2p[g]])))
for g in EIGHT:
    txt = open(DATA / f"ref/mouse/{g}.faa").read()
    recs = [r for r in txt.split(">") if r.strip()]
    if not recs:
        raise SystemExit(f"empty mouse UniProt record for {g}")
    hdr, *body = recs[0].split("\n")
    q = "".join(body)
    fasta.append((f"MM_{g}", q))
    rows.append((f"MM_{g}", g, "mouse", hdr.split("|")[1], len(q)))

with open(WORK / "query.faa", "w") as fo:
    for name, q in fasta:
        fo.write(f">{name}\n{q}\n")
with open(WORK / "query8.faa", "w") as fo:
    for name, q in fasta:
        if name[3:] in EIGHT and name.startswith("HS_"):
            fo.write(f">{name}\n{q}\n")
R = pd.DataFrame(rows, columns=["query", "symbol", "role", "protein", "length"])
R.to_csv(RES / "query_roles.tsv", sep="\t", index=False)
print(R.role.value_counts().to_string())

# SHA-256 of every input file
sha = []
for f in sorted(p for p in DATA.rglob("*") if p.is_file() and "work" not in p.parts):
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""):
            h.update(chunk)
    sha.append((str(f.relative_to(DATA)), h.hexdigest()))
pd.DataFrame(sha, columns=["file", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)
