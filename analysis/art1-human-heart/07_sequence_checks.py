"""Two sequence checks.
(1) Could a probe for human ART1 have detected a paralog on a Northern blot? The ART1 coding sequence (canonical
transcript ENST00000250693) is aligned by blastn (word size 7, both strands, no low-complexity filter) to every Ensembl
transcript of ART3, ART4, ART5, and ART2P; reported per paralog are the best alignment and the highest identity in any
100-bp window of an alignment.
(2) Could a mass-spectrometry identification of ART1 come from a paralog? Fully tryptic peptides of 7 to 30 residues with
at most one missed cleavage (isoleucine read as leucine) of every UniProt ART1 entry are compared with those of every
other ART-family entry of the same species."""
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

from common import IN, RES, log

BLASTN = shutil.which("blastn") or shutil.which("blastn", path=str(Path(sys.executable).parent))
if BLASTN is None:
    raise SystemExit("blastn not found on PATH")


def read_fasta(p):
    seqs, cur = {}, None
    for line in open(p):
        if line.startswith(">"):
            cur = line[1:].strip()
            seqs[cur] = []
        elif cur is not None:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


cds = [s for k, s in read_fasta(IN / "seq" / "ART1_cds.fa").items() if "ENST00000250693" in k]
if len(cds) != 1:
    raise SystemExit("canonical ART1 CDS not found")
q = RES / "art1_cds_query.fa"
q.write_text(f">ART1_CDS\n{cds[0]}\n")
rows = []
for g in ["ART3", "ART4", "ART5", "ART2P"]:
    r = subprocess.run([BLASTN, "-task", "blastn", "-word_size", "7", "-evalue", "10", "-dust", "no", "-query", str(q),
                        "-subject", str(IN / "seq" / f"{g}_cdna.fa"), "-outfmt",
                        "6 sseqid pident length qstart qend sstart send evalue bitscore qseq sseq"],
                       capture_output=True, text=True, check=True)
    best, w100 = None, 0.0
    for line in r.stdout.strip().splitlines():
        f = line.split("\t")
        if best is None or float(f[8]) > float(best[8]):
            best = f
        m = [a == b for a, b in zip(f[9], f[10])]
        if len(m) >= 100:
            s = mx = sum(m[:100])
            for i in range(100, len(m)):
                s += m[i] - m[i - 100]
                mx = max(mx, s)
            w100 = max(w100, mx)
    rows.append(dict(paralog=g, best_identity=float(best[1]) if best else 0.0, best_length=int(best[2]) if best else 0,
                     max_identity_100bp_window=float(w100)))
pi = pd.DataFrame(rows)
pi.to_csv(RES / "probe_identity.tsv", sep="\t", index=False)
log(f"ART1 CDS length {len(cds[0])}")
log(pi.to_string())


def tryptic(s):
    p = re.sub(r"(?<=[KR])(?!P)", " ", s).split()
    out = set()
    for i in range(len(p)):
        for j in range(i, min(i + 2, len(p))):
            pep = "".join(p[i:j + 1])
            if 7 <= len(pep) <= 30:
                out.add(pep.replace("I", "L"))
    return out


rows = []
for tax, sp in [("9606", "Human"), ("10090", "Mouse")]:
    seqs = read_fasta(IN / "seq" / f"uniprot_art_{tax}.fasta")
    a1, other = set(), set()
    n1 = 0
    for k, s in seqs.items():
        m = re.search(r"GN=(\S+)", k)
        gn = m.group(1).upper() if m else ""
        if gn == "ART1":
            a1 |= tryptic(s)
            n1 += 1
        elif gn.startswith("ART"):
            other |= tryptic(s)
    if not a1:
        raise SystemExit(f"no ART1 entry in the {sp} UniProt file")
    full = set()
    for k, s in seqs.items():
        m = re.search(r"GN=(\S+)", k)
        if m and m.group(1).upper() == "ART1" and k.startswith("sp|"):
            full |= {p for p in tryptic(s)}
    rows.append(dict(species=sp, n_art1_entries=n1, n_art1_peptides=len(a1), n_shared_with_paralogs=len(a1 & other),
                     n_peptides_reviewed_entry=len(full)))
tp = pd.DataFrame(rows)
tp.to_csv(RES / "tryptic_uniqueness.tsv", sep="\t", index=False)
log(tp.to_string())
