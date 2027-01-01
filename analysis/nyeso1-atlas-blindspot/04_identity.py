"""Step 4: sequence identity of paralog pairs where 3' single-cell reads land.

For each pair, the Ensembl canonical transcripts in GENCODE v44 are spliced from hg38, and the 3'-most 1,000 nt of the
two cDNAs (or the whole cDNA if shorter) are aligned globally (match +1, mismatch -1, gap -2, with no penalty for gaps
at either end, so that an overhang from different annotated transcript ends stays one end gap). Mismatches and gap
columns are counted separately.

Writes results/paralog_identity.tsv
"""
import sys
from pathlib import Path

from Bio import Align
from pyfaidx import Fasta

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HG38, PAIRS, RES, gtf_records, write_tsv  # noqa: E402

genes = sorted({g for p in PAIRS for g in p} | {"CTAG2"})
tx = {}
for r in gtf_records(genes, "transcript"):
    if "Ensembl_canonical" in r["attrs"]["tags"]:
        if r["gene"] in tx:
            raise ValueError(f"two canonical transcripts for {r['gene']}")
        tx[r["gene"]] = r["attrs"]["transcript_id"]
exons = {}
for r in gtf_records(genes, "exon"):
    if tx.get(r["gene"]) == r["attrs"]["transcript_id"]:
        exons.setdefault(r["gene"], []).append(r)
genome = Fasta(str(HG38), as_raw=True, sequence_always_upper=True)
COMP = str.maketrans("ACGTN", "TGCAN")


def cdna(g):
    ex = sorted(exons[g], key=lambda r: r["start"])
    s = "".join(genome[r["chrom"]][r["start"] - 1:r["end"]] for r in ex)
    return s[::-1].translate(COMP) if ex[0]["strand"] == "-" else s


aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.match_score, aligner.mismatch_score = 1, -1
aligner.open_gap_score = aligner.extend_gap_score = -2
aligner.end_gap_score = 0


def compare(a, b):
    aln = aligner.align(a, b)[0]
    sa, sb = aln[0], aln[1]
    ident = sum(1 for x, y in zip(sa, sb) if x == y and x != "-")
    mism = sum(1 for x, y in zip(sa, sb) if x != y and x != "-" and y != "-")
    gaps = sum(1 for x, y in zip(sa, sb) if x == "-" or y == "-")
    inner = sa.strip("-"), sb.strip("-")
    lead = max(len(sa) - len(sa.lstrip("-")), len(sb) - len(sb.lstrip("-")))
    trail = max(len(sa) - len(sa.rstrip("-")), len(sb) - len(sb.rstrip("-")))
    return dict(columns=len(sa), identical=ident, mismatches=mism, gap_columns=gaps, end_gap_columns=lead + trail,
                internal_gap_columns=gaps - lead - trail, identity_ungapped=f"{ident / (ident + mism):.4f}",
                identity_all_columns=f"{ident / len(sa):.4f}")


rows = []
for a, b in PAIRS + [("CTAG1B", "CTAG2")]:
    sa, sb = cdna(a), cdna(b)
    r = dict(gene_a=a, transcript_a=tx[a], cdna_len_a=len(sa), gene_b=b, transcript_b=tx[b], cdna_len_b=len(sb),
             region="3prime_1000")
    r.update(compare(sa[-1000:], sb[-1000:]))
    rows.append(r)
    if (a, b) in (("CTAG1A", "CTAG1B"), ("CTAG1B", "CTAG2")):
        r2 = dict(r, region="full_cdna")
        r2.update(compare(sa, sb))
        rows.append(r2)
write_tsv(RES / "paralog_identity.tsv", rows)
for r in rows:
    print(r["gene_a"], r["gene_b"], r["region"], r["cdna_len_a"], r["cdna_len_b"], r["mismatches"], r["gap_columns"],
          r["end_gap_columns"], r["identity_ungapped"])
